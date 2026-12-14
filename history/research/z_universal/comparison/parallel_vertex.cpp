// POSIX benchmark driver. Read the immutable trie once before forking.
// The only mutable state shared by the searches is a queue index.
#include <atomic>
#include <cerrno>
#include <chrono>
#include <cstdio>
#include <filesystem>
#include <new>
#include <sstream>
#include <sys/mman.h>
#include <sys/resource.h>
#include <sys/wait.h>
#include <unistd.h>
#ifdef __linux__
#include <sys/prctl.h>
#endif

using Clock = std::chrono::steady_clock;
static Clock::time_point deadline;
static bool bounded = false, expired = false;
static bool search_deadline_reached() {
    return expired || (bounded && (expired = Clock::now() >= deadline));
}
#define VERTEX_TIME_LIMIT
#define main serial_vertex_main
#include "vertex_growth.cpp"
#undef main

struct Queue {
    atomic<int> next{0};
    Clock::time_point start;
};
static_assert(atomic<int>::is_always_lock_free);
struct Result {
    int active = 0, timed_out = 0, started = 0;
    uint64_t work = 0;
};

static void search(int i, Jobs earlier, Result &r) {
    auto begin = Clock::now();
    root_family = i;
    lower = earlier;
    closed = nodes = weighted = fold_rejects = cut = 0;
    fill_n(visits, max_jobs, 0);
    if (search_deadline_reached()) {
        cut = required[i];
    } else {
        ++r.started;
        State s;
        s.live = required[i];
        int starts[5], n = 0;
        for (int w : root[i]) {
            s.pay(w);
            if (!s.live)
                break;
            starts[n++] = add(s, w);
        }
        if (s.live) {
            for (int j=0;j<n;++j)
                link(s,starts[j],prev_d[starts[(j+1)%n]]);
            visit(s);
        }
    }
    r.timed_out |= expired;
    r.active |= nodes > 0;
    r.work += nodes;
    // Publish each row with one atomic write to the parent's pipe.
    ostringstream line;
    line << i << ' ' << nodes << ' ' << closed << ' ' << int(!cut) << ' '
         << chrono::duration<double>(Clock::now()-begin).count() << ' ' << required[i]
         << ' ' << cut << ' ' << weighted << ' ' << fold_rejects << '\n';
    string row = line.str();
    if (write(STDOUT_FILENO,row.data(),row.size()) != ssize_t(row.size()))
        throw runtime_error("root report write failed");
}

static double seconds(timeval t) { return t.tv_sec + t.tv_usec*1e-6; }

int main(int argc, char **argv) {
    if (argc!=7 && argc!=8)
        throw runtime_error("table first last per-job-root-limit output workers [seconds]");
    const int first=stoi(argv[2]),last=stoi(argv[3]),workers=stoi(argv[6]);
    const double budget=argc==8?stod(argv[7]):0;
    limit=stoull(argv[4]);
    string destination=argv[5];
    bool maps=destination!="-";
    if (workers<1||workers>1024||first<0||last<first||budget<0)
        throw runtime_error("invalid search scope");
    auto initial=Clock::now();
    read_data(argv[1]);
    if (!batched || last>=int(root.size()))
        throw runtime_error("expected batch table and valid root range");
    // The least-root convention depends on the original sequence, even
    // if a different worker has claimed each of the preceding families.
    vector<Jobs> earlier(last+1);
    Jobs prefix=~Jobs(0);
    for(int i=0;i<=last;++i) {
        earlier[i]=prefix;
        prefix &= required[i] | ~available[i];
        if(i>=first && !required[i]) throw runtime_error("not a root family");
    }
    auto ready=Clock::now();
    size_t bytes=sizeof(Queue)+sizeof(Result)*workers;
    auto memory=mmap(nullptr,bytes,PROT_READ|PROT_WRITE,MAP_SHARED|MAP_ANONYMOUS,-1,0);
    if(memory==MAP_FAILED) throw runtime_error("mmap");
    auto *queue=new(memory) Queue;
    auto *results=reinterpret_cast<Result*>(queue+1);
    for(int j=0;j<workers;++j) new(results+j) Result;
    queue->next.store(first+workers);
    // Reserve the first wave, then hand out more roots as workers finish.
    int gate[2];
    if(pipe(gate)) throw runtime_error("pipe");
    vector<string> parts;
    pid_t parent=getpid();
    int launched=0;
    for(int j=0;j<workers;++j) {
        parts.push_back(destination+".tmp."+to_string(parent)+"."+to_string(j));
        pid_t child=fork();
        if(child<0) break;
        if(!child) {
            try {
#ifdef __linux__
                if(prctl(PR_SET_PDEATHSIG,SIGTERM)<0||getppid()!=parent) _exit(3);
#endif
                close(gate[1]);
                char token;
                if(read(gate[0],&token,1)!=0) _exit(3);
                close(gate[0]);
                if(maps) {
                    output.exceptions(ios::badbit|ios::failbit);
                    output.open(parts[j]);
                }
                bounded=budget>0;
                deadline=queue->start+chrono::duration_cast<Clock::duration>(
                    chrono::duration<double>(budget));
                for(int i=first+j;i<=last;i=queue->next.fetch_add(1))
                    search(i,earlier[i],results[j]);
                if(maps) output.close();
                _exit(0);
            } catch(const exception &e) {
                cerr << e.what()<<endl;
                _exit(2);
            }
        }
        ++launched;
    }
    close(gate[0]);
    queue->start=Clock::now();
    close(gate[1]); // all readers see EOF at the same instant
    bool failed=launched!=workers;
    double cpu=0;
    for(int j=0;j<launched;++j) {
        int status=0;
        rusage usage{};
        pid_t pid;
        do {pid=wait4(-1,&status,0,&usage);}while(pid<0&&errno==EINTR);
        failed |= pid<0||!WIFEXITED(status)||WEXITSTATUS(status)!=0;
        cpu+=seconds(usage.ru_utime)+seconds(usage.ru_stime);
    }
    auto finished=Clock::now();
    if(failed) throw runtime_error("worker failed, discard this batch");
    if(maps) {
        ofstream merged;
        merged.exceptions(ios::badbit|ios::failbit);
        merged.open(destination);
        for(auto &part:parts) {
            if(filesystem::file_size(part)) {
                ifstream in(part);
                merged<<in.rdbuf();
                if(in.bad()) throw runtime_error("cannot merge worker maps");
            }
            filesystem::remove(part);
        }
        merged.close();
    }
    int active=0, started=0, timed=0;
    uint64_t work=0;
    for(int j=0;j<workers;++j) {
        active+=results[j].active;
        started+=results[j].started;
        timed|=results[j].timed_out;
        work+=results[j].work;
    }
    cerr << "{\"workers\":" << workers << ",\"active_workers\":" << active
         << ",\"cpu_seconds\":" << cpu << ",\"wall_seconds\":"
         << chrono::duration<double>(finished-queue->start).count()
         << ",\"load_seconds\":" << chrono::duration<double>(ready-initial).count()
         << ",\"roots\":" << last-first+1 << ",\"started_roots\":" << started
         << ",\"nodes\":" << work << ",\"timed_out\":" << (timed?"true":"false") << "}" << endl;
    munmap(memory,bytes);
    return 0;
}
