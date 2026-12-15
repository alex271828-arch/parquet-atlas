// Each process owns a depth-first traversal. A donation transfers a
// disjoint subtree and increments the root ledger. There is no search cap.
#include "links.hpp"
#include <atomic>
#include <cerrno>
#include <chrono>
#include <csignal>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <new>
#include <sys/mman.h>
#include <sys/resource.h>
#include <sys/wait.h>
#include <unistd.h>
#ifdef __linux__
#include <sys/prctl.h>
#endif

using Clock = std::chrono::steady_clock;
static void record_progress();
#include "growth.hpp"

struct Task {
    int family;
    State s;
    int16_t starts[max_vertices];
};
struct Totals {
    uint64_t nodes = 0, weighted = 0, closed = 0, rejects = 0;
    // Outstanding includes the unassigned initial task, then all queued
    // or running subtrees. A timeout never completes an unfinished task.
    int pending = 1;
    bool started = false;
    double seconds = 0;
};
constexpr int max_workers = 1024;
struct Scheduler {
    int first, workers;
    double next_log = 15;
    uint64_t partial[max_workers] = {};
    atomic_flag locked = ATOMIC_FLAG_INIT;
    atomic<int> want{0};
    Clock::time_point start;
    int next, last, capacity, head = 0, count = 0, active = 0;
    uint64_t splits = 0;
    Task queue[max_workers * 2];
    int worked[max_workers] = {};
    void lock() {
        while (locked.test_and_set(memory_order_acquire))
            usleep(10);
    }
    void unlock() { locked.clear(memory_order_release); }
};
static_assert(atomic<int>::is_always_lock_free);
static Scheduler *pool;
static Totals *totals;
static vector<Jobs> earlier;

// Progress is for timing only. Neither the queue nor any pruning rule
// reads these counters. Only finished tasks contribute to the final totals.
static int timing_id;
static const char *timing_path;
static void record_progress() {
    if (!timing_path || !nodes || (nodes & 16383))
        return;
    pool->lock();
    pool->partial[timing_id] = nodes;
    double t = chrono::duration<double>(Clock::now()-pool->start).count();
    if (t >= pool->next_log) {
        pool->next_log = t + 15;
        uint64_t n = 0;
        int done = 0;
        for (int i=pool->first; i<=pool->last; ++i) {
            n += totals[i].nodes;
            done += !totals[i].pending;
        }
        for (int i=0; i<pool->workers; ++i)
            n += pool->partial[i];
        if (FILE *log = fopen(timing_path, "a")) {
            fprintf(log, "%.1f s  %d/%d roots done  %d started  %llu nodes  %d active  %llu splits\n",
                    t,done,pool->last-pool->first+1,pool->next-pool->first,
                    (unsigned long long)n,pool->active,(unsigned long long)pool->splits);
            fclose(log);
        }
    }
    pool->unlock();
}

// Only offer a non-last sibling. Always continue locally with at least
// one child. A contended queue or a full queue simply means local DFS.
static bool donate_child(const State &child) {
    if (!pool->want.load(memory_order_relaxed) || pool->locked.test_and_set(memory_order_acquire))
        return false;
    if (pool->count == pool->capacity) {
        pool->unlock();
        return false;
    }
    auto &task = pool->queue[(pool->head + pool->count) % pool->capacity];
    task.family = root_family;
    task.s = child;
    // The first oriented star per vertex reconstructs every dart array.
    for (int v = 0; v < child.vertex_count; ++v)
        task.starts[v] = word[first_d[v]];
    ++pool->splits;
    ++totals[root_family].pending;
    if (++pool->count == pool->capacity)
        pool->want.store(0, memory_order_relaxed);
    pool->unlock();
    return true;
}

static void process_task(int id, int family, const Task *resume) {
    auto begin = Clock::now();
    root_family = family;
    lower = earlier[family];
    closed = nodes = weighted = fold_rejects = 0;
    State s;
    if (resume) {
        // Recreate exactly the serial path's immutable oriented sectors.
        for (int v = 0; v < resume->s.vertex_count; ++v)
            add(s, resume->starts[v]);
        if (s.dart_count != resume->s.dart_count)
            throw runtime_error("dart mismatch");
        s = resume->s;
    } else {
        s.live = required[family];
        int starts[6], n = 0;
        for (int w : root[family]) {
            s.pay(w);
            if (!s.live)
                break;
            starts[n++] = add(s, w);
        }
        if (s.live)
            for (int j = 0; j < n; ++j)
                link(s, starts[j], prev_d[starts[(j + 1) % n]]);
    }
    if (s.live)
        visit(s);
    double t = chrono::duration<double>(Clock::now() - begin).count();
    pool->lock();
    auto &r = totals[family];
    r.seconds += t;
    r.started = true;
    r.nodes += nodes;
    r.closed += closed;
    r.weighted += weighted;
    r.rejects += fold_rejects;
    --r.pending;
    --pool->active;
    pool->worked[id] |= nodes > 0;
    pool->partial[id] = 0;
    nodes = 0;
    pool->unlock();
}

static void worker(int id) {
    timing_id = id;
    timing_path = "progress";
    while (true) {
        Task task;
        pool->lock();
        bool resume = false;
        int family;
        if (pool->next <= pool->last) {
            family = pool->next++;
            if (pool->next > pool->last)
                pool->want.store(1, memory_order_relaxed);
        } else if (pool->count) {
            resume = true;
            task = pool->queue[pool->head];
            pool->head = (pool->head + 1) % pool->capacity;
            --pool->count;
            pool->want.store(1, memory_order_relaxed);
            family = task.family;
        } else {
            bool complete = !pool->active;
            pool->unlock();
            if (complete)
                return;
            usleep(100);
            continue;
        }
        ++pool->active;
        pool->unlock();
        process_task(id, family, resume ? &task : nullptr);
    }
}

static double seconds(timeval t) { return t.tv_sec + t.tv_usec * 1e-6; }

// Each worker writes one file. The parent publishes their concatenation
// after all workers finish. The order is immaterial to canonicalization.
struct MapParts {
    string destination;
    filesystem::path directory;
    explicit MapParts(string path) : destination(path) {
        if (destination != "-") {
            string pattern = destination + ".parts.XXXXXX";
            if (!mkdtemp(pattern.data()))
                throw runtime_error("cannot create private map directory");
            directory = pattern;
        }
    }
    ~MapParts() {
        if (!directory.empty()) {
            error_code ec;
            filesystem::remove_all(directory, ec);
        }
    }
    void open(int worker) const {
        if (directory.empty())
            return;
        output.exceptions(ios::badbit | ios::failbit);
        output.open(directory / to_string(worker));
    }
    void merge(int workers) const {
        if (directory.empty())
            return;
        auto joined = directory / "joined";
        ofstream stream;
        stream.exceptions(ios::badbit | ios::failbit);
        stream.open(joined);
        for (int j = 0; j < workers; ++j) {
            auto part = directory / to_string(j);
            if (filesystem::file_size(part)) {
                ifstream input(part);
                stream << input.rdbuf();
                if (input.bad())
                    throw runtime_error("map read failed");
            }
            filesystem::remove(part);
        }
        stream.close();
        filesystem::rename(joined, destination);
    }
};

// Each row distinguishes the corner that remains acute after the cuts.
// Only the marked search replaces the ordinary list of face roots.
static void load_marks() {
    ifstream in("marks");
    vector<vector<int>> starts;
    int i, n;
    while (in >> i >> n) {
        if (i < 0 || i >= int(root.size()) || n < 3 || n > 4 || n != int(root[i].size()))
            throw runtime_error("bad face in cut table");
        array<int, 4> row{};
        for (int j = 0; j < n; ++j)
            if (!(in >> row[j]) || row[j] < 0 || row[j] > 6)
                throw runtime_error("bad cut");
        for (int j = 0; j < n; ++j) {
            string word;
            if (!(in >> word)) throw runtime_error("incomplete marking");
        }
        starts.push_back(root[i]);
        required_cut.push_back(row);
    }
    if (!in.eof() || starts.empty()) throw runtime_error("invalid cut table");
    root.swap(starts);
    required.assign(root.size(), 1);
    available.assign(root.size(), 1);
}

int main(int argc, char **argv) {
    if (argc == 2 && string(argv[1]) == "--links") return closed_links::run();
    if (argc != 8) throw runtime_error("table first last d output workers ordinary|isolated|ordered|marked");
    isolated_rectangle = string(argv[7]) == "isolated";
    marked = string(argv[7]) == "marked";
    seven = marked || string(argv[7]) == "ordered";
    if (!seven && !isolated_rectangle && string(argv[7]) != "ordinary") throw runtime_error("unknown search mode");
    int first = stoi(argv[2]), last = stoi(argv[3]), workers = stoi(argv[6]);
    if (workers < 1 || workers > max_workers || first < 0 || last < first)
        throw runtime_error("invalid scope");
    auto init = Clock::now();
    read_data(argv[1]);
    if (marked) load_marks();
    int lo = stoi(argv[4]), hi = 12;
    int n = 0;
    while (n < int(required.size()) && required[n]) ++n;
    if (lo < 0 || lo > hi || last >= n) throw runtime_error("scope");
    if (isolated_rectangle && (first || last || lo!=4 || root.at(0).size()!=4))
        throw runtime_error("invalid isolated-rectangle scope");
    // d=12-p-u. The three bills per vertex are residual charge,
    // angular defect divided by six, and pentagon corners plus five per apex.
    ledger = Ledgers{};
    Jobs jobs = 0;
    for (int d = lo; d <= hi; ++d) {
        jobs |= Jobs(1) << d;
        Quota q;
        q.need[0] = 2*d;
        q.need[1] = 120;
        q.need[2] = 5*(12-d);
        ledger.insert(d, q);
    }
    for (auto &q : price) {
        int j = q.need[5], h = q.need[7], apex = q.need[3] == 5;
        q = Quota{};
        q.need[0] = h - 2*apex;
        q.need[1] = 2*j + 5*h;
        q.need[2] = j + 5*apex;
    }
    for (auto &p : trie) {
        if (p.longer) p.longer = jobs;
        if (p.terminal) p.terminal = jobs;
        if (p.possible) p.possible = jobs;
    }
    for (int i = 0; i < int(root.size()); ++i) {
        if (seven && !marked && (i < n) != (root[i].size() >= 5 && sector[root[i][0]] != 108))
            throw runtime_error("wrong seven-word collar");
        if (bool(required[i]) != (i < n))
            throw runtime_error("inconsistent root menu");
        if (required[i]) required[i] = jobs;
    }
    fill(begin(ledger.triangles), end(ledger.triangles), jobs);
    fill(begin(ledger.quads), end(ledger.quads), jobs);

    if (!batched || last >= int(root.size()))
        throw runtime_error("expected batch table");
    Jobs prefix = ~Jobs(0);
    for (int i = 0; i <= last; ++i) {
        earlier.push_back(prefix);
        prefix &= required[i] | ~available[i];
        if (i >= first && !required[i])
            throw runtime_error("not a root family");
    }
    auto ready = Clock::now();
    size_t bytes = sizeof(Scheduler) + (last + 1) * sizeof(Totals);
    auto memory = mmap(nullptr, bytes, PROT_READ | PROT_WRITE, MAP_SHARED | MAP_ANONYMOUS, -1, 0);
    if (memory == MAP_FAILED)
        throw runtime_error("mmap");
    pool = new (memory) Scheduler;
    totals = reinterpret_cast<Totals *>(pool + 1);
    for (int i = 0; i <= last; ++i)
        new (totals + i) Totals;
    pool->next = first;
    pool->first = first;
    pool->workers = workers;
    pool->last = last;
    pool->capacity = workers * 2;
    MapParts maps_out(argv[5]);
    int gate[2];
    if (pipe(gate))
        throw runtime_error("pipe");
#ifdef __linux__
    auto parent = getpid();
#endif
    vector<pid_t> children;
    for (int j = 0; j < workers; ++j) {
        pid_t child = fork();
        if (child < 0)
            break;
        if (!child) {
            try {
#ifdef __linux__
                if (prctl(PR_SET_PDEATHSIG, SIGTERM) < 0 || getppid() != parent)
                    _exit(3);
#endif
                close(gate[1]);
                char token;
                if (read(gate[0], &token, 1) != 0)
                    _exit(3);
                close(gate[0]);
                maps_out.open(j);
                worker(j);
                if (output.is_open())
                    output.close();
                _exit(0);
            } catch (const exception &e) {
                cerr << e.what() << endl;
                _exit(2);
            }
        }
        children.push_back(child);
    }
    close(gate[0]);
    pool->start = Clock::now();
    close(gate[1]);
    bool failed = int(children.size()) != workers;
    double cpu = 0;
    while (!children.empty()) {
        if (failed)
            for (auto child : children)
                kill(child, SIGKILL);
        int status = 0;
        rusage usage{};
        pid_t pid;
        do {
            pid = wait4(-1, &status, 0, &usage);
        } while (pid < 0 && errno == EINTR);
        if (pid < 0)
            throw runtime_error("wait4");
        children.erase(find(children.begin(), children.end(), pid));
        failed |= !WIFEXITED(status) || WEXITSTATUS(status) != 0;
        cpu += seconds(usage.ru_utime) + seconds(usage.ru_stime);
    }
    if (failed)
        throw runtime_error("worker failed, discard batch");
    double elapsed = chrono::duration<double>(Clock::now() - pool->start).count();
    int active = 0, started = 0, open = 0, interrupted = 0;
    uint64_t work = 0, maps = 0;
    for (int j = 0; j < workers; ++j)
        active += pool->worked[j];
    for (int i = first; i <= last; ++i) {
        auto &r = totals[i];
        started += r.started;
        bool incomplete = r.pending != 0;
        interrupted += incomplete;
        open += incomplete;
        work += r.nodes;
        maps += r.closed;
        if (r.pending != 0)
            throw runtime_error("task balance");
        cout << i << ' ' << r.nodes << ' ' << r.closed << ' ' << int(!incomplete) << ' ' << r.seconds
             << ' ' << required[i] << ' ' << (incomplete ? required[i] : 0) << ' ' << r.weighted
             << ' ' << r.rejects << '\n';
    }
    maps_out.merge(workers);
    cout.flush();
    cerr << "{\"workers\":" << workers << ",\"active_workers\":" << active
         << ",\"cpu_seconds\":" << cpu << ",\"wall_seconds\":" << elapsed
         << ",\"load_seconds\":" << chrono::duration<double>(ready - init).count()
         << ",\"roots\":" << last - first + 1 << ",\"started_roots\":" << started
         << ",\"open_roots\":" << open << ",\"splits\":" << pool->splits << ",\"nodes\":" << work
         << ",\"closed\":" << maps << ",\"timed_out\":" << (interrupted ? "true" : "false");
    cerr << "}" << endl;
    munmap(memory, bytes);
    return 0;
}
