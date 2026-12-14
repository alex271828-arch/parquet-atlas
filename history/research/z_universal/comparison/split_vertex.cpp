// Benchmark variant of parallel_vertex.cpp for heavy roots. An entire DFS
// child is visited by one worker, either locally or via a shared FIFO.
// No node is revisited when migrating work. No node limits.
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
#ifdef TRACK_INVENTORIES
#include <cstdint>
static bool record_inventory_visit(uint64_t, int);
#endif
#ifdef __linux__
#include <sys/prctl.h>
#endif

using Clock = std::chrono::steady_clock;
static Clock::time_point deadline;
static bool bounded = false, expired = false;
#ifdef Z_TIMING_LOG
static void record_progress();
#endif
static bool search_deadline_reached() {
#ifdef Z_TIMING_LOG
    record_progress();
#endif
    return expired || (bounded && (expired = Clock::now() >= deadline));
}
#define VERTEX_TIME_LIMIT
#define VERTEX_SPLIT
#define main serial_vertex_main
#include "vertex_growth.cpp"
#undef main

#ifdef TRACK_INVENTORIES
// Collapse histogram bits to one bit per face inventory, in input order.
// The benchmark uses at most three inventories. Account once at entry,
// before the new state's topology and fold checks, just as for nodes.
using Profile = array<array<uint64_t, 8>, max_vertices + 1>;
static Profile profile{};
static Jobs group_masks[3] = {};
static int frontier = 0;
static bool touched_frontier = false;
static void read_groups(const string &path) {
    ifstream in(path);
    int n, dummy;
    in >> dummy >> dummy >> n >> dummy;
    if (!in || n >= 0 || n < -64)
        throw runtime_error("expected batched quotas");
    vector<array<int, 5>> keys;
    for (int i = 0; i < -n; ++i) {
        in >> dummy >> dummy >> dummy;
        array<int, 5> key;
        for (int &v : key)
            if (!(in >> v))
                throw runtime_error("short quota");
        auto j = find(keys.begin(), keys.end(), key) - keys.begin();
        if (j == 3)
            throw runtime_error("at most three face inventories for profiling");
        if (j == int(keys.size()))
            keys.push_back(key);
        group_masks[j] |= Jobs(1) << i;
    }
}
static bool record_inventory_visit(uint64_t live, int v) {
    int subset = bool(live & group_masks[0]) + 2 * bool(live & group_masks[1]) +
                 4 * bool(live & group_masks[2]);
    ++profile[v][subset];
    if (v != frontier)
        return false;
    touched_frontier = true;
    return true;
}
#endif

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
#ifdef TRACK_INVENTORIES
    bool truncated = false;
#endif
    double seconds = 0;
};
constexpr int max_workers = 1024;
struct Scheduler {
#ifdef Z_TIMING_LOG
    int first, workers;
    double next_log = 15;
    uint64_t partial[max_workers] = {};
#endif
    atomic_flag locked = ATOMIC_FLAG_INIT;
    atomic<int> want{0};
    Clock::time_point start;
    int next, last, capacity, head = 0, count = 0, active = 0;
    uint64_t splits = 0;
    Task queue[max_workers * 2];
    int worked[max_workers] = {};
#ifdef TRACK_INVENTORIES
    Profile combined{};
#endif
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

#ifdef Z_TIMING_LOG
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
#endif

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
    closed = nodes = weighted = fold_rejects = cut = 0;
#ifdef TRACK_INVENTORIES
    touched_frontier = false;
#endif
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
        int starts[5], n = 0;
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
#ifdef TRACK_INVENTORIES
    r.truncated |= touched_frontier;
#endif
    r.nodes += nodes;
    r.closed += closed;
    r.weighted += weighted;
    r.rejects += fold_rejects;
    if (!cut)
        --r.pending;
    --pool->active;
    pool->worked[id] |= nodes > 0;
#ifdef Z_TIMING_LOG
    pool->partial[id] = 0;
    nodes = 0;
#endif
    pool->unlock();
}

static void worker(int id, double budget) {
#ifdef Z_TIMING_LOG
    timing_id = id;
    timing_path = getenv("Z_TIMING_LOG");
#endif
    bounded = budget > 0;
    deadline =
        pool->start + chrono::duration_cast<Clock::duration>(chrono::duration<double>(budget));
    while (!search_deadline_reached()) {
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

int main(int argc, char **argv) {
    if (argc < 7 || argc > 8 || string(argv[4]) != "0")
        throw runtime_error("table first last 0 output workers [seconds]");
    int first = stoi(argv[2]), last = stoi(argv[3]), workers = stoi(argv[6]);
    double budget = argc == 8 ? stod(argv[7]) : 0;
    if (workers < 1 || workers > max_workers || first < 0 || last < first || budget < 0)
        throw runtime_error("invalid scope");
    auto init = Clock::now();
    read_data(argv[1]);
#ifdef TRACK_INVENTORIES
    read_groups(argv[1]);
    if (const char *v = getenv("Z_PROFILE_FRONTIER")) {
        frontier = stoi(v);
        if (frontier && (frontier < 6 || frontier > max_vertices))
            throw runtime_error("invalid profiling frontier");
    }
#endif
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
#ifdef Z_TIMING_LOG
    pool->first = first;
    pool->workers = workers;
#endif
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
                worker(j, budget);
#ifdef TRACK_INVENTORIES
                pool->lock();
                for (int v = 0; v <= max_vertices; ++v)
                    for (int i = 0; i < 8; ++i)
                        pool->combined[v][i] += profile[v][i];
                pool->unlock();
#endif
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
#ifdef TRACK_INVENTORIES
        incomplete |= r.truncated;
#endif
        open += incomplete;
        work += r.nodes;
        maps += r.closed;
        if (r.pending < 0 || (budget == 0 && r.pending))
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
#ifdef TRACK_INVENTORIES
    cerr << ",\"frontier\":" << frontier;
    cerr << ",\"by_vertices_and_subset\":[";
    for (int v = 0; v <= max_vertices; ++v) {
        cerr << (v ? ",[" : "[");
        for (int i = 0; i < 8; ++i)
            cerr << (i ? "," : "") << pool->combined[v][i];
        cerr << "]";
    }
    cerr << "],\"group_masks\":[" << group_masks[0] << "," << group_masks[1] << ","
         << group_masks[2] << "]";
#endif
    cerr << "}" << endl;
    munmap(memory, bytes);
    return 0;
}
