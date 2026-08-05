// bdb-extract -- build k-mer presence bitmaps from a sequence collection.
//
// For each requested k, allocates a dense bitmap of 4^k bits (one per possible
// k-mer) and sets the bit of every k-mer observed in the input. Bits left at 0
// are k-mers absent from every input sequence: the barcode candidates.
//
// Inputs may be FASTA or FASTQ, plain or gzipped, mixed freely.
//
// Notable behaviours:
//   * reverse complement is applied in-line (observing a k-mer marks its reverse
//     complement too), so a barcode is absent on both strands. --no-revcomp disables.
//   * multiple k values are filled in ONE pass over the data (-k 16,17,18),
//     rather than re-reading the whole collection per k.
//   * FASTQ is parsed as FASTQ: the quality line is never treated as sequence,
//     and k-mers never span two reads.
//   * --resume journals completed buckets so a job killed by a walltime limit
//     restarts without redoing finished work.
#include <atomic>
#include <algorithm>
#include <cctype>
#include <chrono>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iostream>
#include <mutex>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

#include "common.hpp"
#include "encoders.hpp"
#include "json_mini.hpp"

#ifndef HAVE_ZLIB
#  error "zlib is required (inputs may be .gz). Install zlib headers and rebuild."
#endif

using namespace bdb;

// ---------------------------------------------------------------- work list
struct WorkItem { int id; std::vector<std::string> files; };

struct Scheduler {
    std::vector<WorkItem> items;
    std::atomic<size_t> next{0};
    std::atomic<size_t> files_processed{0};
    std::atomic<size_t> open_failures{0};
    std::mutex done_mu;
    FILE* done_fp = nullptr;

    explicit Scheduler(std::vector<WorkItem> it) : items(std::move(it)) {}
    bool get_next(WorkItem& out) {
        const size_t idx = next.fetch_add(1, std::memory_order_relaxed);
        if (idx >= items.size()) return false;
        out = items[idx];
        return true;
    }
    void mark_done(int id) {
        if (!done_fp) return;
        std::lock_guard<std::mutex> g(done_mu);
        fprintf(done_fp, "%d\n", id);
        fflush(done_fp);
    }
};

// ---------------------------------------------------------------- k-mer sink
template <typename Enc>
struct Sink {
    std::vector<int> ks;
    int kmax = 0;
    bool do_rc = true;
    const std::vector<Enc>* encs = nullptr;
    std::vector<BitArray>* bits = nullptr;

    void scan(const char* s, size_t n) const {
        char rc[MAX_K + 1];
        for (size_t ki = 0; ki < ks.size(); ++ki) {
            const int k = ks[ki];
            if (n < (size_t)k) continue;
            const Enc& e = (*encs)[ki];
            BitArray& b = (*bits)[ki];
            const size_t last = n - (size_t)k;
            for (size_t i = 0; i <= last; ++i) {
                const char* w = s + i;
                const uint64_t idx = e.encode(w);
                if (idx == UINT64_MAX) continue;   // window holds a non-ACGT base
                b.set(idx);
                if (do_rc) {
                    revcomp(w, k, rc);
                    b.set(e.encode(rc));           // palindromes re-set one bit; harmless
                }
            }
        }
    }
};

enum class Fmt { Fasta, Fastq };

static Fmt sniff_format(const std::string& path) {
    {
        LineReader rd(path);
        if (rd.ok) {
            std::string line;
            while (rd.next(line)) {
                if (line.empty()) continue;
                if (line[0] == '@') return Fmt::Fastq;
                if (line[0] == '>') return Fmt::Fasta;
                break;
            }
        }
    }
    std::string p = path;
    if (p.size() > 3 && p.compare(p.size() - 3, 3, ".gz") == 0) p.resize(p.size() - 3);
    auto ends = [&](const char* s) {
        const size_t n = strlen(s);
        return p.size() >= n && p.compare(p.size() - n, n, s) == 0;
    };
    return (ends(".fastq") || ends(".fq")) ? Fmt::Fastq : Fmt::Fasta;
}

static const size_t FLUSH_AT = 5u << 20;   // cap resident sequence per record

// FASTA: '>' starts a record. Long records are scanned in chunks while keeping a
// kmax-1 tail, so windows straddling a chunk boundary are still counted.
template <typename Enc>
static void process_fasta(LineReader& rd, const Sink<Enc>& sink) {
    std::string line, seq;
    seq.reserve(FLUSH_AT + 64);
    const size_t keep = (size_t)sink.kmax - 1;
    while (rd.next(line)) {
        if (!line.empty() && line[0] == '>') {
            sink.scan(seq.data(), seq.size());
            seq.clear();
        } else {
            for (char c : line)
                if (!std::isspace((unsigned char)c)) seq.push_back(c);
            if (seq.size() > FLUSH_AT) {
                sink.scan(seq.data(), seq.size());
                if (seq.size() > keep) seq.erase(0, seq.size() - keep);
            }
        }
    }
    sink.scan(seq.data(), seq.size());
}

// FASTQ: strict 4-line records. The quality line is consumed and discarded -- it
// must never be scanned as sequence. Reads are scanned individually so a k-mer
// can never span two reads.
template <typename Enc>
static void process_fastq(LineReader& rd, const Sink<Enc>& sink,
                          uint64_t* out_records, uint64_t* out_malformed) {
    std::string h, seq, plus, qual;
    uint64_t nrec = 0, bad = 0;
    for (;;) {
        if (!rd.next(h)) break;
        if (h.empty()) continue;               // tolerate blank separators
        if (h[0] != '@') { ++bad; continue; }  // resync on next plausible header
        if (!rd.next(seq))  { ++bad; break; }
        if (!rd.next(plus)) { ++bad; break; }
        if (!rd.next(qual)) { ++bad; break; }
        if (plus.empty() || plus[0] != '+') { ++bad; continue; }
        size_t w = 0;
        for (size_t i = 0; i < seq.size(); ++i)
            if (!std::isspace((unsigned char)seq[i])) seq[w++] = seq[i];
        seq.resize(w);
        sink.scan(seq.data(), seq.size());
        ++nrec;
    }
    if (out_records)   __atomic_fetch_add(out_records, nrec, __ATOMIC_RELAXED);
    if (out_malformed) __atomic_fetch_add(out_malformed, bad, __ATOMIC_RELAXED);
}

template <typename Enc>
static void process_file(const std::string& path, const Sink<Enc>& sink,
                         uint64_t* rec, uint64_t* mal, std::atomic<size_t>* open_failures) {
    const Fmt fmt = sniff_format(path);
    LineReader rd(path);
    if (!rd.ok) {
        std::cerr << "[warn] could not open: " << path << "\n";
        if (open_failures) open_failures->fetch_add(1, std::memory_order_relaxed);
        return;
    }
    if (fmt == Fmt::Fastq) process_fastq(rd, sink, rec, mal);
    else                   process_fasta(rd, sink);
}

template <typename Enc>
static void worker_thread(const Sink<Enc>& sink, Scheduler& sched, uint64_t* rec, uint64_t* mal) {
    WorkItem item;
    while (sched.get_next(item)) {
        for (const auto& f : item.files) {
            process_file(f, sink, rec, mal, &sched.open_failures);
            sched.files_processed.fetch_add(1, std::memory_order_relaxed);
        }
        sched.mark_done(item.id);
    }
}

static void progress_thread(const Scheduler& sched, std::string ks_label, std::string part_label,
                            size_t total_files, size_t total_keys, int interval_minutes,
                            const std::atomic<bool>* stop) {
    using namespace std::chrono;
    const auto start = steady_clock::now();
    while (!stop->load(std::memory_order_relaxed)) {
        for (int s = 0; s < interval_minutes * 60; ++s) {
            if (stop->load(std::memory_order_relaxed)) return;
            std::this_thread::sleep_for(seconds(1));
        }
        const size_t done = sched.files_processed.load(std::memory_order_relaxed);
        const size_t keys = std::min(sched.next.load(std::memory_order_relaxed), total_keys);
        const double pct = total_files ? (100.0 * done / total_files) : 0.0;
        const auto el = duration_cast<minutes>(steady_clock::now() - start).count();
        std::cerr << "[progress][" << part_label << "] elapsed_min=" << el
                  << " k=" << ks_label
                  << " files_done=" << done << "/" << total_files
                  << " (" << pct << "%) buckets=" << keys << "/" << total_keys << "\n";
        if (done >= total_files) return;
    }
}

// ---------------------------------------------------------------- helpers
static std::vector<std::string> read_file_list(const std::string& p) {
    std::vector<std::string> out;
    std::ifstream in(p);
    if (!in) { std::cerr << "Cannot open input list: " << p << "\n"; return out; }
    std::string line;
    while (std::getline(in, line)) {
        const auto a = line.find_first_not_of(" \t\r\n");
        if (a == std::string::npos) continue;
        const auto b = line.find_last_not_of(" \t\r\n");
        std::string t = line.substr(a, b - a + 1);
        if (t.empty() || t[0] == '#') continue;
        out.push_back(std::move(t));
    }
    return out;
}

static std::vector<int> read_done_ids(const std::string& path) {
    std::vector<int> out;
    std::ifstream in(path);
    if (!in) return out;
    std::string line;
    while (std::getline(in, line)) {
        if (line.empty()) continue;
        try { out.push_back(std::stoi(line)); } catch (...) {}
    }
    return out;
}

static std::vector<int> parse_k_list(const std::string& s, bool* ok) {
    std::vector<int> ks; *ok = true;
    std::stringstream ss(s); std::string tok;
    while (std::getline(ss, tok, ',')) {
        if (tok.empty()) continue;
        try {
            size_t used = 0;
            const int v = std::stoi(tok, &used);
            if (used != tok.size()) { *ok = false; return ks; }
            ks.push_back(v);
        } catch (...) { *ok = false; return ks; }
    }
    std::sort(ks.begin(), ks.end());
    ks.erase(std::unique(ks.begin(), ks.end()), ks.end());
    if (ks.empty()) *ok = false;
    return ks;
}

static void usage() {
    std::cerr <<
    "bdb-extract -- build k-mer presence bitmaps from a sequence collection\n\n"
    "Usage: bdb-extract -k <k|k1,k2,...> (-l <list.txt> | -j <scheduler.json>) -o <prefix>\n"
    "                   [-t threads] [--encoding gc|lex] [--no-revcomp]\n"
    "                   [--resume <journal>] [--progress-minutes M]\n"
    "                   [--part-index I --part-count N] [--start-id A --end-id B]\n\n"
    "  -k              one k, or a comma-separated list filled in a single pass.\n"
    "  -l <file>       newline-delimited input paths (FASTA/FASTQ, plain or .gz).\n"
    "  -j <file>       scheduler JSON: bucket id -> array of paths.\n"
    "  -o <prefix>     output prefix. Writes <prefix>.bitarray for one k,\n"
    "                  <prefix>_k<K>.bitarray for a list.\n"
    "  -t <n>          worker threads (default: all cores available to this process).\n"
    "  --encoding      'gc' (GC%-first, default) or 'lex' (base-4 lexicographic).\n"
    "  --no-revcomp    mark only the observed k-mer; default also marks its\n"
    "                  reverse complement, so barcodes are absent on both strands.\n"
    "  --resume <f>    journal completed buckets to <f>; on restart skip them and\n"
    "                  keep existing bitmap bits instead of zeroing.\n"
    "  --part-index/--part-count   process only buckets where id %% count == index\n"
    "                  (for splitting one collection across several nodes).\n";
}

// ---------------------------------------------------------------- pipeline
template <typename Enc>
static int run(const std::vector<int>& ks, const std::string& out_prefix, Scheduler& sched,
               int threads, int progress_minutes, const std::string& part_label,
               bool do_rc, bool resuming, const std::string& resume_file) {
    std::string ks_label;
    for (size_t i = 0; i < ks.size(); ++i) { if (i) ks_label += ","; ks_label += std::to_string(ks[i]); }
    const bool multi = ks.size() > 1;

    std::vector<MappedFile>  maps(ks.size());
    std::vector<uint64_t>    byte_sizes(ks.size()), num_kmers(ks.size());
    std::vector<std::string> bitfiles(ks.size());
    std::vector<BitArray>    bits(ks.size());
    std::vector<Enc>         encs;
    encs.reserve(ks.size());

    double total_gib = 0;
    for (size_t i = 0; i < ks.size(); ++i) {
        const int k = ks[i];
        num_kmers[i]  = 1ULL << (2 * k);
        byte_sizes[i] = bitmap_bytes_for_k(k);
        total_gib += byte_sizes[i] / (1024.0 * 1024.0 * 1024.0);
        bitfiles[i] = multi ? (out_prefix + "_k" + std::to_string(k) + ".bitarray")
                            : (out_prefix + ".bitarray");
        if (!maps[i].open_rw(bitfiles[i], byte_sizes[i], resuming)) return 1;
        bits[i] = BitArray(maps[i].data, num_kmers[i]);
        encs.emplace_back(k);
        std::cerr << "  k=" << k << "  " << num_kmers[i] << " k-mers  "
                  << (byte_sizes[i] / (1024.0 * 1024.0)) << " MiB  -> " << bitfiles[i] << "\n";
    }
    std::cerr << "encoding=" << Enc::name() << "  revcomp=" << (do_rc ? "on (in-line)" : "off")
              << "  bitmap memory ~" << total_gib << " GiB\n";

    size_t total_files = 0;
    for (const auto& wi : sched.items) total_files += wi.files.size();
    const size_t total_keys = sched.items.size();
    std::cerr << "[info][" << part_label << "] buckets=" << total_keys
              << " files=" << total_files << " threads=" << threads << " k=" << ks_label << "\n";

    Sink<Enc> sink;
    sink.ks = ks; sink.kmax = ks.back(); sink.do_rc = do_rc;
    sink.encs = &encs; sink.bits = &bits;

    if (!resume_file.empty()) {
        sched.done_fp = fopen(resume_file.c_str(), "a");
        if (!sched.done_fp) { perror(("open resume journal " + resume_file).c_str()); return 1; }
    }

    uint64_t fq_records = 0, fq_malformed = 0;
    std::atomic<bool> stop{false};
    std::thread prog;
    if (threads > 1 && progress_minutes > 0)
        prog = std::thread(progress_thread, std::cref(sched), ks_label, part_label,
                           total_files, total_keys, progress_minutes, &stop);

    std::vector<std::thread> pool;
    for (int i = 0; i < threads; ++i)
        pool.emplace_back(worker_thread<Enc>, std::cref(sink), std::ref(sched), &fq_records, &fq_malformed);
    for (auto& th : pool) th.join();
    stop.store(true);
    if (prog.joinable()) prog.join();

    for (size_t i = 0; i < ks.size(); ++i) {
        const uint64_t present = popcount_bytes(maps[i].data, byte_sizes[i]);
        const uint64_t absent  = num_kmers[i] - present;
        std::cerr << "[done][" << part_label << "] k=" << ks[i]
                  << " bitarray=" << bitfiles[i]
                  << " present=" << present << " absent(barcodes)=" << absent << "\n";
        maps[i].close_map();
    }
    if (sched.done_fp) { fflush(sched.done_fp); fclose(sched.done_fp); sched.done_fp = nullptr; }

    std::cerr << "[done][" << part_label << "] files=" << sched.files_processed.load()
              << "/" << total_files
              << " open_failures=" << sched.open_failures.load()
              << " fastq_records=" << fq_records
              << " fastq_malformed=" << fq_malformed << "\n";
    if (sched.open_failures.load() != 0) {
        std::cerr << "[FATAL] " << sched.open_failures.load()
                  << " input file(s) could not be opened; bitmap is INCOMPLETE.\n";
        return 4;
    }
    return 0;
}

int main(int argc, char** argv) {
    std::string k_arg, json_path, list_path, out_prefix, encoding = "gc", resume_file;
    int threads = default_threads();
    int start_id = -1, end_id = -1, part_index = -1, part_count = -1, progress_minutes = 5;
    bool do_rc = true;

    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        if      (a == "-k" && i + 1 < argc) k_arg = argv[++i];
        else if (a == "-j" && i + 1 < argc) json_path = argv[++i];
        else if (a == "-l" && i + 1 < argc) list_path = argv[++i];
        else if (a == "-o" && i + 1 < argc) out_prefix = argv[++i];
        else if (a == "-t" && i + 1 < argc) threads = std::stoi(argv[++i]);
        else if (a == "--encoding" && i + 1 < argc) encoding = argv[++i];
        else if (a == "--resume" && i + 1 < argc) resume_file = argv[++i];
        else if (a == "--start-id" && i + 1 < argc) start_id = std::stoi(argv[++i]);
        else if (a == "--end-id" && i + 1 < argc) end_id = std::stoi(argv[++i]);
        else if (a == "--part-index" && i + 1 < argc) part_index = std::stoi(argv[++i]);
        else if (a == "--part-count" && i + 1 < argc) part_count = std::stoi(argv[++i]);
        else if (a == "--progress-minutes" && i + 1 < argc) progress_minutes = std::stoi(argv[++i]);
        else if (a == "--no-revcomp") do_rc = false;
        else if (a == "--revcomp")    do_rc = true;
        else if (a == "-h" || a == "--help") { usage(); return 0; }
        else { std::cerr << "Unknown arg: " << a << "\n"; usage(); return 1; }
    }
    if (k_arg.empty() || out_prefix.empty()) { usage(); return 1; }
    if (encoding != "gc" && encoding != "lex") {
        std::cerr << "Invalid --encoding '" << encoding << "'. Must be 'gc' or 'lex'.\n"; return 1;
    }
    bool kok = false;
    const std::vector<int> ks = parse_k_list(k_arg, &kok);
    if (!kok) { std::cerr << "Could not parse -k '" << k_arg << "' (want e.g. 18 or 16,17,18)\n"; return 1; }
    for (const int k : ks) {
        if (k <= 0)     { std::cerr << "k must be positive (got " << k << ")\n"; return 1; }
        if (k > MAX_K)  { std::cerr << "k too large (max " << MAX_K << "): " << k << "\n"; return 1; }
    }
    if ((json_path.empty() && list_path.empty()) || (!json_path.empty() && !list_path.empty())) {
        std::cerr << "Provide exactly one of -l <list.txt> or -j <scheduler.json>.\n"; return 1;
    }
    if ((start_id < 0) != (end_id < 0)) {
        std::cerr << "Both --start-id and --end-id must be provided together.\n"; return 1; }
    const bool use_range = (start_id >= 0 && end_id >= 0);
    const bool use_part  = (part_index >= 0 || part_count >= 0);
    if (use_range && use_part) { std::cerr << "Cannot combine --start-id/--end-id with --part-index/--part-count.\n"; return 1; }
    if (use_part) {
        if (part_index < 0 || part_count <= 0) { std::cerr << "Both --part-index and --part-count required.\n"; return 1; }
        if (part_index >= part_count) { std::cerr << "--part-index out of range.\n"; return 1; }
    }
    if (use_range && start_id > end_id) { std::cerr << "start-id > end-id invalid\n"; return 1; }
    if (threads <= 0) threads = 1;

    std::vector<WorkItem> items;
    if (!list_path.empty()) {
        const auto paths = read_file_list(list_path);
        if (paths.empty()) { std::cerr << "No inputs in list: " << list_path << "\n"; return 1; }
        int id = 0;
        for (const auto& p : paths) {
            const int this_id = id++;
            if (use_range && (this_id < start_id || this_id > end_id)) continue;
            if (use_part && (this_id % part_count) != part_index) continue;
            items.push_back(WorkItem{this_id, {p}});
        }
    } else {
        std::ifstream jin(json_path);
        if (!jin) { std::cerr << "Cannot open scheduler json: " << json_path << "\n"; return 1; }
        std::stringstream buf; buf << jin.rdbuf();
        SchedulerJson sj;
        try { sj = SchedulerJson::parse(buf.str()); }
        catch (const std::exception& e) { std::cerr << e.what() << "\n"; return 1; }
        for (auto& kv : sj.buckets) {
            int id = 0;
            try { id = std::stoi(kv.first); }
            catch (...) { std::cerr << "scheduler key '" << kv.first << "' is not an integer\n"; return 1; }
            if (use_range && (id < start_id || id > end_id)) continue;
            if (use_part && (id % part_count) != part_index) continue;
            items.push_back(WorkItem{id, std::move(kv.second)});
        }
    }
    std::sort(items.begin(), items.end(), [](const WorkItem& a, const WorkItem& b) { return a.id < b.id; });
    if (items.empty()) { std::cerr << "No inputs selected after filtering.\n"; return 1; }

    bool resuming = false;
    if (!resume_file.empty()) {
        const auto done = read_done_ids(resume_file);
        if (!done.empty()) {
            int maxid = 0;
            for (const int d : done) maxid = std::max(maxid, d);
            for (const auto& wi : items) maxid = std::max(maxid, wi.id);
            std::vector<char> skip((size_t)maxid + 1, 0);
            for (const int d : done) if (d >= 0 && d <= maxid) skip[(size_t)d] = 1;
            const size_t before = items.size();
            items.erase(std::remove_if(items.begin(), items.end(),
                        [&](const WorkItem& w) { return skip[(size_t)w.id]; }), items.end());
            resuming = true;
            std::cerr << "[resume] " << resume_file << " lists " << done.size()
                      << " completed bucket(s); skipping " << (before - items.size())
                      << ", " << items.size() << " remain\n";
        } else {
            std::cerr << "[resume] no journal yet at " << resume_file << "; starting fresh\n";
        }
        if (items.empty()) { std::cerr << "[resume] nothing left to do for this part.\n"; return 0; }
    }

    std::string part_label = "all";
    if (use_part)       part_label = "part_" + std::to_string(part_index + 1);
    else if (use_range) part_label = std::to_string(start_id) + "_" + std::to_string(end_id);

    Scheduler sched(std::move(items));
    return (encoding == "lex")
        ? run<LexEncoder>(ks, out_prefix, sched, threads, progress_minutes, part_label, do_rc, resuming, resume_file)
        : run<GCEncoder> (ks, out_prefix, sched, threads, progress_minutes, part_label, do_rc, resuming, resume_file);
}
