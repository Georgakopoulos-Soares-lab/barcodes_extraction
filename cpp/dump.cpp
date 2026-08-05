// bdb-dump -- list the barcodes (absent k-mers) held in a presence bitmap,
// with optional sequence-quality filters applied during the scan.
//
// A k=18 bitmap has 68.7 billion bit positions. Scanning that in an interpreted
// language is not viable, so the scan, the index->sequence decode and every
// filter run here in C++ across all available cores.
//
// Two things make it fast in practice:
//   * whole zero-free 64-bit words are skipped without decoding anything;
//   * under the default GC encoding, --gc-min/--gc-max map to contiguous index
//     blocks, so out-of-range GC content is skipped a block at a time rather
//     than being decoded and rejected one k-mer at a time.
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <iostream>
#include <mutex>
#include <string>
#include <thread>
#include <vector>

#include "common.hpp"
#include "encoders.hpp"

using namespace bdb;

struct Filters {
    int    gc_min_pct = 0;
    int    gc_max_pct = 100;
    int    max_homopolymer = 0;      // 0 = off
    double min_entropy = 0.0;        // 0 = off
    std::vector<std::string> must_contain;
    std::vector<std::string> must_not_contain;
    bool   both_strands = true;      // apply substring filters to the RC too
};

static bool has_homopolymer_run(const char* s, int k, int maxrun) {
    int run = 1;
    for (int i = 1; i < k; ++i) {
        run = (s[i] == s[i - 1]) ? run + 1 : 1;
        if (run > maxrun) return true;
    }
    return false;
}

static double shannon_entropy(const char* s, int k) {
    int n[4] = {0, 0, 0, 0};
    for (int i = 0; i < k; ++i) {
        switch (s[i]) { case 'A': ++n[0]; break; case 'C': ++n[1]; break;
                        case 'G': ++n[2]; break; default:  ++n[3]; break; }
    }
    double h = 0.0;
    for (int i = 0; i < 4; ++i) {
        if (!n[i]) continue;
        const double p = (double)n[i] / (double)k;
        h -= p * std::log2(p);
    }
    return h;
}

static bool contains(const char* hay, int k, const std::string& needle) {
    if ((int)needle.size() > k) return false;
    return std::search(hay, hay + k, needle.begin(), needle.end()) != hay + k;
}

static bool passes(const char* s, int k, const Filters& f, char* rcbuf) {
    // GC
    if (f.gc_min_pct > 0 || f.gc_max_pct < 100) {
        int gc = 0;
        for (int i = 0; i < k; ++i) if (s[i] == 'C' || s[i] == 'G') ++gc;
        const double pct = 100.0 * gc / k;
        if (pct < f.gc_min_pct - 1e-9 || pct > f.gc_max_pct + 1e-9) return false;
    }
    if (f.max_homopolymer > 0 && has_homopolymer_run(s, k, f.max_homopolymer)) return false;
    if (f.min_entropy > 0.0 && shannon_entropy(s, k) < f.min_entropy) return false;

    if (!f.must_contain.empty() || !f.must_not_contain.empty()) {
        if (f.both_strands) revcomp(s, k, rcbuf);
        for (const auto& m : f.must_contain) {
            bool hit = contains(s, k, m) || (f.both_strands && contains(rcbuf, k, m));
            if (!hit) return false;
        }
        for (const auto& m : f.must_not_contain) {
            bool hit = contains(s, k, m) || (f.both_strands && contains(rcbuf, k, m));
            if (hit) return false;
        }
    }
    return true;
}

static void usage() {
    std::cerr <<
    "bdb-dump -- list barcodes (absent k-mers) from a presence bitmap\n\n"
    "Usage: bdb-dump -i <bitmap> [-k K] [-n LIMIT] [-t threads] [--encoding gc|lex]\n"
    "                [--gc-min PCT] [--gc-max PCT] [--max-homopolymer N]\n"
    "                [--min-entropy BITS] [--contains SEQ] [--not-contains SEQ]\n"
    "                [--one-strand] [--count]\n\n"
    "  -i <bitmap>          presence bitmap from bdb-extract\n"
    "  -k <K>               k-mer length (inferred from file size if omitted)\n"
    "  -n <LIMIT>           stop after emitting LIMIT barcodes (0 = all)\n"
    "  -t <n>               threads (default: all cores available to this process)\n"
    "  --encoding gc|lex    must match what bdb-extract used (default gc)\n"
    "  --gc-min/--gc-max    GC content bounds in percent\n"
    "  --max-homopolymer N  reject runs longer than N identical bases\n"
    "  --min-entropy BITS   reject low-complexity k-mers (Shannon over A/C/G/T, max 2.0)\n"
    "  --contains SEQ       require this subsequence (repeatable)\n"
    "  --not-contains SEQ   reject this subsequence, e.g. a restriction site (repeatable)\n"
    "  --one-strand         apply --contains/--not-contains to the forward strand only\n"
    "  --count              print how many barcodes pass the filters, emit nothing\n\n"
    "Output: one barcode sequence per line on stdout.\n";
}

int main(int argc, char** argv) {
    std::string bitmap_path, encoding = "gc";
    int k = 0, threads = default_threads();
    uint64_t limit = 0;
    bool count_only = false;
    Filters f;

    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        if      (a == "-i" && i + 1 < argc) bitmap_path = argv[++i];
        else if (a == "-k" && i + 1 < argc) k = std::stoi(argv[++i]);
        else if (a == "-n" && i + 1 < argc) limit = std::stoull(argv[++i]);
        else if (a == "-t" && i + 1 < argc) threads = std::stoi(argv[++i]);
        else if (a == "--encoding" && i + 1 < argc) encoding = argv[++i];
        else if (a == "--gc-min" && i + 1 < argc) f.gc_min_pct = std::stoi(argv[++i]);
        else if (a == "--gc-max" && i + 1 < argc) f.gc_max_pct = std::stoi(argv[++i]);
        else if (a == "--max-homopolymer" && i + 1 < argc) f.max_homopolymer = std::stoi(argv[++i]);
        else if (a == "--min-entropy" && i + 1 < argc) f.min_entropy = std::stod(argv[++i]);
        else if (a == "--contains" && i + 1 < argc) f.must_contain.push_back(argv[++i]);
        else if (a == "--not-contains" && i + 1 < argc) f.must_not_contain.push_back(argv[++i]);
        else if (a == "--one-strand") f.both_strands = false;
        else if (a == "--count") count_only = true;
        else if (a == "-h" || a == "--help") { usage(); return 0; }
        else { std::cerr << "Unknown arg: " << a << "\n"; usage(); return 1; }
    }
    if (bitmap_path.empty()) { usage(); return 1; }
    if (encoding != "gc" && encoding != "lex") {
        std::cerr << "Invalid --encoding '" << encoding << "'. Must be 'gc' or 'lex'.\n"; return 1; }
    if (threads <= 0) threads = 1;
    for (auto* v : {&f.must_contain, &f.must_not_contain})
        for (auto& s : *v) for (auto& c : s) c = (char)std::toupper((unsigned char)c);

    MappedFile mm;
    if (!mm.open_ro(bitmap_path)) return 1;
    if (k == 0) {
        k = infer_k_from_size(mm.size);
        if (k == 0) {
            std::cerr << "Cannot infer k from file size " << mm.size << " bytes; pass -k explicitly.\n";
            return 1;
        }
    } else if (bitmap_bytes_for_k(k) != mm.size) {
        std::cerr << "Bitmap is " << mm.size << " bytes but k=" << k
                  << " needs " << bitmap_bytes_for_k(k) << ".\n";
        return 1;
    }
    if (k > MAX_K) { std::cerr << "k too large: " << k << "\n"; return 1; }

    const uint64_t total = 1ULL << (2 * k);
    const BitArray bits(mm.data, total);

    // Scan range: under the GC encoding, GC bounds are contiguous index blocks.
    uint64_t scan_lo = 0, scan_hi = total;
    if (encoding == "gc" && (f.gc_min_pct > 0 || f.gc_max_pct < 100)) {
        const GCEncoder e(k);
        int gmin = k + 1, gmax = -1;
        for (int g = 0; g <= k; ++g) {
            const double pct = 100.0 * g / k;
            if (pct >= f.gc_min_pct - 1e-9 && pct <= f.gc_max_pct + 1e-9) {
                gmin = std::min(gmin, g); gmax = std::max(gmax, g);
            }
        }
        if (gmax < 0) { if (count_only) std::cout << 0 << "\n"; return 0; }
        uint64_t lo, hi, tmp;
        e.gc_block(gmin, &lo, &tmp);
        e.gc_block(gmax, &tmp, &hi);
        scan_lo = lo; scan_hi = hi;
    }

    std::atomic<uint64_t> emitted{0};
    std::atomic<uint64_t> matched{0};
    std::mutex out_mu;

    const uint64_t span = (scan_hi > scan_lo) ? (scan_hi - scan_lo) : 0;
    const uint64_t chunk = span ? (span + threads - 1) / (uint64_t)threads : 0;

    auto work = [&](int tid) {
        const uint64_t lo = scan_lo + (uint64_t)tid * chunk;
        const uint64_t hi = std::min(scan_hi, lo + chunk);
        if (lo >= hi) return;

        std::vector<char> seq((size_t)k + 1, 0), rcbuf((size_t)k + 1, 0);
        std::string local;
        local.reserve(1 << 16);
        uint64_t local_matched = 0;

        // Encoder is per-thread: GCEncoder holds precomputed tables and we only
        // read them, but constructing once per thread keeps them NUMA-local.
        GCEncoder ge(encoding == "gc" ? k : 1);
        LexEncoder le(k);
        const bool gc_enc = (encoding == "gc");

        for (uint64_t i = lo; i < hi; ) {
            // Fast skip: if this whole 64-bit word is all ones there are no
            // absent k-mers in it, which is the common case at low k.
            if ((i & 63u) == 0 && i + 64 <= hi) {
                const uint64_t word = *reinterpret_cast<const uint64_t*>(mm.data + (i >> 3));
                if (word == ~0ULL) { i += 64; continue; }
            }
            if (!bits.test(i)) {
                if (gc_enc) ge.decode(i, seq.data()); else le.decode(i, seq.data());
                if (passes(seq.data(), k, f, rcbuf.data())) {
                    ++local_matched;
                    if (!count_only) {
                        const uint64_t n = emitted.fetch_add(1, std::memory_order_relaxed);
                        if (limit && n >= limit) { matched.fetch_add(local_matched, std::memory_order_relaxed);
                                                   if (!local.empty()) { std::lock_guard<std::mutex> g(out_mu); fwrite(local.data(), 1, local.size(), stdout); }
                                                   return; }
                        local.append(seq.data(), (size_t)k);
                        local.push_back('\n');
                        if (local.size() >= (1u << 15)) {
                            std::lock_guard<std::mutex> g(out_mu);
                            fwrite(local.data(), 1, local.size(), stdout);
                            local.clear();
                        }
                    } else if (limit && local_matched >= limit) break;
                }
            }
            ++i;
        }
        matched.fetch_add(local_matched, std::memory_order_relaxed);
        if (!local.empty()) {
            std::lock_guard<std::mutex> g(out_mu);
            fwrite(local.data(), 1, local.size(), stdout);
        }
    };

    std::vector<std::thread> pool;
    for (int t = 0; t < threads; ++t) pool.emplace_back(work, t);
    for (auto& th : pool) th.join();
    fflush(stdout);

    if (count_only) std::cout << matched.load() << "\n";
    else std::cerr << "[dump] emitted=" << std::min(emitted.load(), limit ? limit : emitted.load())
                   << " (matched=" << matched.load() << ")\n";
    return 0;
}
