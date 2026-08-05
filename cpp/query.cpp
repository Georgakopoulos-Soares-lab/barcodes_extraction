// bdb-query -- ask a presence bitmap whether given k-mers were observed.
//
// This is the command that answers "is my candidate barcode really absent from
// your database?" for an arbitrary list of sequences, in one process, without
// re-reading the bitmap per query.
//
// Reads k-mers from files and/or the command line, or from stdin with '-'.
#include <cctype>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

#include "common.hpp"
#include "encoders.hpp"

using namespace bdb;

static void usage() {
    std::cerr <<
    "bdb-query -- check whether k-mers are present or absent in a presence bitmap\n\n"
    "Usage: bdb-query -i <bitmap> [-k K] [--encoding gc|lex] [--one-strand]\n"
    "                 [-f <file>]... [SEQ]...\n\n"
    "  -i <bitmap>        presence bitmap from bdb-extract\n"
    "  -k <K>             k-mer length (inferred from file size if omitted)\n"
    "  -f <file>          read sequences from file, one per line ('-' for stdin, repeatable)\n"
    "  SEQ                sequences given directly as arguments\n"
    "  --encoding gc|lex  must match what bdb-extract used (default gc)\n"
    "  --one-strand       report only the forward strand; by default a k-mer counts\n"
    "                     as present if either it or its reverse complement is present\n"
    "  --quiet            print only the verdict column\n\n"
    "Output: TSV -- sequence, verdict (ABSENT/PRESENT), index, strand that matched.\n"
    "Exit status is 0 normally, 2 if any input sequence was malformed.\n";
}

template <typename Enc>
static int run(const std::string& path, int k, const std::vector<std::string>& seqs,
               bool both_strands, bool quiet) {
    MappedFile mm;
    if (!mm.open_ro(path)) return 1;
    if (bitmap_bytes_for_k(k) != mm.size) {
        std::cerr << "Bitmap is " << mm.size << " bytes but k=" << k
                  << " needs " << bitmap_bytes_for_k(k) << ".\n";
        return 1;
    }
    const BitArray bits(mm.data, 1ULL << (2 * k));
    const Enc enc(k);
    std::vector<char> rc((size_t)k + 1, 0);
    int bad = 0;

    if (!quiet) std::cout << "sequence\tverdict\tindex\tmatched_strand\n";
    for (const auto& raw : seqs) {
        std::string s = raw;
        for (auto& c : s) c = (char)std::toupper((unsigned char)c);
        if ((int)s.size() != k) {
            std::cerr << "[warn] '" << raw << "' is " << s.size() << " nt, expected " << k << "; skipped\n";
            ++bad; continue;
        }
        const uint64_t idx = enc.encode(s.c_str());
        if (idx == UINT64_MAX) {
            std::cerr << "[warn] '" << raw << "' contains a non-ACGT character; skipped\n";
            ++bad; continue;
        }
        bool present = bits.test(idx);
        const char* strand = present ? "fwd" : "-";
        uint64_t hit_idx = idx;
        if (!present && both_strands) {
            revcomp(s.c_str(), k, rc.data());
            const uint64_t ridx = enc.encode(rc.data());
            if (ridx != UINT64_MAX && bits.test(ridx)) { present = true; strand = "rev"; hit_idx = ridx; }
        }
        if (quiet) std::cout << (present ? "PRESENT" : "ABSENT") << "\n";
        else std::cout << s << "\t" << (present ? "PRESENT" : "ABSENT")
                       << "\t" << hit_idx << "\t" << strand << "\n";
    }
    return bad ? 2 : 0;
}

int main(int argc, char** argv) {
    std::string bitmap_path, encoding = "gc";
    int k = 0;
    bool both_strands = true, quiet = false;
    std::vector<std::string> files, seqs;

    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        if      (a == "-i" && i + 1 < argc) bitmap_path = argv[++i];
        else if (a == "-k" && i + 1 < argc) k = std::stoi(argv[++i]);
        else if (a == "-f" && i + 1 < argc) files.push_back(argv[++i]);
        else if (a == "--encoding" && i + 1 < argc) encoding = argv[++i];
        else if (a == "--one-strand") both_strands = false;
        else if (a == "--quiet") quiet = true;
        else if (a == "-h" || a == "--help") { usage(); return 0; }
        else if (!a.empty() && a[0] == '-' && a.size() > 1) {
            std::cerr << "Unknown arg: " << a << "\n"; usage(); return 1;
        } else seqs.push_back(a);
    }
    if (bitmap_path.empty()) { usage(); return 1; }
    if (encoding != "gc" && encoding != "lex") {
        std::cerr << "Invalid --encoding '" << encoding << "'. Must be 'gc' or 'lex'.\n"; return 1; }

    for (const auto& fp : files) {
        std::string line;
        if (fp == "-") {
            while (std::getline(std::cin, line)) {
                const auto a = line.find_first_not_of(" \t\r\n");
                if (a == std::string::npos || line[a] == '#' || line[a] == '>') continue;
                const auto b = line.find_last_not_of(" \t\r\n");
                seqs.push_back(line.substr(a, b - a + 1));
            }
        } else {
            std::ifstream in(fp);
            if (!in) { std::cerr << "Cannot open " << fp << "\n"; return 1; }
            while (std::getline(in, line)) {
                const auto a = line.find_first_not_of(" \t\r\n");
                if (a == std::string::npos || line[a] == '#' || line[a] == '>') continue;
                const auto b = line.find_last_not_of(" \t\r\n");
                seqs.push_back(line.substr(a, b - a + 1));
            }
        }
    }
    if (seqs.empty()) { std::cerr << "No sequences given.\n"; usage(); return 1; }

    if (k == 0) {
        MappedFile probe;
        if (!probe.open_ro(bitmap_path)) return 1;
        k = infer_k_from_size(probe.size);
        probe.close_map();
        if (k == 0) { std::cerr << "Cannot infer k from bitmap size; pass -k.\n"; return 1; }
    }
    if (k > MAX_K) { std::cerr << "k too large: " << k << "\n"; return 1; }

    return (encoding == "lex")
        ? run<LexEncoder>(bitmap_path, k, seqs, both_strands, quiet)
        : run<GCEncoder> (bitmap_path, k, seqs, both_strands, quiet);
}
