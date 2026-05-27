#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <string>
#include <thread>
#include <chrono>
#include <mutex>
#include <atomic>
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <unordered_map>
#include <sys/mman.h>
#include <sys/stat.h>
#include <fcntl.h>
#include <unistd.h>
#ifdef __has_include
#  if __has_include(<zlib.h>)
#    include <zlib.h>
#    define HAVE_ZLIB 1
#  endif
#endif
#include "nlohmann/json.hpp"

// Base-4 encoder (lexicographic A<C<G<T). Kept for reference but not used after GC ordering change.
inline uint64_t encode_kmer(const char* seq, int k) {
    uint64_t v=0;
    for(int i=0;i<k;++i){
        unsigned char c = seq[i];
        if(c>='a' && c<='z') c = c & 0xDF; // to uppercase
        uint64_t bits;
        switch(c){
            case 'A': bits=0; break;
            case 'C': bits=1; break;
            case 'G': bits=2; break;
            case 'T': bits=3; break;
            default: return UINT64_MAX; // invalid char (any non-ACGT)
        }
        v = (v << 2) | bits;
    }
    return v;
}

// GC%-first encoder with lexicographic tie-break (A<C<G<T) within equal-GC bucket.
// Maps a length-k k-mer s over {A,C,G,T} to [0, 4^k), ordered by GC count then lex order.
// Complexity: O(k) per k-mer with O(k^2) precompute for binomials.
struct GCEncoder {
    int k;
    std::vector<std::vector<uint64_t>> C;   // binomial coefficients C[n][r]
    std::vector<uint64_t> pow2;             // pow2[n] = 2^n
    std::vector<uint64_t> offset;           // offset[g] = total count of kmers with < g GC

    explicit GCEncoder(int kk) : k(kk), C(kk+1, std::vector<uint64_t>(kk+1, 0)), pow2(kk+1,0), offset(kk+1,0) {
        // Pascal triangle
        for(int n=0;n<=k;++n){
            C[n][0]=C[n][n]=1;
            for(int r=1;r<n;++r){
                C[n][r] = C[n-1][r-1] + C[n-1][r];
            }
        }
        // Powers of two
        pow2[0]=1;
        for(int i=1;i<=k;++i) pow2[i] = pow2[i-1] << 1;
        // Offsets by GC count
        // count(k, g) = C(k,g) * 2^k; offset[g] = sum_{h=0}^{g-1} count(k,h)
        offset[0] = 0;
        uint64_t twoK = pow2[k];
        for(int g=1; g<=k; ++g){
            offset[g] = offset[g-1] + C[k][g-1] * twoK;
        }
    }

    inline static bool is_AT(unsigned char c){ return c=='A' || c=='T'; }
    inline static bool is_GC(unsigned char c){ return c=='C' || c=='G'; }

    // Return UINT64_MAX if any non-ACGT character appears
    uint64_t encode(const char* seq) const {
        // Count GC and validate
        int gc_count = 0;
        for(int i=0;i<k;++i){
            unsigned char c = seq[i];
            if(c>='a' && c<='z') c = c & 0xDF;
            if(c!='A' && c!='C' && c!='G' && c!='T') return UINT64_MAX;
            if(c=='C' || c=='G') ++gc_count;
        }
        uint64_t idx = offset[gc_count];
        int r = gc_count; // remaining GC to place
        for(int p=0; p<k; ++p){
            unsigned char c = seq[p];
            if(c>='a' && c<='z') c = c & 0xDF;
            // Try letters less than c in lex order A < C < G < T
            // A
            if('A' < c){
                int R = k-1-p;
                int need = r; // A consumes 0 GC
                if(need>=0 && need<=R) idx += C[R][need] * pow2[R];
            }
            // C
            if('C' < c){
                int R = k-1-p;
                int need = r-1; // C consumes 1 GC
                if(need>=0 && need<=R) idx += C[R][need] * pow2[R];
            }
            // G
            if('G' < c){
                int R = k-1-p;
                int need = r-1; // G consumes 1 GC
                if(need>=0 && need<=R) idx += C[R][need] * pow2[R];
            }
            // (skip T here; by definition nothing is less than 'T' except A,C,G which we handled)

            // Consume actual c
            if(c=='C' || c=='G') --r;
        }
        return idx;
    }
};

// Simple base-4 (lexicographic) encoder: A=0, C=1, G=2, T=3.
// Maps a length-k k-mer s over {A,C,G,T} to [0, 4^k), ordered as:
//   0 = AAA...A, 1 = AAA...C, ..., 4^k-1 = TTT...T
// Complexity: O(k) per k-mer, no precomputation needed.
struct LexEncoder {
    int k;

    explicit LexEncoder(int kk) : k(kk) {}

    // Return UINT64_MAX if any non-ACGT character appears
    uint64_t encode(const char* seq) const {
        uint64_t v = 0;
        for(int i=0; i<k; ++i){
            unsigned char c = seq[i];
            if(c>='a' && c<='z') c = c & 0xDF; // to uppercase
            uint64_t bits;
            switch(c){
                case 'A': bits=0; break;
                case 'C': bits=1; break;
                case 'G': bits=2; break;
                case 'T': bits=3; break;
                default: return UINT64_MAX; // invalid
            }
            v = (v << 2) | bits;
        }
        return v;
    }
};

struct WorkItem {
    int id; // key id
    std::vector<std::string> files; // fasta paths
};

struct BitArray {
    uint8_t* data; // mmap'ed
    size_t num_bits;

    BitArray(uint8_t* d, size_t nbits) : data(d), num_bits(nbits) {}

    inline void set(uint64_t idx) {
        uint64_t byte = idx >> 3; // /8
        uint8_t mask = 1u << (idx & 7u);
        // atomic OR at byte granularity to avoid data races
        // Use std::atomic_ref (C++20) not available; fallback to builtin
        __atomic_fetch_or(reinterpret_cast<unsigned char*>(data)+byte, mask, __ATOMIC_RELAXED);
    }
};

template<typename Encoder>
static void process_fasta_stream(std::istream& in, int k, const Encoder& enc, BitArray& bits) {
    std::string line;
    std::string seq; seq.reserve(1<<20);
    auto flush_seq = [&](const std::string& s){
        if((int)s.size() < k) return;
        const char* ptr = s.c_str();
        int n = (int)s.size();
        for(int i=0;i<=n-k;++i){
            uint64_t idx = enc.encode(ptr + i);
            if(idx != UINT64_MAX) bits.set(idx);
        }
    };
    while(std::getline(in,line)){
        if(!line.empty() && line[0]=='>'){
            flush_seq(seq);
            seq.clear();
        } else {
            // append sequence characters without whitespace
            for(char c: line){
                if(!std::isspace(static_cast<unsigned char>(c))) seq.push_back(c);
            }
            if((int)seq.size() > 5'000'000){ // periodically flush to reduce memory peak
                flush_seq(seq);
                // Keep trailing k-1 overlap for next window continuity
                if((int)seq.size() > k) seq.erase(0, seq.size() - (k-1)); else seq.clear();
            }
        }
    }
    flush_seq(seq);
}

#ifdef HAVE_ZLIB
template<typename Encoder>
static void process_gz_file(const std::string& path, int k, const Encoder& enc, BitArray& bits) {
    gzFile gz = gzopen(path.c_str(), "rb");
    if(!gz) { std::cerr << "Could not open gz file: "<< path <<"\n"; return; }
    const int BUF=1<<15;
    std::string current; current.reserve(1<<20);
    std::string line; line.reserve(1<<15);
    auto flush_seq = [&](const std::string& s){
        if((int)s.size() < k) return;
        const char* ptr = s.c_str();
        int n = (int)s.size();
        for(int i=0;i<=n-k;++i){
            uint64_t idx = enc.encode(ptr + i);
            if(idx != UINT64_MAX) bits.set(idx);
        }
    };

    char buf[BUF];
    int len=0;
    while((len = gzread(gz, buf, BUF)) > 0){
        for(int i=0;i<len;++i){
            char c = buf[i];
            if(c=='\n' || c=='\r'){
                if(!line.empty()){
                    if(line[0]=='>'){
                        flush_seq(current);
                        current.clear();
                    } else {
                        for(char ch: line){ if(!std::isspace((unsigned char)ch)) current.push_back(ch); }
                        if((int)current.size()>5'000'000){
                            flush_seq(current);
                            if((int)current.size()>k) current.erase(0, current.size()-(k-1)); else current.clear();
                        }
                    }
                    line.clear();
                }
            } else {
                line.push_back(c);
            }
        }
    }
    if(!line.empty()){
        if(line[0]=='>'){
            flush_seq(current);
            current.clear();
        } else {
            for(char ch: line){ if(!std::isspace((unsigned char)ch)) current.push_back(ch);}        }
    }
    flush_seq(current);
    gzclose(gz);
}
#endif

template<typename Encoder>
static void process_file(const std::string& path, int k, const Encoder& enc, BitArray& bits) {
    bool gz = false;
    if(path.size()>3 && path.substr(path.size()-3)==".gz") gz=true;
#ifdef HAVE_ZLIB
    if(gz){ process_gz_file(path,k,enc,bits); return; }
#else
    if(gz){ std::cerr << "Gz file given but zlib not available: "<<path<<"\n"; return; }
#endif
    std::ifstream in(path);
    if(!in){ std::cerr << "Could not open file: "<<path<<"\n"; return; }
    process_fasta_stream(in,k,enc,bits);
}

// Read a simple newline-delimited list of genome file paths; ignore blank lines and lines starting with '#'
static std::vector<std::string> read_file_list(const std::string& list_path){
    std::vector<std::string> out; std::ifstream in(list_path);
    if(!in){ std::cerr << "Cannot open input list: "<<list_path<<"\n"; return out; }
    std::string line;
    while(std::getline(in,line)){
        // trim leading/trailing whitespace
        auto start = line.find_first_not_of(" \t\r\n");
        if(start==std::string::npos) continue;
        auto end = line.find_last_not_of(" \t\r\n");
        std::string t = line.substr(start, end-start+1);
        if(t.empty()) continue;
        if(t[0]=='#') continue;
        out.push_back(std::move(t));
    }
    return out;
}

struct Scheduler {
    std::vector<WorkItem> items;
    std::atomic<size_t> next{0};
    std::atomic<size_t> files_processed{0};
    Scheduler(std::vector<WorkItem> it): items(std::move(it)) {}
    bool get_next(WorkItem& out){
        size_t idx = next.fetch_add(1, std::memory_order_relaxed);
        if(idx >= items.size()) return false;
        out = items[idx];
        return true;
    }
};

template<typename Encoder>
static void worker_thread(int k, const Encoder& enc, BitArray& bitarray, Scheduler& sched) {
    WorkItem item;
    while(sched.get_next(item)){
        for(const auto& f : item.files){
            process_file(f,k,enc,bitarray);
            sched.files_processed.fetch_add(1, std::memory_order_relaxed);
        }
    }
}

static void progress_thread(const Scheduler& sched, int k, const std::string part_label, size_t total_files, size_t total_keys, int interval_minutes) {
    using namespace std::chrono;
    auto start = steady_clock::now();
    size_t last_report = 0;
    while(true){
        std::this_thread::sleep_for(minutes(interval_minutes));
        size_t done = sched.files_processed.load(std::memory_order_relaxed);
        size_t keys_done = std::min(sched.next.load(std::memory_order_relaxed), total_keys);
        if(done == last_report && done == total_files) break; // finished
        last_report = done;
        double pct = total_files? (100.0*done/total_files):0.0;
        auto elapsed = duration_cast<minutes>(steady_clock::now() - start).count();
        std::cerr << "[progress]["<<part_label<<"] elapsed_min="<<elapsed
                  <<" k="<<k
                  <<" files_done="<<done<<"/"<<total_files
                  <<" ("<<pct<<"%) keys="<<keys_done<<"/"<<total_keys
                  <<"\n";
        if(done >= total_files) break;
    }
}

static void usage(){
    std::cerr << "Usage: barcodes -k <kmer_len> (-l <input_genomes.txt> | -j <scheduler.json>) -o <output_prefix> [-t threads] [--progress-minutes M] [--encoding gc|lex]" << "\n";
    std::cerr << "  -l <file> : newline-delimited file with full paths to genomes (FASTA or .gz).\n";
    std::cerr << "  -j <file> : JSON scheduler mode (object of key->array of file paths).\n";
    std::cerr << "             (Compatibility: also accepts objects with a string field 'path'.)\n";
    std::cerr << "  -t <n>    : threads (CPUs) to use; each thread processes files from a shared queue.\n";
    std::cerr << "  --progress-minutes M : interval between progress reports (default 5).\n";
    std::cerr << "  --encoding <mode> : k-mer encoding: 'gc' (GC%-first, default) or 'lex' (lexicographic base-4).\n";
    std::cerr << "Notes: A single global bit array is updated atomically by all threads.\n";
}

static std::vector<std::string> parse_scheduler_bucket(const nlohmann::json& arr, const std::string& key) {
    if(!arr.is_array()){
        throw std::runtime_error("Scheduler key '" + key + "' value is not an array");
    }
    std::vector<std::string> out;
    out.reserve(arr.size());
    size_t i = 0;
    for(const auto& el : arr){
        if(el.is_string()){
            out.push_back(el.get<std::string>());
            ++i;
            continue;
        }
        if(el.is_object()){
            auto it = el.find("path");
            if(it != el.end() && it->is_string()){
                out.push_back(it->get<std::string>());
                ++i;
                continue;
            }
        }
        throw std::runtime_error(
            "Scheduler key '" + key + "' element[" + std::to_string(i) + "] is neither a string nor an object with string field 'path'");
    }
    return out;
}

// Template pipeline: shared by all encoder types (GCEncoder, LexEncoder, etc.)
template<typename Encoder>
static int run_pipeline(int k, const std::string& out_prefix, Scheduler& sched, int threads,
                        int progress_minutes, const std::string& part_label, const std::string& enc_name) {
    uint64_t num_kmers = 1ULL << (2*k);
    uint64_t byte_size = (num_kmers +7)/8;
    double miB = byte_size / (1024.0*1024.0);
    double giB = byte_size / (1024.0*1024.0*1024.0);
    std::cerr << "Allocating bit array for "<< num_kmers <<" kmers (~"<< miB <<" MiB, "<< giB <<" GiB) encoding=" << enc_name << "\n";
    std::string bitfile = out_prefix + ".bitarray";
    int fd = ::open(bitfile.c_str(), O_RDWR | O_CREAT | O_TRUNC, 0644);
    if(fd<0){ perror("open bitfile"); return 1; }
    if(ftruncate(fd, byte_size)!=0){ perror("ftruncate"); return 1; }
    void* map = mmap(nullptr, byte_size, PROT_READ|PROT_WRITE, MAP_SHARED, fd, 0);
    if(map==MAP_FAILED){ perror("mmap"); return 1; }
    uint8_t* bitdata = reinterpret_cast<uint8_t*>(map);
    std::memset(bitdata, 0, byte_size);

    if(threads <=0) threads = 1;
    std::cerr << "Using "<<threads<<" threads\n";

    // Precompute totals for progress
    size_t total_files = 0; for(const auto& wi: sched.items) total_files += wi.files.size();
    size_t total_keys = sched.items.size();
    double avg_per_thread = threads>0 ? (double)total_files / threads : total_files;
    std::cerr << "[info]["<<part_label<<"] keys_selected="<<total_keys
              <<" total_files="<<total_files
              <<" avg_files_per_thread~="<<avg_per_thread
              <<"\n";

    BitArray bitarray(bitdata, num_kmers);
    Encoder encoder(k);

    std::vector<std::thread> pool;
    std::thread prog;
    if(threads > 1) {
        if(progress_minutes <=0) progress_minutes = 5;
        prog = std::thread(progress_thread, std::cref(sched), k, part_label, total_files, total_keys, progress_minutes);
    }
    for(int i=0;i<threads;++i){
        pool.emplace_back(worker_thread<Encoder>, k, std::cref(encoder), std::ref(bitarray), std::ref(sched));
    }
    for(auto& th: pool) th.join();
    if(prog.joinable()) prog.join();

    // Optional stats: count set bits (present) and zeros (barcodes/unseen)
    uint64_t present=0;
    {
        const uint64_t* p64 = reinterpret_cast<const uint64_t*>(bitdata);
        size_t n64 = byte_size/8; size_t rem = byte_size % 8;
        for(size_t i=0;i<n64;++i){ present += __builtin_popcountll(p64[i]); }
        const uint8_t* p8 = reinterpret_cast<const uint8_t*>(bitdata + n64*8);
        for(size_t i=0;i<rem;++i){ present += __builtin_popcount((unsigned)p8[i]); }
    }
    uint64_t unseen = num_kmers - present;

    if(msync(bitdata, byte_size, MS_SYNC)!=0){ perror("msync"); }
    munmap(bitdata, byte_size);
    close(fd);

    std::cerr << "[done]["<<part_label<<"] files_done="<<sched.files_processed.load()<<"/"<<total_files
              <<" keys="<<std::min(sched.next.load(), total_keys)<<"/"<<total_keys
              <<" bitarray="<<bitfile
              <<" encoding="<<enc_name
              <<" present="<<present
              <<" unseen(barcodes)="<<unseen
              <<"\n";
    return 0;
}

int main(int argc, char** argv){
    int k=-1; std::string json_path; std::string list_path; std::string out_prefix; int threads = std::thread::hardware_concurrency();
    int start_id = -1; int end_id = -1; // optional contiguous filtering
    int part_index = -1; int part_count = -1; // optional round-robin filtering
    int progress_minutes = 5; // default interval
    std::string encoding = "gc"; // "gc" (GC%-first) or "lex" (lexicographic base-4)
    for(int i=1;i<argc;++i){
        std::string a = argv[i];
        if(a=="-k" && i+1<argc){ k = std::stoi(argv[++i]); }
    else if(a=="-j" && i+1<argc){ json_path = argv[++i]; }
    else if(a=="-l" && i+1<argc){ list_path = argv[++i]; }
        else if(a=="-o" && i+1<argc){ out_prefix = argv[++i]; }
        else if(a=="-t" && i+1<argc){ threads = std::stoi(argv[++i]); }
        else if(a=="--start-id" && i+1<argc){ start_id = std::stoi(argv[++i]); }
        else if(a=="--end-id" && i+1<argc){ end_id = std::stoi(argv[++i]); }
        else if(a=="--part-index" && i+1<argc){ part_index = std::stoi(argv[++i]); }
    else if(a=="--part-count" && i+1<argc){ part_count = std::stoi(argv[++i]); }
    else if(a=="--progress-minutes" && i+1<argc){ progress_minutes = std::stoi(argv[++i]); }
        else if(a=="--encoding" && i+1<argc){ encoding = argv[++i]; }
        else if(a=="-h"||a=="--help"){ usage(); return 0; }
        else { std::cerr << "Unknown arg: "<<a<<"\n"; usage(); return 1; }
    }
    if(k<=0 || out_prefix.empty()) { usage(); return 1; }
    if((json_path.empty() && list_path.empty()) || (!json_path.empty() && !list_path.empty())){
        std::cerr << "Provide exactly one of -l <input_genomes.txt> or -j <scheduler.json>.\n"; return 1;
    }
    if(k>31){ std::cerr << "k too large (max 31 to keep 4^k within 2^(2k) fit in 64-bit index)."<<"\n"; return 1; }
    if((start_id < 0 && end_id >=0) || (start_id >=0 && end_id <0)){
        std::cerr << "Both --start-id and --end-id must be provided together.\n"; return 1; }
    bool use_range = (start_id>=0 && end_id>=0);
    bool use_part = (part_index>=0 || part_count>=0);
    if(use_range && use_part){ std::cerr << "Cannot combine range filtering with part round-robin filtering.\n"; return 1; }
    if(use_part){
        if(part_index<0 || part_count<=0){ std::cerr << "Both --part-index and --part-count required.\n"; return 1; }
        if(part_index < 0 || part_index >= part_count){ std::cerr << "--part-index out of range.\n"; return 1; }
    }
    if(use_range && start_id > end_id){ std::cerr << "start-id > end-id invalid\n"; return 1; }
    if(encoding != "gc" && encoding != "lex"){
        std::cerr << "Invalid --encoding '" << encoding << "'. Must be 'gc' or 'lex'.\n"; return 1;
    }

    // Build work items from either a simple list (-l) or legacy scheduler json (-j)
    std::vector<WorkItem> items;
    if(!list_path.empty()){
        auto paths = read_file_list(list_path);
        if(paths.empty()){ std::cerr << "No inputs in list: "<<list_path<<"\n"; return 1; }
        int id=0;
        for(const auto& p: paths){ WorkItem wi; wi.id = id++; wi.files = std::vector<std::string>{p}; items.push_back(std::move(wi)); }
    } else {
        // Load scheduler.json EARLY (before large allocation) to fail fast if missing
        std::ifstream jin(json_path);
        if(!jin){ std::cerr << "Cannot open scheduler json: "<<json_path<<"\n"; return 1; }
        std::stringstream buffer; buffer << jin.rdbuf();
        auto j = nlohmann::json::parse(buffer.str());
        if(!j.is_object()){ std::cerr << "scheduler json root must be object\n"; return 1; }
        for(const auto& kv : j.items()){
            int id = std::stoi(kv.key());
            if(use_range && (id < start_id || id > end_id)) continue; // skip outside range
            if(use_part && (id % part_count) != part_index) continue; // round-robin filter
            WorkItem wi; wi.id = id;
            const auto& arr = kv.value();
            try {
                wi.files = parse_scheduler_bucket(arr, kv.key());
            } catch(const std::exception& e) {
                std::cerr << "Error parsing scheduler bucket for key "<<kv.key()<<": "<<e.what()<<"\n";
                return 1;
            }
            items.push_back(std::move(wi));
        }
    }
    std::sort(items.begin(), items.end(), [](auto& a, auto& b){ return a.id < b.id; });
    if(items.empty()){ std::cerr << "No scheduler items selected after filtering."<<"\n"; return 1; }

    Scheduler sched(std::move(items));

    // Determine part label for logging
    std::string part_label = "all";
    if(use_part){ part_label = std::string("part_") + std::to_string(part_index+1); }
    else if(use_range){ part_label = std::to_string(start_id) + "_" + std::to_string(end_id); }

    // Dispatch to the right encoder
    if(encoding == "lex"){
        return run_pipeline<LexEncoder>(k, out_prefix, sched, threads, progress_minutes, part_label, encoding);
    } else {
        return run_pipeline<GCEncoder>(k, out_prefix, sched, threads, progress_minutes, part_label, encoding);
    }
}
