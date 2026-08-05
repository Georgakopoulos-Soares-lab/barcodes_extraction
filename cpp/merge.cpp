#include <iostream>
#include <vector>
#include <string>
#include <cstdint>
#include <cstring>
#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#include <thread>
#include <atomic>
#include <algorithm>
#include "common.hpp"   // bdb::default_threads()

struct MMapFile {
    int fd{-1};
    uint8_t* data{nullptr};
    size_t size{0};
    bool owner{false};
};

static bool mmap_readonly(const std::string& path, MMapFile& mm){
    mm.fd = ::open(path.c_str(), O_RDONLY);
    if(mm.fd<0){ perror(("open "+path).c_str()); return false; }
    struct stat st{}; if(fstat(mm.fd,&st)!=0){ perror("fstat"); return false; }
    mm.size = st.st_size;
    void* map = mmap(nullptr, mm.size, PROT_READ, MAP_SHARED, mm.fd, 0);
    if(map==MAP_FAILED){ perror("mmap"); return false; }
    mm.data = reinterpret_cast<uint8_t*>(map);
    return true;
}

static bool mmap_write(const std::string& path, size_t size, MMapFile& mm){
    mm.fd = ::open(path.c_str(), O_RDWR|O_CREAT|O_TRUNC, 0644);
    if(mm.fd<0){ perror(("open "+path).c_str()); return false; }
    if(ftruncate(mm.fd, size)!=0){ perror("ftruncate"); return false; }
    void* map = mmap(nullptr, size, PROT_READ|PROT_WRITE, MAP_SHARED, mm.fd, 0);
    if(map==MAP_FAILED){ perror("mmap"); return false; }
    mm.size = size; mm.data = reinterpret_cast<uint8_t*>(map); mm.owner=true;
    std::memset(mm.data, 0, size);
    return true;
}

static void unmap(MMapFile& mm){
    if(mm.data && mm.data!=MAP_FAILED){
        if(mm.owner){ msync(mm.data, mm.size, MS_SYNC); }
        munmap(mm.data, mm.size);
    }
    if(mm.fd>=0) close(mm.fd);
    mm = {};
}

static void usage(){
    std::cerr << "Usage: merge_bitarrays -k <k> -o <output_bitarray> file1.bitarray file2.bitarray ...\n";
}

static uint64_t popcount_bytes(const uint8_t* data, size_t n){
    uint64_t total=0;
    size_t i=0; const uint64_t* p64 = reinterpret_cast<const uint64_t*>(data);
    size_t n64 = n/8;
    for(size_t j=0;j<n64;++j){ total += __builtin_popcountll(p64[j]); }
    i = n64*8;
    for(; i<n; ++i){ total += __builtin_popcount(data[i]); }
    return total;
}

int main(int argc, char** argv){
    int k=-1; std::string out_path; int argi=1;
    while(argi<argc){
        std::string a = argv[argi];
        if(a=="-k" && argi+1<argc){ k = std::stoi(argv[++argi]); }
        else if(a=="-o" && argi+1<argc){ out_path = argv[++argi]; }
        else if(a=="-h" || a=="--help"){ usage(); return 0; }
        else break;
        ++argi;
    }
    if(k<=0 || out_path.empty() || argi>=argc){ usage(); return 1; }
    if(k>31){ std::cerr << "k too large (>31)" << std::endl; return 1; }

    std::vector<std::string> inputs;
    for(int i=argi;i<argc;++i) inputs.push_back(argv[i]);
    if(inputs.empty()){ usage(); return 1; }

    uint64_t num_kmers = 1ULL << (2*k);
    size_t byte_size = (num_kmers +7)/8;

    std::vector<MMapFile> mm_inputs(inputs.size());
    for(size_t i=0;i<inputs.size();++i){
        if(!mmap_readonly(inputs[i], mm_inputs[i])) return 2;
        if(mm_inputs[i].size != byte_size){
            std::cerr << "Size mismatch for "<<inputs[i]<<" expected "<<byte_size<<" got "<<mm_inputs[i].size<<"\n";
            return 2;
        }
    }

    MMapFile mm_out; if(!mmap_write(out_path, byte_size, mm_out)) return 3;

    // Parallel OR
    unsigned threads = bdb::default_threads();
    if(threads==0) threads=4;
    std::vector<std::thread> pool;
    std::atomic<size_t> next{0};
    size_t stride = 1<<20; // 1 MiB chunks
    size_t total_chunks = (byte_size + stride -1)/stride;

    auto worker = [&](){
        while(true){
            size_t chunk = next.fetch_add(1, std::memory_order_relaxed);
            if(chunk >= total_chunks) break;
            size_t off = chunk * stride;
            size_t len = std::min(stride, byte_size - off);
            uint8_t* dst = mm_out.data + off;
            // Start with first input
            std::memcpy(dst, mm_inputs[0].data + off, len);
            for(size_t fi=1; fi<mm_inputs.size(); ++fi){
                uint8_t* d = dst;
                const uint8_t* s = mm_inputs[fi].data + off;
                size_t l=len; size_t j=0;
                // 64-bit OR
                for(; j+8<=l; j+=8){
                    uint64_t v = *reinterpret_cast<const uint64_t*>(s+j) | *reinterpret_cast<const uint64_t*>(d+j);
                    *reinterpret_cast<uint64_t*>(d+j) = v;
                }
                for(; j<l; ++j){ d[j] |= s[j]; }
            }
        }
    };

    for(unsigned t=0;t<threads;++t) pool.emplace_back(worker);
    for(auto& th: pool) th.join();

    // Stats
    uint64_t present = popcount_bytes(mm_out.data, byte_size);
    uint64_t total = num_kmers;
    uint64_t absent = total - present;
    std::cout << "k="<<k<<" total_kmers="<<total
              <<" present="<<present
              <<" absent="<<absent
              <<" present_pct="<<(100.0*present/total)
              <<" absent_pct="<<(100.0*absent/total)
              <<"\n";

    unmap(mm_out);
    for(auto& m: mm_inputs) unmap(m);
    return 0;
}
