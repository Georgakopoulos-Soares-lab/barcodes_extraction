#include <iostream>
#include <string>
#include <cstdint>
#include <cstring>
#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#include <algorithm>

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

static uint64_t popcount_bytes(const uint8_t* data, size_t n){
    uint64_t total=0;
    size_t i=0; const uint64_t* p64 = reinterpret_cast<const uint64_t*>(data);
    size_t n64 = n/8;
    for(size_t j=0;j<n64;++j){ total += __builtin_popcountll(p64[j]); }
    i = n64*8;
    for(; i<n; ++i){ total += __builtin_popcount(data[i]); }
    return total;
}

static void usage(){
    std::cerr << "Usage: extract_barcodes -k <k> -i <present.bitarray> -o <output_bitarray> [--encoding gc|lex]\n";
    std::cerr << "\n";
    std::cerr << "Reads a presence bitarray (bit=1 means k-mer observed) and writes the\n";
    std::cerr << "barcode/absent bitarray (bit=1 means k-mer NOT observed).\n";
    std::cerr << "Also validates the input file size matches k (expects (4^k+7)/8 bytes).\n";
    std::cerr << "  --encoding <mode> : encoding used by the source bitarray: 'gc' (GC%-first, default) or 'lex' (lexicographic base-4).\n";
    std::cerr << "                     This does not affect the bit manipulation (encoding-agnostic) but is included in output for provenance.\n";
}

int main(int argc, char** argv){
    int k=-1;
    std::string in_path;
    std::string out_path;
    std::string encoding = "gc";

    for(int i=1;i<argc;++i){
        std::string a = argv[i];
        if(a=="-k" && i+1<argc){ k = std::stoi(argv[++i]); }
        else if(a=="-i" && i+1<argc){ in_path = argv[++i]; }
        else if(a=="-o" && i+1<argc){ out_path = argv[++i]; }
        else if(a=="--encoding" && i+1<argc){ encoding = argv[++i]; }
        else if(a=="-h" || a=="--help"){ usage(); return 0; }
        else { std::cerr << "Unknown arg: "<<a<<"\n"; usage(); return 2; }
    }

    if(k<=0 || k>31 || in_path.empty() || out_path.empty()){
        usage();
        return 2;
    }
    if(encoding != "gc" && encoding != "lex"){
        std::cerr << "Invalid --encoding '" << encoding << "'. Must be 'gc' or 'lex'.\n"; return 2;
    }

    const uint64_t num_kmers = 1ULL << (2*k); // 4^k
    const uint64_t byte_size = (num_kmers + 7) / 8;
    const unsigned tail_bits = (unsigned)(num_kmers & 7ULL);
    const uint8_t tail_mask = tail_bits ? (uint8_t)((1u << tail_bits) - 1u) : 0xFFu;

    MMapFile in;
    if(!mmap_readonly(in_path, in)) return 3;
    if(in.size != byte_size){
        std::cerr << "Invalid input size for k="<<k<<". Expected "<<byte_size<<" bytes, got "<<in.size<<" bytes.\n";
        unmap(in);
        return 4;
    }

    const uint64_t present = popcount_bytes(in.data, in.size);
    const uint64_t absent = num_kmers - present;

    MMapFile out;
    if(!mmap_write(out_path, byte_size, out)){
        unmap(in);
        return 5;
    }

    // Invert (present -> absent) and clear padding bits in last byte.
    for(size_t i=0;i<byte_size;++i){
        out.data[i] = (uint8_t)~in.data[i];
    }
    if(tail_bits){
        out.data[byte_size - 1] &= tail_mask;
    }

    std::cout << "k="<<k
              <<" total_kmers="<<num_kmers
              <<" present="<<present
              <<" absent="<<absent
              <<" present_pct="<<(100.0*present/num_kmers)
              <<" absent_pct="<<(100.0*absent/num_kmers)
              <<" encoding="<<encoding
              <<"\n";

    unmap(out);
    unmap(in);
    return 0;
}
