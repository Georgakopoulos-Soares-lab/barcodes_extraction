// Shared plumbing: bit arrays, mmap, thread-count detection, gz line reading.
#pragma once
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>
#include <thread>
#include <fcntl.h>
#include <unistd.h>
#include <sys/mman.h>
#include <sys/stat.h>
#ifdef __linux__
#  include <sched.h>
#endif
#ifdef HAVE_ZLIB
#  include <zlib.h>
#endif

namespace bdb {

// Number of cores we are actually allowed to run on.
//
// std::thread::hardware_concurrency() reports the machine's core count, which is
// wrong under a cgroup/cpuset -- inside a Slurm allocation or a container it can
// over-report by 100x and we would oversubscribe badly. The CPU affinity mask is
// the number the scheduler will actually honour.
inline int default_threads() {
#ifdef __linux__
    cpu_set_t set;
    CPU_ZERO(&set);
    if (sched_getaffinity(0, sizeof(set), &set) == 0) {
        const int n = CPU_COUNT(&set);
        if (n > 0) return n;
    }
#endif
    const unsigned n = std::thread::hardware_concurrency();
    return n > 0 ? (int)n : 1;
}

// ------------------------------------------------------------------ bit array
struct BitArray {
    uint8_t* data = nullptr;
    uint64_t num_bits = 0;

    BitArray() = default;
    BitArray(uint8_t* d, uint64_t nbits) : data(d), num_bits(nbits) {}

    // Byte-granular atomic OR: eight k-mers share a byte, so concurrent setters
    // touching the same byte must not lose each other's bits.
    inline void set(uint64_t idx) {
        __atomic_fetch_or(reinterpret_cast<unsigned char*>(data) + (idx >> 3),
                          (uint8_t)(1u << (idx & 7u)), __ATOMIC_RELAXED);
    }
    inline bool test(uint64_t idx) const {
        return (data[idx >> 3] >> (idx & 7u)) & 1u;
    }
};

inline uint64_t bitmap_bytes_for_k(int k) { return ((1ULL << (2 * k)) + 7) / 8; }

// Infer k from a bitmap file size; 0 if the size matches no k.
inline int infer_k_from_size(uint64_t bytes) {
    for (int k = 1; k <= 31; ++k) if (bitmap_bytes_for_k(k) == bytes) return k;
    return 0;
}

struct MappedFile {
    int fd = -1;
    uint8_t* data = nullptr;
    size_t size = 0;
    bool writable = false;

    bool open_ro(const std::string& path) {
        fd = ::open(path.c_str(), O_RDONLY);
        if (fd < 0) { perror(("open " + path).c_str()); return false; }
        struct stat st{};
        if (fstat(fd, &st) != 0) { perror("fstat"); return false; }
        size = (size_t)st.st_size;
        void* m = mmap(nullptr, size, PROT_READ, MAP_SHARED, fd, 0);
        if (m == MAP_FAILED) { perror("mmap"); return false; }
        data = (uint8_t*)m;
        return true;
    }

    // create_or_keep: when keep is true an existing file of the right size is
    // opened without truncation, so its bits survive (used by --resume).
    bool open_rw(const std::string& path, uint64_t want_bytes, bool keep) {
        struct stat st{};
        const bool reuse = keep && ::stat(path.c_str(), &st) == 0 && (uint64_t)st.st_size == want_bytes;
        int flags = O_RDWR | O_CREAT | (reuse ? 0 : O_TRUNC);
        fd = ::open(path.c_str(), flags, 0644);
        if (fd < 0) { perror(("open " + path).c_str()); return false; }
        if (ftruncate(fd, (off_t)want_bytes) != 0) { perror("ftruncate"); return false; }
        size = (size_t)want_bytes;
        void* m = mmap(nullptr, size, PROT_READ | PROT_WRITE, MAP_SHARED, fd, 0);
        if (m == MAP_FAILED) { perror("mmap"); return false; }
        data = (uint8_t*)m;
        writable = true;
        if (!reuse) std::memset(data, 0, size);
        return !reuse ? true : true;
    }

    void close_map() {
        if (data) {
            if (writable) msync(data, size, MS_SYNC);
            munmap(data, size);
            data = nullptr;
        }
        if (fd >= 0) { ::close(fd); fd = -1; }
    }
    ~MappedFile() { close_map(); }
};

inline uint64_t popcount_bytes(const uint8_t* d, size_t n) {
    uint64_t total = 0;
    const uint64_t* p64 = reinterpret_cast<const uint64_t*>(d);
    const size_t n64 = n / 8, rem = n % 8;
    for (size_t i = 0; i < n64; ++i) total += (uint64_t)__builtin_popcountll(p64[i]);
    for (size_t i = 0; i < rem; ++i) total += (uint64_t)__builtin_popcount((unsigned)d[n64 * 8 + i]);
    return total;
}

// ------------------------------------------------------------------ gz reader
#ifdef HAVE_ZLIB
// gzopen/gzread read uncompressed files transparently, so one path covers .gz
// and plain FASTA/FASTQ alike.
struct LineReader {
    gzFile gz = nullptr;
    std::vector<char> buf;
    size_t pos = 0, len = 0;
    bool ok = false;

    explicit LineReader(const std::string& path) : buf(1u << 20) {
        gz = gzopen(path.c_str(), "rb");
        ok = (gz != nullptr);
        if (ok) gzbuffer(gz, 1u << 20);
    }
    ~LineReader() { if (gz) gzclose(gz); }
    LineReader(const LineReader&) = delete;
    LineReader& operator=(const LineReader&) = delete;

    bool next(std::string& line) {
        line.clear();
        for (;;) {
            if (pos >= len) {
                const int r = gzread(gz, buf.data(), (unsigned)buf.size());
                if (r <= 0) return !line.empty();
                len = (size_t)r; pos = 0;
            }
            void* nl = memchr(buf.data() + pos, '\n', len - pos);
            if (nl) {
                const size_t idx = (char*)nl - buf.data();
                line.append(buf.data() + pos, idx - pos);
                pos = idx + 1;
                if (!line.empty() && line.back() == '\r') line.pop_back();
                return true;
            }
            line.append(buf.data() + pos, len - pos);
            pos = len;
        }
    }
};
#endif

}  // namespace bdb
