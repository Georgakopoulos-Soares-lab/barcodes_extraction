// K-mer index encodings.
//
// Both encoders are bijections between length-k strings over {A,C,G,T} and the
// integer range [0, 4^k). A bitmap of 4^k bits therefore has exactly one bit per
// possible k-mer, and the encoding decides which bit.
//
//   GCEncoder  (default) -- ordered by GC count first, then lexicographically
//                           (A<C<G<T) within each equal-GC block. Groups k-mers
//                           of the same GC content into contiguous index ranges,
//                           so a GC-filtered scan touches a contiguous slice
//                           instead of the whole array.
//   LexEncoder           -- plain base-4: A=0, C=1, G=2, T=3, most significant
//                           base first. 0 = AAA..A, 4^k-1 = TTT..T.
//
// Both provide encode() and decode(); decode() is the exact inverse, which is
// what lets `dump` turn absent bit positions back into sequences.
#pragma once
#include <cstdint>
#include <vector>
#include <string>

namespace bdb {

inline constexpr int MAX_K = 31;   // 4^31 fits in uint64_t index space

// ---------------------------------------------------------------- GC%-first
struct GCEncoder {
    int k;
    std::vector<std::vector<uint64_t>> C;  // binomial coefficients
    std::vector<uint64_t> pow2;
    std::vector<uint64_t> offset;          // start index of each GC block

    explicit GCEncoder(int kk)
        : k(kk), C(kk + 1, std::vector<uint64_t>(kk + 1, 0)), pow2(kk + 1, 0), offset(kk + 1, 0) {
        for (int n = 0; n <= k; ++n) {
            C[n][0] = C[n][n] = 1;
            for (int r = 1; r < n; ++r) C[n][r] = C[n - 1][r - 1] + C[n - 1][r];
        }
        pow2[0] = 1;
        for (int i = 1; i <= k; ++i) pow2[i] = pow2[i - 1] << 1;
        offset[0] = 0;
        const uint64_t twoK = pow2[k];
        for (int g = 1; g <= k; ++g) offset[g] = offset[g - 1] + C[k][g - 1] * twoK;
    }

    static const char* name() { return "gc"; }

    // UINT64_MAX if any character is not A/C/G/T (case-insensitive).
    uint64_t encode(const char* seq) const {
        int gc = 0;
        for (int i = 0; i < k; ++i) {
            unsigned char c = seq[i];
            if (c >= 'a' && c <= 'z') c &= 0xDF;
            if (c != 'A' && c != 'C' && c != 'G' && c != 'T') return UINT64_MAX;
            if (c == 'C' || c == 'G') ++gc;
        }
        uint64_t idx = offset[gc];
        int r = gc;
        for (int p = 0; p < k; ++p) {
            unsigned char c = seq[p];
            if (c >= 'a' && c <= 'z') c &= 0xDF;
            const int R = k - 1 - p;
            if ('A' < c) { int need = r;     if (need >= 0 && need <= R) idx += C[R][need] * pow2[R]; }
            if ('C' < c) { int need = r - 1; if (need >= 0 && need <= R) idx += C[R][need] * pow2[R]; }
            if ('G' < c) { int need = r - 1; if (need >= 0 && need <= R) idx += C[R][need] * pow2[R]; }
            if (c == 'C' || c == 'G') --r;
        }
        return idx;
    }

    // Exact inverse of encode(). out must have room for k chars (not NUL-terminated).
    void decode(uint64_t idx, char* out) const {
        int gc = 0;
        while (gc < k && idx >= offset[gc + 1]) ++gc;
        uint64_t r = idx - offset[gc];
        int remaining = gc;
        for (int p = 0; p < k; ++p) {
            const int R = k - 1 - p;
            for (const char cand : {'A', 'C', 'G', 'T'}) {
                const int need = (cand == 'A' || cand == 'T') ? remaining : remaining - 1;
                const uint64_t width = (need >= 0 && need <= R) ? C[R][need] * pow2[R] : 0;
                if (r < width) {
                    out[p] = cand;
                    if (cand == 'C' || cand == 'G') --remaining;
                    break;
                }
                r -= width;
            }
        }
    }

    // Index range [lo, hi) covering exactly the k-mers with this GC count.
    // Used by `dump --gc-min/--gc-max` to skip whole blocks of the bitmap.
    void gc_block(int gc_count, uint64_t* lo, uint64_t* hi) const {
        *lo = offset[gc_count];
        *hi = (gc_count < k) ? offset[gc_count + 1] : (1ULL << (2 * k));
    }
};

// ------------------------------------------------------------ base-4 lexicographic
struct LexEncoder {
    int k;
    explicit LexEncoder(int kk) : k(kk) {}
    static const char* name() { return "lex"; }

    uint64_t encode(const char* seq) const {
        uint64_t v = 0;
        for (int i = 0; i < k; ++i) {
            unsigned char c = seq[i];
            if (c >= 'a' && c <= 'z') c &= 0xDF;
            uint64_t b;
            switch (c) {
                case 'A': b = 0; break;
                case 'C': b = 1; break;
                case 'G': b = 2; break;
                case 'T': b = 3; break;
                default: return UINT64_MAX;
            }
            v = (v << 2) | b;
        }
        return v;
    }

    void decode(uint64_t idx, char* out) const {
        static const char B[4] = {'A', 'C', 'G', 'T'};
        for (int p = k - 1; p >= 0; --p) {
            out[p] = B[idx & 3u];
            idx >>= 2;
        }
    }
};

// Reverse complement of the k-mer in `in` (assumed already validated ACGT) into `out`.
inline void revcomp(const char* in, int k, char* out) {
    for (int j = 0; j < k; ++j) {
        unsigned char c = (unsigned char)in[k - 1 - j];
        if (c >= 'a' && c <= 'z') c &= 0xDF;
        out[j] = (c == 'A') ? 'T' : (c == 'C') ? 'G' : (c == 'G') ? 'C' : 'A';
    }
}

}  // namespace bdb
