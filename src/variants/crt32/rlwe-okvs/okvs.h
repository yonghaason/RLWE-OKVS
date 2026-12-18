#pragma once
#include "seal/modulus.h"
#include "seal/randomgen.h"
#include "seal/util/uintarithsmallmod.h"
#include "cryptoTools/Common/block.h"
#include "cryptoTools/Crypto/AES.h"
#include "cryptoTools/Crypto/PRNG.h"
#include "cryptoTools/Common/Timer.h"

#include <immintrin.h>
#include <cstring>

namespace rlweOkvs
{
    // Band entries of one row from fixed-key AES in a correlation-robust
    // mode, two entries for each block. row() writes 8*nvec entries; the
    // entries past the band width are zero.
    struct BandPrf {
        oc::AES aes;
        uint32_t w = 0, nvec = 0;
        seal::Modulus mod;
        bool vec = false;
        // Composite modulus P = p0 * p1: an entry is the pair of its residues,
        // stored as r0 + 2^32 * r1. Each residue is floor(x * p / 2^128) for
        // 128 fresh output bits x, so its bias is below 2^-96.
        static constexpr uint64_t kP0 = 2147565569ULL, kP1 = 2148155393ULL;
        bool crt = false;
#if defined(__VAES__) && defined(__AVX512F__) && defined(__AVX512DQ__)
        __m512i rk[11], ctr[8], vp;
        __m128i sh;
        __mmask8 tail = 0xff;
        __m512i ctrCrt[8][4], vp0, vp1;
#endif
        static inline uint64_t mulShift128(const oc::block& x, uint64_t p) {
            const unsigned __int128 c = ((unsigned __int128)x.get<uint64_t>(0) * p) >> 64;
            return uint64_t(((unsigned __int128)x.get<uint64_t>(1) * p + c) >> 64);
        }
#if defined(__VAES__) && defined(__AVX512F__) && defined(__AVX512DQ__) && defined(__AVX512BW__)
        // floor(x * p / 2^128) for the four 128-bit lanes; results in the low
        // four quadwords of the return value.
        static inline __m256i mulShiftVec(__m512i s, __m512i p) {
            const __m512i a = _mm512_mul_epu32(s, p);
            const __m512i b = _mm512_mul_epu32(_mm512_srli_epi64(s, 32), p);
            const __m512i c = _mm512_srli_epi64(_mm512_add_epi64(b, _mm512_srli_epi64(a, 32)), 32);
            const __m512i v = _mm512_add_epi64(a, _mm512_bslli_epi128(c, 8));
            const __m512i w = _mm512_add_epi64(b, _mm512_srli_epi64(v, 32));
            return _mm512_castsi512_si256(_mm512_maskz_compress_epi64(0xAA, _mm512_srli_epi64(w, 32)));
        }
#endif
        void init(oc::block seed, uint32_t width, const seal::Modulus& modulus) {
            aes.setKey(oc::block(seed.get<uint64_t>(0), 0x52534242616e6473ull));
            w = width;
            mod = modulus;
            nvec = (w + 7) / 8;
            if (w > 64) throw std::logic_error("BandPrf: band wider than 64");
            crt = modulus.value() == kP0 * kP1;
#if defined(__VAES__) && defined(__AVX512F__) && defined(__AVX512DQ__)
            const unsigned b = unsigned(mod.bit_count());
            const unsigned __int128 pow = (unsigned __int128)1 << b;
            const unsigned __int128 p = mod.value();
            // h - (h >> b) * p < 2^b + 2^(64-b) * (2^b - p); two conditional
            // subtractions reduce it when this is at most 3p.
            vec = !crt && b < 62 && pow + (((unsigned __int128)1 << (64 - b)) * (pow - p)) <= 3 * p;
            for (unsigned r = 0; r < 11; ++r)
                rk[r] = _mm512_broadcast_i32x4(static_cast<__m128i>(aes.mRoundKey[r]));
            for (unsigned v = 0; v < 8; ++v)
                ctr[v] = _mm512_set_epi64(4 * v + 4, 0, 4 * v + 3, 0, 4 * v + 2, 0, 4 * v + 1, 0);
            vp = _mm512_set1_epi64((long long)mod.value());
            sh = _mm_cvtsi32_si128(int(b));
            tail = (w % 8) ? __mmask8((1u << (w % 8)) - 1) : __mmask8(0xff);
            // Entry j uses the counters 2j + 1 (first factor) and 2j + 2.
            for (unsigned v = 0; v < 8; ++v)
                for (unsigned z = 0; z < 4; ++z) {
                    const long long f = z / 2, j0 = 8 * v + 4 * (z % 2);
                    ctrCrt[v][z] = _mm512_set_epi64(2 * (j0 + 3) + f + 1, 0, 2 * (j0 + 2) + f + 1, 0,
                                                    2 * (j0 + 1) + f + 1, 0, 2 * j0 + f + 1, 0);
                }
            vp0 = _mm512_set1_epi64((long long)kP0);
            vp1 = _mm512_set1_epi64((long long)kP1);
#endif
        }
        inline void rowCrt(const oc::block& key, uint64_t* out) const {
#if defined(__VAES__) && defined(__AVX512F__) && defined(__AVX512DQ__) && defined(__AVX512BW__)
            const __m512i k = _mm512_broadcast_i32x4(static_cast<__m128i>(key));
            for (uint32_t v = 0; v < nvec; ++v) {
                __m256i r[4];
                for (unsigned z = 0; z < 4; ++z) {
                    const __m512i in = _mm512_xor_si512(k, ctrCrt[v][z]);
                    __m512i s = _mm512_xor_si512(in, rk[0]);
                    for (unsigned q = 1; q < 10; ++q) s = _mm512_aesenc_epi128(s, rk[q]);
                    s = _mm512_aesenclast_epi128(s, rk[10]);
                    r[z] = mulShiftVec(_mm512_xor_si512(s, in), z < 2 ? vp0 : vp1);
                }
                const __m512i r0 = _mm512_inserti64x4(_mm512_castsi256_si512(r[0]), r[1], 1);
                const __m512i r1 = _mm512_inserti64x4(_mm512_castsi256_si512(r[2]), r[3], 1);
                __m512i x = _mm512_or_si512(r0, _mm512_slli_epi64(r1, 32));
                if (v + 1 == nvec) x = _mm512_maskz_mov_epi64(tail, x);
                _mm512_storeu_si512(out + 8 * v, x);
            }
#else
            rowCrtScalar(key, out);
#endif
        }
        inline void rowCrtScalar(const oc::block& key, uint64_t* out) const {
            for (uint32_t j = 0; j < w; ++j) {
                oc::block in[2] = {key ^ oc::block(2 * j + 1, 0), key ^ oc::block(2 * j + 2, 0)}, enc[2];
                aes.ecbEncBlocks(in, 2, enc);
                out[j] = mulShift128(enc[0] ^ in[0], kP0) | (mulShift128(enc[1] ^ in[1], kP1) << 32);
            }
            for (uint32_t j = w; j < 8 * nvec; ++j) out[j] = 0;
        }
        // The value in [0, P) of a packed entry.
        static inline uint64_t composeCrt(uint64_t packed) {
            static const uint64_t inv = [] {
                uint64_t x = 1, b = kP0 % kP1, e = kP1 - 2;  // Fermat inverse of p0 mod p1
                for (; e; e >>= 1, b = uint64_t((unsigned __int128)b * b % kP1))
                    if (e & 1) x = uint64_t((unsigned __int128)x * b % kP1);
                return x;
            }();
            const uint64_t r0 = packed & 0xffffffffull, r1 = packed >> 32;
            const uint64_t d = (r1 + kP1 - r0 % kP1) % kP1;
            return r0 + kP0 * (d * inv % kP1);
        }
        inline void row(const oc::block& key, uint64_t* out) const {
            if (crt) { rowCrt(key, out); return; }
#if defined(__VAES__) && defined(__AVX512F__) && defined(__AVX512DQ__)
            if (vec) {
                const __m512i k = _mm512_broadcast_i32x4(static_cast<__m128i>(key));
                for (uint32_t v = 0; v < nvec; ++v) {
                    const __m512i in = _mm512_xor_si512(k, ctr[v]);
                    __m512i s = _mm512_xor_si512(in, rk[0]);
                    for (unsigned r = 1; r < 10; ++r) s = _mm512_aesenc_epi128(s, rk[r]);
                    s = _mm512_aesenclast_epi128(s, rk[10]);
                    const __m512i hsh = _mm512_xor_si512(s, in);
                    __m512i x = _mm512_sub_epi64(
                        hsh, _mm512_mullo_epi64(_mm512_srl_epi64(hsh, sh), vp));
                    x = _mm512_min_epu64(x, _mm512_sub_epi64(x, vp));
                    x = _mm512_min_epu64(x, _mm512_sub_epi64(x, vp));
                    if (v + 1 == nvec) x = _mm512_maskz_mov_epi64(tail, x);
                    _mm512_storeu_si512(out + 8 * v, x);
                }
                return;
            }
#endif
            constexpr uint32_t maxBlocks = 32;
            const uint32_t nb = (w + 1) / 2;
            oc::block in[maxBlocks], enc[maxBlocks];
            for (uint32_t j = 0; j < nb; ++j) in[j] = key ^ oc::block(j + 1, 0);
            aes.ecbEncBlocks(in, nb, enc);
            for (uint32_t j = 0; j < w; ++j) {
                const oc::block hh = enc[j / 2] ^ in[j / 2];
                out[j] = seal::util::barrett_reduce_64(hh.get<uint64_t>(j & 1), mod);
            }
            for (uint32_t j = w; j < 8 * nvec; ++j) out[j] = 0;
        }
    };


    void mat_vec_mult_band_flat(
        const std::vector<uint64_t> &bands_flat,
        const std::vector<uint32_t> &s,
        const std::vector<uint64_t> &x,
        const seal::Modulus &modulus,
        std::vector<uint64_t> &result);

    void mat_vec_mult_spaced_band_flat(
        const std::vector<uint64_t> &bands_flat,
        const std::vector<uint32_t> &start_pos,
        uint32_t t,
        const seal::Modulus &modulus,
        const std::vector<uint64_t> &x,
        std::vector<uint64_t> &result);

    class PrimeFieldOkvs : public oc::TimerAdapter
    {
        seal::Modulus mModulus;
        uint32_t mN;
        uint32_t mM;
        uint32_t mW;
        uint32_t mSpacing;
        bool mUseSessionRowMap = false;
        oc::block mRowMapSeed = oc::ZeroBlock;

        public:
            // Opt-in cryptographic row map for the uniform start-position model.
            // Coefficients retain the original independent seed argument.
            void setRowMapSeed(oc::block seed) {
                mUseSessionRowMap = true;
                mRowMapSeed = seed;
            }
            static bool reduceStartCandidate(uint64_t candidate, uint32_t range,
                                             uint32_t& start);
            // Start position of `key` under the row map: fixed-key AES keyed
            // by the session seed, with rejection to the range.
            static uint32_t sessionStart(oc::block key, oc::block sessionSeed,
                                         uint32_t range);

            void init(uint32_t n, uint32_t m, uint32_t w, seal::Modulus modulus)
            {
                mN = n;
                mM = m;
                mW = w;
                mModulus = modulus;
            };

            void generate_band(
                const std::vector<oc::block> &key,
                std::vector<uint64_t> &bands_flat,
                std::vector<uint32_t> &start_pos,
                oc::block seed);

            bool sgauss_elimination_sorted(
                std::vector<uint64_t>& bands, std::vector<uint64_t>& values,
                const std::vector<uint32_t>& positions, const std::vector<uint32_t>& permutation,
                std::vector<uint64_t>& solution);
            void generate_starts(
                const std::vector<oc::block> &key,
                std::vector<uint32_t> &start_pos) const;

            // Encode with rows generated in sorted order just before the
            // elimination reaches them, and vectorized row updates.
            bool encodeFast(
                const std::vector<oc::block> &key,
                const std::vector<uint64_t> &value,
                std::vector<uint64_t> &encoded,
                oc::block seed);
            bool encodeFastField(
                const std::vector<oc::block> &key,
                const std::vector<uint64_t> &value,
                std::vector<uint64_t> &encoded,
                oc::block seed, const seal::Modulus& field, int crtField);

            bool sgauss_elimination(
                std::vector<uint64_t> &bands_flat,
                std::vector<uint64_t> &value,
                const std::vector<uint32_t> &start_pos,
                std::vector<uint64_t> &solution);

            static constexpr uint64_t crtP0 = 2147565569ULL, crtP1 = 2148155393ULL;
            static constexpr uint64_t crtProduct = crtP0 * crtP1;
            static uint64_t uniformResidue(oc::PRNG& prng, uint64_t modulus);

            bool encode(
                const std::vector<oc::block> &key,
                const std::vector<uint64_t> &value,
                std::vector<uint64_t> &encoded,
                oc::block seed = oc::ZeroBlock);

            void decode(
                const std::vector<oc::block> &key,
                const std::vector<uint64_t> &encoded,
                std::vector<uint64_t> &decoded,
                oc::block seed = oc::ZeroBlock);
    };
}
