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
#if defined(__VAES__) && defined(__AVX512F__) && defined(__AVX512DQ__)
        __m512i rk[11], ctr[8], vp;
        __m128i sh;
        __mmask8 tail = 0xff;
#endif
        void init(oc::block seed, uint32_t width, const seal::Modulus& modulus) {
            aes.setKey(oc::block(seed.get<uint64_t>(0), 0x52534242616e6473ull));
            w = width;
            mod = modulus;
            nvec = (w + 7) / 8;
            if (w > 64) throw std::logic_error("BandPrf: band wider than 64");
#if defined(__VAES__) && defined(__AVX512F__) && defined(__AVX512DQ__)
            const unsigned b = unsigned(mod.bit_count());
            const unsigned __int128 pow = (unsigned __int128)1 << b;
            const unsigned __int128 p = mod.value();
            // h - (h >> b) * p < 2^b + 2^(64-b) * (2^b - p); two conditional
            // subtractions reduce it when this is at most 3p.
            vec = b < 62 && pow + (((unsigned __int128)1 << (64 - b)) * (pow - p)) <= 3 * p;
            for (unsigned r = 0; r < 11; ++r)
                rk[r] = _mm512_broadcast_i32x4(static_cast<__m128i>(aes.mRoundKey[r]));
            for (unsigned v = 0; v < 8; ++v)
                ctr[v] = _mm512_set_epi64(4 * v + 4, 0, 4 * v + 3, 0, 4 * v + 2, 0, 4 * v + 1, 0);
            vp = _mm512_set1_epi64((long long)mod.value());
            sh = _mm_cvtsi32_si128(int(b));
            tail = (w % 8) ? __mmask8((1u << (w % 8)) - 1) : __mmask8(0xff);
#endif
        }
        inline void row(const oc::block& key, uint64_t* out) const {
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

            bool sgauss_elimination(
                std::vector<uint64_t> &bands_flat,
                std::vector<uint64_t> &value,
                const std::vector<uint32_t> &start_pos,
                std::vector<uint64_t> &solution);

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
