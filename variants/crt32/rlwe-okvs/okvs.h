#pragma once
#include "seal/modulus.h"
#include "seal/randomgen.h"
#include "cryptoTools/Common/block.h"
#include "cryptoTools/Crypto/PRNG.h"
#include "cryptoTools/Common/Timer.h"

namespace rlweOkvs
{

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
