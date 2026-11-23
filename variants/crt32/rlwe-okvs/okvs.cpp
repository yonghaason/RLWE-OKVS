#include "okvs.h"

#include "seal/util/common.h"
#include "seal/util/numth.h"
#include "seal/util/uintarithsmallmod.h"
#define XXH_INLINE_ALL
#include "xxhash.h"
#include <numeric>
#include <algorithm>
#include <cassert>
#include <stdexcept>
#include "cryptoTools/Crypto/RandomOracle.h"

using namespace std;
using namespace seal;
using namespace seal::util;
using namespace oc;

static inline uint64_t invert_uint_mod_prime_u64(uint64_t value, uint64_t modulus)
{
    __int128 t = 0;
    __int128 new_t = 1;

    uint64_t r = modulus;
    uint64_t new_r = value;

    while (new_r != 0)
    {
        const uint64_t q = r / new_r;
        const uint64_t tmp_r = r - q * new_r;

        r = new_r;
        new_r = tmp_r;

        const __int128 tmp_t = t - static_cast<__int128>(q) * new_t;
        t = new_t;
        new_t = tmp_t;
    }

    if (t < 0) {
        t += static_cast<__int128>(modulus);
    }

    return static_cast<uint64_t>(t);
}

namespace rlweOkvs
{
    void mat_vec_mult_band_flat(
        const std::vector<uint64_t> &bands_flat,
        const std::vector<uint32_t> &start_pos,
        const std::vector<uint64_t> &x,
        const seal::Modulus &modulus,
        std::vector<uint64_t> &result)
    {
        auto n = start_pos.size();
        auto w = bands_flat.size() / n;

        for (uint32_t i = 0; i < n; ++i)
        {
            const uint64_t *__restrict row = bands_flat.data() + static_cast<size_t>(i) * w;
            uint64_t acc = 0;
            for (uint32_t j = 0; j < w; ++j){
                acc = multiply_add_uint_mod(row[j], x[start_pos[i] + j], acc, modulus);
            }
            result[i] = acc;
        }
    };

    void mat_vec_mult_spaced_band_flat(
        const std::vector<uint64_t> &bands_flat,
        const std::vector<uint32_t> &start_pos,
        uint32_t spacing,
        const seal::Modulus &modulus,
        const std::vector<uint64_t> &x,
        std::vector<uint64_t> &result)
{
    const size_t n = start_pos.size();
    const size_t m = x.size();
    if (m % spacing != 0)
        throw std::invalid_argument("row size should be divisible by t");

    if (result.size() != n)
        result.resize(n);

    const size_t w = bands_flat.size() / n;

    for (uint32_t i = 0; i < n; ++i)
    {
        const uint64_t *__restrict row = bands_flat.data() + static_cast<size_t>(i) * w;
        uint64_t acc = 0;
        auto position = start_pos[i];

        for (uint32_t j = 0; j < w; ++j) {
            if (position >= m) position = position - m + 1;
            acc = multiply_add_uint_mod(row[j], x[position], acc, modulus);
            position += spacing;
        }

        result[i] = acc;
    }
}

    bool PrimeFieldOkvs::reduceStartCandidate(uint64_t candidate,
                                                 uint32_t range,
                                                 uint32_t& start) {
        if (!range) throw std::invalid_argument("row-map range is zero");
        // The accepted interval has a length divisible by range. Rejection
        // removes modulo bias, unlike XXH32(key) % range in the original map.
        const uint64_t threshold = (uint64_t(0) - uint64_t(range)) % range;
        if (candidate < threshold) return false;
        start = static_cast<uint32_t>(candidate % range);
        return true;
    }

    uint32_t PrimeFieldOkvs::sessionStart(oc::block key, oc::block sessionSeed,
                                         uint32_t range) {
        if (!range) throw std::invalid_argument("row-map range is zero");
        static constexpr char domain[] = "RLWE-OKVS-H-ROW-v1";
        for (uint64_t counter = 0;; ++counter) {
            oc::RandomOracle hash(8);
            hash.Update(domain, sizeof(domain) - 1);
            hash.Update(sessionSeed.data(), sizeof(oc::block));
            hash.Update(key.data(), sizeof(oc::block));
            uint8_t counterBytes[8], digest[8];
            for (unsigned i = 0; i < 8; ++i)
                counterBytes[i] = static_cast<uint8_t>(counter >> (8 * i));
            hash.Update(counterBytes, 8);
            hash.Final(digest);
            uint64_t candidate = 0;
            for (unsigned i = 0; i < 8; ++i)
                candidate |= uint64_t(digest[i]) << (8 * i);
            uint32_t start;
            if (reduceStartCandidate(candidate, range, start)) return start;
            if (counter == UINT64_MAX)
                throw std::runtime_error("row-map rejection counter exhausted");
        }
    }

    uint64_t PrimeFieldOkvs::uniformResidue(oc::PRNG& prng, uint64_t modulus) {
        const uint64_t threshold = (uint64_t(0) - modulus) % modulus;
        uint64_t candidate;
        do { candidate = prng.get<uint64_t>(); } while (candidate < threshold);
        return candidate % modulus;
    }

    void PrimeFieldOkvs::generate_band(
        const std::vector<oc::block> &key,
        std::vector<uint64_t> &bands_flat,
        std::vector<uint32_t> &start_pos,
        oc::block seed)
    {
        u64 seed_u64 = seed.mData[0];
        // Reuse the allocation only: SetSeed resets the AES key and counter
        // for every row, preserving the original per-row rejection stream.
        oc::PRNG stream;

#pragma GCC unroll 16
        for (uint32_t i = 0; i < mN; ++i) {
            const void* p = key[i].data();
            start_pos[i] = mUseSessionRowMap
                ? sessionStart(key[i], mRowMapSeed, mM - mW + 1)
                : XXH32(p, sizeof(oc::block), seed_u64) % (mM - mW + 1);
            if (mModulus.value() == crtProduct) {
                // Domain-separated cryptographic per-row stream. Rejection is
                // joint over Z_P, so its two factor residues are independent
                // uniform values in the ideal-stream model. XXH is not used.
                static constexpr char domain[] = "RLWE-OKVS-CRT-H2-v1";
                oc::RandomOracle hash(16);
                hash.Update(domain, sizeof(domain) - 1);
                hash.Update(key[i].data(), sizeof(oc::block));
                hash.Update(seed.data(), sizeof(oc::block));
                hash.Update(mRowMapSeed.data(), sizeof(oc::block));
                oc::block streamSeed;
                hash.Final(streamSeed.data());
                stream.SetSeed(streamSeed, 32);
                for (uint32_t j = 0; j < mW; ++j)
                    bands_flat[size_t(i)*mW + j] = uniformResidue(stream, crtProduct);
            } else {
                for (uint32_t j = 0; j < mW; j++) {
                    bands_flat[size_t(i)*mW + j] = barrett_reduce_64(
                        XXH64(p, sizeof(oc::block), seed_u64+j), mModulus);
                }
            }
        }
    };

bool PrimeFieldOkvs::sgauss_elimination(
    std::vector<uint64_t>& bands_flat,
    std::vector<uint64_t>& value,
    const std::vector<uint32_t>& start_pos,
    std::vector<uint64_t>& solution)
{

    std::vector<uint32_t> perm(mN);
    std::iota(perm.begin(), perm.end(), 0);
    std::sort(perm.begin(), perm.end(),
              [&start_pos](uint32_t a, uint32_t b) {
                  return start_pos[a] < start_pos[b];
              });

    return sgauss_elimination_sorted(bands_flat, value, start_pos, perm, solution);
}

bool PrimeFieldOkvs::sgauss_elimination_sorted(
    std::vector<uint64_t>& bands_flat, std::vector<uint64_t>& value,
    const std::vector<uint32_t>& start_pos, const std::vector<uint32_t>& perm,
    std::vector<uint64_t>& solution)
{
    std::vector<uint64_t*> row_ptr(mN);
    std::vector<uint64_t> v_perm(mN);
    std::vector<uint32_t> s_perm(mN);

    for (uint32_t i = 0; i < mN; ++i) {
        const uint32_t src = perm[i];
        row_ptr[i] = bands_flat.data() + static_cast<size_t>(src) * mW;
        v_perm[i] = value[src];
        s_perm[i] = start_pos[src];
    }

    std::vector<uint32_t> offsets(mN, 0);
    std::vector<uint64_t> inv_perm(mN);
    uint32_t previous_pivot = 0;

    for (uint32_t i = 0; i < mN; ++i) {
        uint64_t* __restrict row_i = row_ptr[i];

        uint32_t off = offsets[i];
        uint64_t pivot_val = 0;
        while (off < mW) {
            if (row_i[off] != 0) {
                pivot_val = row_i[off];
                break;
            }
            ++off;
        }

        if (off == mW) {
            return false;
        }
        offsets[i] = off;

        uint32_t pivot_col = s_perm[i] + off;
        const uint64_t first_possible = i
            ? std::max<uint64_t>(s_perm[i], uint64_t(previous_pivot) + 1)
            : s_perm[i];
        if (pivot_col > first_possible) {
            // All remaining rows are still ordered by their original start.
            // A skipped leading column can hide an earlier pivot in another
            // row. Select the FIRST row having the global minimum leading
            // column; strict < below preserves the earliest-start tie break.
            uint32_t selected = i;
            uint32_t smallest = pivot_col;
            for (uint32_t r = i + 1; r < mN; ++r) {
                if (s_perm[r] > smallest)
                    break;
                uint32_t candidate_offset = offsets[r];
                while (candidate_offset < mW && row_ptr[r][candidate_offset] == 0)
                    ++candidate_offset;
                if (candidate_offset == mW)
                    return false; // A zero transformed row precludes full row rank.
                offsets[r] = candidate_offset;
                const uint32_t candidate = s_perm[r] + candidate_offset;
                if (candidate < smallest) {
                    selected = r;
                    smallest = candidate;
                }
            }
            if (selected != i) {
                // Stable rotation, not swapping, keeps the unprocessed rows
                // sorted by original start for the bounded elimination scan.
                std::rotate(row_ptr.begin() + i, row_ptr.begin() + selected,
                            row_ptr.begin() + selected + 1);
                std::rotate(v_perm.begin() + i, v_perm.begin() + selected,
                            v_perm.begin() + selected + 1);
                std::rotate(s_perm.begin() + i, s_perm.begin() + selected,
                            s_perm.begin() + selected + 1);
                std::rotate(offsets.begin() + i, offsets.begin() + selected,
                            offsets.begin() + selected + 1);
                row_i = row_ptr[i];
                off = offsets[i];
                pivot_val = row_i[off];
                pivot_col = s_perm[i] + off;
            }
        }
        assert(i == 0 || pivot_col > previous_pivot);
        previous_pivot = pivot_col;

        const uint64_t inv_val = invert_uint_mod_prime_u64(pivot_val, mModulus.value());
        inv_perm[i] = inv_val;

        for (uint32_t r = i + 1; r < mN; ++r) {
            if (s_perm[r] > pivot_col)
                break;

            uint64_t* __restrict row_r = row_ptr[r];
            const uint32_t idx_r = pivot_col - s_perm[r];
            assert(idx_r < mW);
            const uint64_t factor = row_r[idx_r];

            if (!factor)
                continue;

            // An earlier-start remaining row has a strictly later leading
            // column (otherwise first-minimum selection chose it), so its
            // factor is zero. Nonzero elimination therefore only targets rows
            // whose original end is at least the pivot row's original end.
            // No fill can escape the fixed-width row allocation.
            assert(s_perm[r] >= s_perm[i]);

            const uint64_t lambda = multiply_uint_mod(factor, inv_val, mModulus);

            row_r[idx_r] = 0;

            if (offsets[r] <= idx_r)
                offsets[r] = idx_r + 1;

            uint32_t i_k = off + 1;
            uint32_t r_k = idx_r + 1;

            for (; i_k < mW; ++i_k, ++r_k) {
                const uint64_t tmp = multiply_uint_mod(row_i[i_k], lambda, mModulus);
                row_r[r_k] = sub_uint_mod(row_r[r_k], tmp, mModulus);
            }

            const uint64_t tmp_b = multiply_uint_mod(v_perm[i], lambda, mModulus);
            v_perm[r] = sub_uint_mod(v_perm[r], tmp_b, mModulus);
        }
    }

    solution.assign(mM, 0);

    for (int i = static_cast<int>(mN) - 1; i >= 0; --i) {

        const uint64_t* __restrict row_i = row_ptr[i];
        const uint32_t base = s_perm[i];
        const uint32_t off = offsets[i];
        const uint32_t pivot_idx = base + off;

        __uint128_t acc128 = 0;

        const uint64_t* __restrict a = row_i + off + 1;
        const uint64_t* __restrict b = solution.data() + base + off + 1;
        const uint64_t* __restrict e = row_i + mW;

        for (; a < e; ++a, ++b) {
            acc128 += static_cast<__uint128_t>(*a) * (*b);
        }

        uint64_t limbs[2] = {
            static_cast<uint64_t>(acc128),
            static_cast<uint64_t>(acc128 >> 64)
        };

        const uint64_t acc = barrett_reduce_128(limbs, mModulus);
        const uint64_t rhs = sub_uint_mod(v_perm[i], acc, mModulus);
        solution[pivot_idx] = multiply_uint_mod(rhs, inv_perm[i], mModulus);
    }

    setTimePoint("OKVS: Solve Lin System");
    return true;
}

    bool PrimeFieldOkvs::encode(
        const vector<block> &key,
        const vector<uint64_t> &value,
        vector<uint64_t> &encoded,
        oc::block seed)
{
    vector<uint64_t> bands_flat(mN*mW);
    vector<uint32_t> start_pos(mN);
    generate_band(key, bands_flat, start_pos, seed);

    if (mModulus.value() == crtProduct) {
        // Never invert a ring nonunit. Solve the identical jointly sampled
        // matrix independently in each field, then CRT the two solutions.
        vector<uint64_t> factorBands(bands_flat.size()), factorValues(mN);
        vector<uint64_t> first, second;
        PrimeFieldOkvs field;
        std::vector<uint32_t> permutation(mN);
        std::iota(permutation.begin(), permutation.end(), 0);
        std::sort(permutation.begin(), permutation.end(),
            [&start_pos](uint32_t a, uint32_t b) { return start_pos[a] < start_pos[b]; });
        for (unsigned k = 0; k < 2; ++k) {
            const seal::Modulus prime(k ? crtP1 : crtP0);
            field.init(mN, mM, mW, prime);
            for (size_t i = 0; i < bands_flat.size(); ++i)
                factorBands[i] = barrett_reduce_64(bands_flat[i], prime);
            for (size_t i = 0; i < mN; ++i)
                factorValues[i] = barrett_reduce_64(value[i], prime);
            if (!field.sgauss_elimination_sorted(factorBands, factorValues, start_pos, permutation, k ? second : first))
                return false;
        }
        const seal::Modulus secondPrime(crtP1);
        uint64_t inverse;
        if (!try_invert_uint_mod(crtP0, secondPrime, inverse))
            throw std::logic_error("CRT factors are not coprime");
        seal::util::MultiplyUIntModOperand inverseOperand;
        inverseOperand.set(inverse, secondPrime);
        encoded.resize(mM);
        for (size_t i = 0; i < mM; ++i) {
            const uint64_t difference = sub_uint_mod(second[i], first[i] % crtP1, secondPrime);
            encoded[i] = first[i] + crtP0 * multiply_uint_mod(difference, inverseOperand, secondPrime);
        }
        return true;
    }
    vector<uint64_t> value_copy(value);
    return sgauss_elimination(bands_flat, value_copy, start_pos, encoded);
}

    void PrimeFieldOkvs::decode(
        const std::vector<oc::block> &key,
        const std::vector<uint64_t> &encoded,
        std::vector<uint64_t> &decoded,
        oc::block seed)
{
    vector<uint64_t> bands_flat(mN*mW);
    vector<uint32_t> start_pos(mN);
    generate_band(key, bands_flat, start_pos, seed);
    mat_vec_mult_band_flat(bands_flat, start_pos, encoded, mModulus, decoded);
}
}
