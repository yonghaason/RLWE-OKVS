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
#include "cryptoTools/Crypto/AES.h"
#include <sys/mman.h>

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

    namespace {
    // Row map: the start is the first candidate AES_seed(x) ^ x, for
    // x = key ^ counter, that the rejection step accepts.
    inline uint32_t rowMapStart(const oc::AES& rowMap, const oc::block& key, uint32_t range) {
        uint32_t start = 0;
        for (uint64_t counter = 0;; ++counter) {
            const oc::block x = key ^ oc::block(0, counter);
            const oc::block h = rowMap.ecbEncBlock(x) ^ x;
            if (PrimeFieldOkvs::reduceStartCandidate(h.get<uint64_t>(0), range, start)) break;
        }
        return start;
    }
    }

    uint32_t PrimeFieldOkvs::sessionStart(oc::block key, oc::block sessionSeed,
                                         uint32_t range) {
        return rowMapStart(oc::AES(sessionSeed), key, range);
    }

    uint64_t PrimeFieldOkvs::uniformResidue(oc::PRNG& prng, uint64_t modulus) {
        const uint64_t threshold = (uint64_t(0) - modulus) % modulus;
        uint64_t candidate;
        do { candidate = prng.get<uint64_t>(); } while (candidate < threshold);
        return candidate % modulus;
    }

    void PrimeFieldOkvs::generate_starts(
        const std::vector<oc::block> &key,
        std::vector<uint32_t> &start_pos) const
    {
        if (!mUseSessionRowMap) throw std::logic_error("generate_starts needs the session row map");
        const oc::AES rowMap(mRowMapSeed);
        const uint32_t range = mM - mW + 1;
        for (uint32_t i = 0; i < mN; ++i) start_pos[i] = rowMapStart(rowMap, key[i], range);
    }

    void PrimeFieldOkvs::generate_band(
        const std::vector<oc::block> &key,
        std::vector<uint64_t> &bands_flat,
        std::vector<uint32_t> &start_pos,
        oc::block seed)
    {
        u64 seed_u64 = seed.mData[0];
        BandPrf prf;
        prf.init(seed, mW, mModulus);
        uint64_t tmp[64];
        const oc::AES rowMap(mRowMapSeed);
        for (uint32_t i = 0; i < mN; ++i) {
            const void* p = key[i].data();
            if (mUseSessionRowMap) {
                start_pos[i] = rowMapStart(rowMap, key[i], mM - mW + 1);
            } else {
                start_pos[i] = XXH32(p, sizeof(oc::block), seed_u64) % (mM - mW + 1);
            }
            prf.row(key[i], tmp);
            if (prf.crt) for (uint32_t j = 0; j < mW; ++j) tmp[j] = BandPrf::composeCrt(tmp[j]);
            std::memcpy(bands_flat.data() + size_t(i) * mW, tmp, size_t(mW) * 8);
        }
    }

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

    namespace {
    inline uint64_t invModInt64(uint64_t value, uint64_t modulus) {
        // Cofactors stay below the modulus in absolute value.
        int64_t t = 0, nt = 1;
        uint64_t r = modulus, nr = value;
        while (nr != 0) {
            const uint64_t q = r / nr;
            const uint64_t tr = r - q * nr;
            r = nr; nr = tr;
            const int64_t tt = t - int64_t(q) * nt;
            t = nt; nt = tt;
        }
        return uint64_t(t < 0 ? t + int64_t(modulus) : t);
    }
    // floor(x * 2^64 / p) for x < p.
    inline uint64_t shoupQuotient(uint64_t x, uint64_t p) {
        uint64_t q, r;
        __asm__("divq %4" : "=a"(q), "=d"(r) : "a"(uint64_t(0)), "d"(x), "r"(p) : "cc");
        (void)r;
        return q;
    }
    inline uint64_t shoupMul(uint64_t x, uint64_t y, uint64_t yq, uint64_t p) {
        const uint64_t hi = uint64_t((unsigned __int128)x * yq >> 64);
        uint64_t r = x * y - hi * p;
        return r >= p ? r - p : r;
    }
    }

    bool PrimeFieldOkvs::encodeFast(
        const vector<block> &key,
        const vector<uint64_t> &value,
        vector<uint64_t> &solution,
        oc::block seed)
    {
        if (mModulus.value() != crtProduct) return encodeFastField(key, value, solution, seed, mModulus, -1);
        // The two factors are fields: solve the jointly sampled system in
        // each of them and combine the two solutions.
        vector<uint64_t> first, second;
        if (!encodeFastField(key, value, first, seed, seal::Modulus(crtP0), 0)) return false;
        if (!encodeFastField(key, value, second, seed, seal::Modulus(crtP1), 1)) return false;
        solution.resize(mM);
        for (size_t i = 0; i < mM; ++i) solution[i] = BandPrf::composeCrt(first[i] | (second[i] << 32));
        return true;
    }

    bool PrimeFieldOkvs::encodeFastField(
        const vector<block> &key,
        const vector<uint64_t> &value,
        vector<uint64_t> &solution,
        oc::block seed, const seal::Modulus& field, int crtField)
    {
        constexpr size_t S = 64;  // row stride
        const uint64_t p = field.value();
        if (field.bit_count() > 60 || mW > 64) throw std::logic_error("encodeFast: unsupported size");
        vector<uint32_t> start(mN);
        generate_starts(key, start);

        // Sort the rows by start position (radix sort on start, stable).
        vector<uint64_t> ks(mN), ks2(mN);
        for (uint32_t i = 0; i < mN; ++i) ks[i] = (uint64_t(start[i]) << 32) | i;
        for (unsigned shift = 32; (uint64_t(mM) >> (shift - 32)) != 0; shift += 11) {
            uint32_t cnt[2049] = {0};
            for (uint32_t i = 0; i < mN; ++i) ++cnt[((ks[i] >> shift) & 2047) + 1];
            for (unsigned b = 0; b < 2048; ++b) cnt[b + 1] += cnt[b];
            for (uint32_t i = 0; i < mN; ++i) ks2[cnt[(ks[i] >> shift) & 2047]++] = ks[i];
            ks.swap(ks2);
        }
        vector<uint32_t> s_perm(mN), offsets(mN, 0);
        vector<uint64_t> v_perm(mN), inv_perm(mN);
        for (uint32_t i = 0; i < mN; ++i) {
            s_perm[i] = uint32_t(ks[i] >> 32);
            v_perm[i] = crtField < 0 ? value[uint32_t(ks[i])] : value[uint32_t(ks[i])] % p;
        }

        const size_t bytes = ((size_t(mN) + 2) * S * 8 + (size_t(2) << 20) - 1) >> 21 << 21;
        void* mem = mmap(nullptr, bytes, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
        if (mem == MAP_FAILED) throw std::bad_alloc();
        madvise(mem, bytes, MADV_HUGEPAGE);
        struct Unmap { void* m; size_t b; ~Unmap() { munmap(m, b); } } unmap{mem, bytes};
        uint64_t* const rows = static_cast<uint64_t*>(mem) + S;
        vector<uint64_t*> row_ptr(mN);
        for (uint32_t i = 0; i < mN; ++i) row_ptr[i] = rows + size_t(i) * S;

        BandPrf prf;
        prf.init(seed, mW, mModulus);
        uint32_t gen = 0;
        uint32_t previous_pivot = 0;
#if defined(__AVX512F__) && defined(__AVX512DQ__)
        const __m512i vp = _mm512_set1_epi64((long long)p);
        const __m512i vp2 = _mm512_set1_epi64((long long)(2 * p));
#endif

        for (uint32_t i = 0; i < mN; ++i) {
            // Every row touched while row i is the pivot starts before
            // s_perm[i] + mW; the rows not yet generated are sorted by start.
            const uint64_t horizon = uint64_t(s_perm[i]) + 2 * mW;
            while (gen < mN && s_perm[gen] <= horizon) {
                uint64_t* fresh = rows + size_t(gen) * S;
                prf.row(key[uint32_t(ks[gen])], fresh);
                if (crtField >= 0) {
                    // Keep the residue of this factor of every packed entry.
#if defined(__AVX512F__) && defined(__AVX512DQ__)
                    const __m512i lowMask = _mm512_set1_epi64(0xffffffffll);
                    for (uint32_t v = 0; v < prf.nvec; ++v) {
                        const __m512i x = _mm512_loadu_si512(fresh + 8 * v);
                        _mm512_storeu_si512(fresh + 8 * v,
                            crtField ? _mm512_srli_epi64(x, 32) : _mm512_and_si512(x, lowMask));
                    }
#else
                    for (uint32_t j = 0; j < 8 * prf.nvec; ++j)
                        fresh[j] = crtField ? fresh[j] >> 32 : fresh[j] & 0xffffffffull;
#endif
                }
                ++gen;
            }
            uint64_t* row_i = row_ptr[i];
            uint32_t off = offsets[i];
            while (off < mW && row_i[off] == 0) ++off;
            if (off == mW) return false;
            offsets[i] = off;
            uint64_t pivot_val = row_i[off];
            uint32_t pivot_col = s_perm[i] + off;
            const uint64_t first_possible = i
                ? std::max<uint64_t>(s_perm[i], uint64_t(previous_pivot) + 1)
                : s_perm[i];
            if (pivot_col > first_possible) {
                uint32_t selected = i;
                uint32_t smallest = pivot_col;
                for (uint32_t r = i + 1; r < mN; ++r) {
                    if (s_perm[r] > smallest) break;
                    uint32_t co = offsets[r];
                    while (co < mW && row_ptr[r][co] == 0) ++co;
                    if (co == mW) return false;
                    offsets[r] = co;
                    const uint32_t candidate = s_perm[r] + co;
                    if (candidate < smallest) { selected = r; smallest = candidate; }
                }
                if (selected != i) {
                    std::rotate(row_ptr.begin() + i, row_ptr.begin() + selected, row_ptr.begin() + selected + 1);
                    std::rotate(v_perm.begin() + i, v_perm.begin() + selected, v_perm.begin() + selected + 1);
                    std::rotate(s_perm.begin() + i, s_perm.begin() + selected, s_perm.begin() + selected + 1);
                    std::rotate(offsets.begin() + i, offsets.begin() + selected, offsets.begin() + selected + 1);
                    row_i = row_ptr[i];
                    off = offsets[i];
                    pivot_val = row_i[off];
                    pivot_col = s_perm[i] + off;
                }
            }
            previous_pivot = pivot_col;
            const uint64_t inv_val = invModInt64(pivot_val, p);
            const uint64_t inv_q = shoupQuotient(inv_val, p);
            inv_perm[i] = inv_val;
            const uint32_t v0 = off / 8;

            for (uint32_t r = i + 1; r < mN; ++r) {
                if (s_perm[r] > pivot_col) break;
                uint64_t* row_r = row_ptr[r];
                const uint32_t idx_r = pivot_col - s_perm[r];
                const uint64_t factor = row_r[idx_r];
                if (!factor) continue;
                const uint64_t lambda = shoupMul(factor, inv_val, inv_q, p);
                const uint64_t lq = shoupQuotient(lambda, p);
                // Entries of row_i before off and past the band are zero, so
                // whole vectors can be processed; row_r moves by off - idx_r.
                const ptrdiff_t delta = ptrdiff_t(off) - ptrdiff_t(idx_r);
#if defined(__AVX512F__) && defined(__AVX512DQ__)
                const __m512i vl = _mm512_set1_epi64((long long)lambda);
                const __m512i vq0 = _mm512_set1_epi64((long long)(lq & 0xffffffffull));
                const __m512i vq1 = _mm512_set1_epi64((long long)(lq >> 32));
                for (uint32_t v = v0; v < 8; ++v) {
                    const __m512i x = _mm512_loadu_si512(row_i + 8 * v);
                    const __m512i x1 = _mm512_srli_epi64(x, 32);
                    // High half of x * lq, short by at most 2.
                    const __m512i hi = _mm512_add_epi64(
                        _mm512_mul_epu32(x1, vq1),
                        _mm512_add_epi64(_mm512_srli_epi64(_mm512_mul_epu32(x, vq1), 32),
                                         _mm512_srli_epi64(_mm512_mul_epu32(x1, vq0), 32)));
                    __m512i t = _mm512_sub_epi64(_mm512_mullo_epi64(x, vl), _mm512_mullo_epi64(hi, vp));
                    t = _mm512_min_epu64(t, _mm512_sub_epi64(t, vp2));
                    t = _mm512_min_epu64(t, _mm512_sub_epi64(t, vp));
                    uint64_t* dst = row_r + 8 * v - delta;
                    const __m512i y = _mm512_loadu_si512(dst);
                    __m512i z = _mm512_sub_epi64(y, t);
                    z = _mm512_min_epu64(z, _mm512_add_epi64(z, vp));
                    _mm512_storeu_si512(dst, z);
                }
#else
                for (uint32_t j = 8 * v0; j < S; ++j) {
                    const uint64_t t = shoupMul(row_i[j], lambda, lq, p);
                    uint64_t& y = row_r[ptrdiff_t(j) - delta];
                    y = y >= t ? y - t : y + p - t;
                }
#endif
                row_r[idx_r] = 0;
                if (offsets[r] <= idx_r) offsets[r] = idx_r + 1;
                const uint64_t tb = shoupMul(v_perm[i], lambda, lq, p);
                v_perm[r] = v_perm[r] >= tb ? v_perm[r] - tb : v_perm[r] + p - tb;
            }
        }

        solution.assign(mM, 0);
        for (int i = static_cast<int>(mN) - 1; i >= 0; --i) {
            const uint64_t* row_i = row_ptr[i];
            const uint32_t base = s_perm[i];
            const uint32_t off = offsets[i];
            __uint128_t acc128 = 0;
            const uint64_t* a = row_i + off + 1;
            const uint64_t* b = solution.data() + base + off + 1;
            const uint64_t* e = row_i + mW;
            for (; a < e; ++a, ++b) acc128 += static_cast<__uint128_t>(*a) * (*b);
            uint64_t limbs[2] = {static_cast<uint64_t>(acc128), static_cast<uint64_t>(acc128 >> 64)};
            const uint64_t acc = barrett_reduce_128(limbs, field);
            const uint64_t rhs = sub_uint_mod(v_perm[i], acc, field);
            solution[base + off] = multiply_uint_mod(rhs, inv_perm[i], field);
        }
        return true;
    }

    bool PrimeFieldOkvs::encode(
        const vector<block> &key,
        const vector<uint64_t> &value,
        vector<uint64_t> &encoded,
        oc::block seed)
{
    if (mUseSessionRowMap) {
        return encodeFast(key, value, encoded, seed);
    }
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
