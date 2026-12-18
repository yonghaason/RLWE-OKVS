#pragma once
// Arithmetic and serialization helpers of the protocol:
//   plaintext multiply-accumulate without the library's plaintext copy,
//   returned ciphertexts rescaled to 72 bits after flooding,
//   input ciphertexts serialized at the bit length of every residue.
#include <sys/mman.h>
#include <immintrin.h>
#include <algorithm>
#include <cstdint>
#include <cstring>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include "seal/seal.h"
#include "seal/util/ntt.h"
#include "seal/util/numth.h"
#include "seal/util/polyarithsmallmod.h"
#include "seal/util/uintarithsmallmod.h"

namespace rlweOkvs {
namespace opt {

using u128 = unsigned __int128;

// Residues modulo the ciphertext prime `limb` of the centered plaintext
// coefficients p[0..count); the remaining entries of b are set to zero.
// A prime plaintext modulus below every ciphertext prime takes the first
// branch; a larger prime or the composite modulus takes the second.
inline void liftPlain(const seal::SEALContext::ContextData& cd, size_t limb,
                      const uint64_t* p, size_t count, size_t N, uint64_t* b) {
  const auto& parms = cd.parms();
  const uint64_t q = parms.coeff_modulus()[limb].value();
  if (!parms.plain_modulus_is_crt() && cd.qualifiers().using_fast_plain_lift) {
    const uint64_t thr = cd.plain_upper_half_threshold();
    const uint64_t incr = cd.plain_upper_half_increment()[limb];
    for (size_t j = 0; j < count; ++j) {
      const uint64_t v = p[j];
      b[j] = v + (incr & (uint64_t(0) - uint64_t(v >= thr)));
    }
  } else {
    const uint64_t P = parms.plain_modulus_is_crt() ? parms.plain_modulus_product()
                                                    : parms.plain_modulus().value();
    const uint64_t half = (P + 1) >> 1;
    if (count % 8) throw std::logic_error("liftPlain: count is not a multiple of 8");
#if defined(__AVX512F__) && defined(__AVX512DQ__)
    const __m512i vP = _mm512_set1_epi64((long long)P), vh = _mm512_set1_epi64((long long)half);
    const __m512i vq = _mm512_set1_epi64((long long)q), zero = _mm512_setzero_si512();
    if (half <= 3 * q) {
      for (size_t j = 0; j < count; j += 8) {
        const __m512i v = _mm512_loadu_si512(p + j);
        const __mmask8 neg = _mm512_cmp_epu64_mask(v, vh, _MM_CMPINT_NLT);
        __m512i m = _mm512_mask_sub_epi64(v, neg, vP, v);
        m = _mm512_min_epu64(m, _mm512_sub_epi64(m, vq));
        m = _mm512_min_epu64(m, _mm512_sub_epi64(m, vq));
        const __mmask8 nz = _mm512_cmp_epu64_mask(m, zero, _MM_CMPINT_NE);
        _mm512_storeu_si512(b + j, _mm512_mask_sub_epi64(m, neg & nz, vq, m));
      }
    } else if (q < (uint64_t(1) << 21)) {
      // |v| = hi * 2^31 + lo is congruent to hi * (2^31 mod q) + lo, which
      // is below 2^53 and is reduced with one floating-point quotient.
      const __m512i c31 = _mm512_set1_epi64((long long)((uint64_t(1) << 31) % q));
      const __m512i lowMask = _mm512_set1_epi64((long long)((uint64_t(1) << 31) - 1));
      const __m512d inv = _mm512_set1_pd(1.0 / double(q));
      for (size_t j = 0; j < count; j += 8) {
        const __m512i v = _mm512_loadu_si512(p + j);
        const __mmask8 neg = _mm512_cmp_epu64_mask(v, vh, _MM_CMPINT_NLT);
        const __m512i m = _mm512_mask_sub_epi64(v, neg, vP, v);
        const __m512i x = _mm512_add_epi64(_mm512_mul_epu32(_mm512_srli_epi64(m, 31), c31),
                                           _mm512_and_si512(m, lowMask));
        const __m512i qh = _mm512_cvttpd_epu64(_mm512_mul_pd(_mm512_cvtepu64_pd(x), inv));
        __m512i r = _mm512_add_epi64(_mm512_sub_epi64(x, _mm512_mullo_epi64(qh, vq)), vq);
        r = _mm512_min_epu64(r, _mm512_sub_epi64(r, vq));
        r = _mm512_min_epu64(r, _mm512_sub_epi64(r, vq));
        const __mmask8 nz = _mm512_cmp_epu64_mask(r, zero, _MM_CMPINT_NE);
        _mm512_storeu_si512(b + j, _mm512_mask_sub_epi64(r, neg & nz, vq, r));
      }
    } else {
      for (size_t j = 0; j < count; ++j) {
        const uint64_t r = p[j] % q;
        const uint64_t pm = P % q;
        b[j] = p[j] >= half ? (r >= pm ? r - pm : r + q - pm) : r;
      }
    }
#else
    for (size_t j = 0; j < count; ++j) {
      const uint64_t v = p[j];
      const bool neg = v >= half;
      const uint64_t r = (neg ? P - v : v) % q;
      b[j] = (neg && r) ? q - r : r;
    }
#endif
  }
  for (size_t j = count; j < N; ++j) b[j] = 0;
}

// acc += ct * plain, with ct in NTT form and plain in coefficient form.
// The lift mirrors Evaluator::transform_to_ntt_inplace on the fast path.
inline void mulAddPlain(const seal::SEALContext& context,
                        std::optional<seal::Ciphertext>& acc,
                        const seal::Ciphertext& ct,
                        const seal::Plaintext& plain) {
  auto cd = context.get_context_data(ct.parms_id());
  const auto& cm = cd->parms().coeff_modulus();
  auto ntt = cd->small_ntt_tables();
  const size_t N = cd->parms().poly_modulus_degree(), L = cm.size();
  if (!ct.is_ntt_form() || plain.is_ntt_form() || ct.size() != 2) {
    throw std::logic_error("mulAddPlain: unsupported operand form");
  }
  static thread_local std::vector<uint64_t> buf, tmp;
  buf.resize(N);
  tmp.resize(N);
  const size_t pc = plain.coeff_count();
  const uint64_t* p = plain.data();
  const bool fresh = !acc;
  if (fresh) {
    acc.emplace(context, ct.parms_id());
    acc->resize(2);
    acc->is_ntt_form() = true;
    acc->scale() = ct.scale();
    acc->correction_factor() = ct.correction_factor();
  }
  for (size_t i = 0; i < L; ++i) {
    liftPlain(*cd, i, p, pc, N, buf.data());
    seal::util::ntt_negacyclic_harvey(buf.data(), ntt[i]);
    for (size_t k = 0; k < 2; ++k) {
      const uint64_t* x = ct.data(k) + i * N;
      uint64_t* a = acc->data(k) + i * N;
      if (fresh) {
        seal::util::dyadic_product_coeffmod(x, buf.data(), N, cm[i], a);
      } else {
        seal::util::dyadic_product_coeffmod(x, buf.data(), N, cm[i], tmp.data());
        seal::util::add_poly_coeffmod(a, tmp.data(), N, cm[i], a);
      }
    }
  }
}

// Number of coefficients handled between a product and its accumulation.
constexpr size_t kMulAddChunk = 2048;

// Multiply-accumulate with a plaintext given as N coefficients in [0, t).
inline void mulAddRaw(const seal::SEALContext& context,
                      std::optional<seal::Ciphertext>& acc,
                      const seal::Ciphertext& ct, const uint64_t* p) {
  auto cd = context.get_context_data(ct.parms_id());
  const auto& cm = cd->parms().coeff_modulus();
  auto ntt = cd->small_ntt_tables();
  const size_t N = cd->parms().poly_modulus_degree(), L = cm.size();
  if (!ct.is_ntt_form() || ct.size() != 2) {
    throw std::logic_error("mulAddRaw: unsupported operand form");
  }
  static thread_local std::vector<uint64_t> buf, tmp;
  buf.resize(N);
  tmp.resize(N);
  const bool fresh = !acc;
  if (fresh) {
    acc.emplace(context, ct.parms_id());
    acc->resize(2);
    acc->is_ntt_form() = true;
    acc->scale() = ct.scale();
    acc->correction_factor() = ct.correction_factor();
  }
  for (size_t i = 0; i < L; ++i) {
    uint64_t* b = buf.data();
    liftPlain(*cd, i, p, N, N, b);
    seal::util::ntt_negacyclic_harvey(b, ntt[i]);
    for (size_t k = 0; k < 2; ++k) {
      const uint64_t* x = ct.data(k) + i * N;
      uint64_t* a = acc->data(k) + i * N;
      if (fresh) {
        seal::util::dyadic_product_coeffmod(x, b, N, cm[i], a);
      } else {
        // Product and sum in blocks that stay in the first-level cache.
        for (size_t o2 = 0; o2 < N; o2 += kMulAddChunk) {
          const size_t len = std::min(kMulAddChunk, N - o2);
          seal::util::dyadic_product_coeffmod(x + o2, b + o2, len, cm[i], tmp.data());
          seal::util::add_poly_coeffmod(a + o2, tmp.data(), len, cm[i], a + o2);
        }
      }
    }
  }
}

// Bump allocator for the plaintext coefficient arrays, on huge pages.
struct Arena {
  static constexpr size_t kChunk = size_t(64) << 20;
  std::vector<std::pair<void*, size_t>> chunks;
  uint64_t* cur = nullptr;
  size_t left = 0;
  uint64_t* alloc(size_t words) {
    if (words > left) {
      const size_t bytes = std::max(kChunk, ((words * 8 + (size_t(2) << 20) - 1) >> 21) << 21);
      void* p = mmap(nullptr, bytes, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
      if (p == MAP_FAILED) throw std::bad_alloc();
      madvise(p, bytes, MADV_HUGEPAGE);
      chunks.push_back({p, bytes});
      cur = static_cast<uint64_t*>(p);
      left = bytes / 8;
    }
    uint64_t* r = cur;
    cur += words;
    left -= words;
    return r;
  }
  void clear() {
    for (auto& c : chunks) munmap(c.first, c.second);
    chunks.clear();
    cur = nullptr;
    left = 0;
  }
  ~Arena() { clear(); }
  Arena() = default;
  Arena(const Arena&) = delete;
  Arena& operator=(const Arena&) = delete;
};

// Position of batching slot i in the coefficient-order buffer that the
// inverse NTT modulo t consumes; identical to SEAL's BatchEncoder.
inline std::vector<uint32_t> slotIndexMap(size_t N) {
  const int logn = seal::util::get_power_of_two(N);
  std::vector<uint32_t> map(N);
  const size_t rowSize = N >> 1, m = N << 1;
  uint64_t pos = 1;
  for (size_t i = 0; i < rowSize; ++i) {
    const uint64_t index1 = (pos - 1) >> 1, index2 = (m - pos - 1) >> 1;
    map[i] = uint32_t(seal::util::reverse_bits(index1, logn));
    map[rowSize | i] = uint32_t(seal::util::reverse_bits(index2, logn));
    pos = (pos * 3) & (m - 1);
  }
  return map;
}

constexpr unsigned kRetBits = 72;
constexpr size_t kRetBytes = 9;

// Rescales a flooded BGV ciphertext modulo q = q0*q1 to the modulus 2^72.
// With c0 + c1*s = M + t*e (mod q), the ciphertext t^{-1}*c satisfies
// c0' + c1'*s = (q/t)*[k*M]_t + e + M/t (mod q) for k = -q^{-1} mod t, so the
// message moves to the high bits and the low bits can be dropped.
struct ReturnCodec {
  size_t N = 0;
  seal::Modulus q0, q1;
  uint64_t tv = 0;  // plaintext modulus, prime or the product of two primes
  uint64_t sc0 = 0, sc1 = 0;  // t^{-1} * 2^72 mod q_i
  uint64_t q0InvModQ1 = 0;
  u128 q = 0, halfQ = 0, negQInv = 0;
  uint64_t kappa = 0;  // (k * correctionFactor)^{-1} mod t
  std::shared_ptr<const seal::SEALContext::ContextData> level;

  static uint64_t pow2(unsigned e, const seal::Modulus& m) {
    uint64_t r = 1;
    for (unsigned i = 0; i < e; ++i) r = seal::util::add_uint_mod(r, r, m);
    return r;
  }
  static uint64_t inv(uint64_t v, const seal::Modulus& m) {
    uint64_t r;
    if (!seal::util::try_invert_uint_mod(v, m, r)) {
      throw std::logic_error("ReturnCodec: noninvertible value");
    }
    return r;
  }

  static uint64_t mulT(uint64_t a, uint64_t b, uint64_t m) { return uint64_t(u128(a) * b % m); }
  static uint64_t invT(uint64_t value, uint64_t m) {
    __int128 t = 0, nt = 1;
    uint64_t r = m, nr = value % m;
    while (nr) {
      const uint64_t quo = r / nr, rem = r % nr;
      r = nr; nr = rem;
      const __int128 c = t - __int128(quo) * nt;
      t = nt; nt = c;
    }
    if (r != 1) throw std::logic_error("ReturnCodec: noninvertible value");
    t %= __int128(m);
    if (t < 0) t += m;
    return uint64_t(t);
  }

  size_t bytesPerCiphertext() const { return 2 * N * kRetBytes; }

  void init(const seal::SEALContext& context, seal::parms_id_type parms,
            uint64_t correctionFactor) {
    using namespace seal::util;
    level = context.get_context_data(parms);
    const auto& cm = level->parms().coeff_modulus();
    if (cm.size() != 2) throw std::logic_error("ReturnCodec expects two primes");
    N = level->parms().poly_modulus_degree();
    q0 = cm[0];
    q1 = cm[1];
    tv = level->parms().plain_modulus_is_crt() ? level->parms().plain_modulus_product()
                                               : level->parms().plain_modulus().value();
    if (tv >> 63) throw std::logic_error("ReturnCodec: plaintext modulus above 63 bits");
    sc0 = multiply_uint_mod(inv(tv % q0.value(), q0), pow2(kRetBits, q0), q0);
    sc1 = multiply_uint_mod(inv(tv % q1.value(), q1), pow2(kRetBits, q1), q1);
    q0InvModQ1 = inv(barrett_reduce_64(q0.value(), q1), q1);
    q = u128(q0.value()) * q1.value();
    halfQ = (q + 1) / 2;
    u128 x = q;  // Newton iteration for q^{-1} mod 2^128
    for (int i = 0; i < 7; ++i) x *= u128(2) - q * x;
    negQInv = u128(0) - x;
    const uint64_t qModT = mulT(q0.value() % tv, q1.value() % tv, tv);
    const uint64_t k = tv - invT(qModT, tv);
    kappa = invT(mulT(k, correctionFactor % tv, tv), tv);
  }

  // Appends 2*N*9 bytes for one ciphertext at the return level (NTT form).
  void pack(const seal::Ciphertext& ct, std::string& out) const {
    using namespace seal::util;
    if (ct.size() != 2 || ct.coeff_modulus_size() != 2 || !ct.is_ntt_form()) {
      throw std::logic_error("ReturnCodec::pack: unexpected ciphertext");
    }
    auto ntt = level->small_ntt_tables();
    static thread_local std::vector<uint64_t> a, b;
    a.resize(N);
    b.resize(N);
    const size_t base = out.size();
    out.resize(base + bytesPerCiphertext());
    char* dst = out.data() + base;
    const u128 mask = (u128(1) << kRetBits) - 1;
    for (size_t k = 0; k < 2; ++k) {
      std::copy_n(ct.data(k), N, a.data());
      std::copy_n(ct.data(k) + N, N, b.data());
      inverse_ntt_negacyclic_harvey(a.data(), ntt[0]);
      inverse_ntt_negacyclic_harvey(b.data(), ntt[1]);
      multiply_poly_scalar_coeffmod(a.data(), N, sc0, q0, a.data());
      multiply_poly_scalar_coeffmod(b.data(), N, sc1, q1, b.data());
      for (size_t j = 0; j < N; ++j) {
        uint64_t d = sub_uint_mod(b[j], barrett_reduce_64(a[j], q1), q1);
        d = multiply_uint_mod(d, q0InvModQ1, q1);
        const u128 rem = u128(a[j]) + u128(q0.value()) * d;  // [x * 2^72]_q
        const u128 y = (rem * negQInv + (rem >= halfQ ? 1 : 0)) & mask;
        std::memcpy(dst, &y, kRetBytes);
        dst += kRetBytes;
      }
    }
  }

  // Decrypts one packed ciphertext; skNtt holds s in NTT form modulo q0, q1.
  void decrypt(const char* src, const uint64_t* skNtt,
               std::vector<uint64_t>& coeffs) const {
    using namespace seal::util;
    auto ntt = level->small_ntt_tables();
    static thread_local std::vector<uint64_t> a, b;
    a.resize(N);
    b.resize(N);
    coeffs.resize(N);
    const char* c0 = src;
    const char* c1 = src + N * kRetBytes;
    for (size_t j = 0; j < N; ++j) {
      uint64_t in[2] = {0, 0};
      std::memcpy(in, c1 + j * kRetBytes, kRetBytes);
      a[j] = barrett_reduce_128(in, q0);
      b[j] = barrett_reduce_128(in, q1);
    }
    ntt_negacyclic_harvey(a.data(), ntt[0]);
    ntt_negacyclic_harvey(b.data(), ntt[1]);
    dyadic_product_coeffmod(a.data(), skNtt, N, q0, a.data());
    dyadic_product_coeffmod(b.data(), skNtt + N, N, q1, b.data());
    inverse_ntt_negacyclic_harvey(a.data(), ntt[0]);
    inverse_ntt_negacyclic_harvey(b.data(), ntt[1]);
    const u128 mask = (u128(1) << kRetBits) - 1;
    const u128 lowMask = (u128(1) << 36) - 1;
    for (size_t j = 0; j < N; ++j) {
      uint64_t in[2] = {0, 0};
      std::memcpy(in, c0 + j * kRetBytes, kRetBytes);
      const uint64_t x0 = add_uint_mod(a[j], barrett_reduce_128(in, q0), q0);
      const uint64_t x1 = add_uint_mod(b[j], barrett_reduce_128(in, q1), q1);
      uint64_t d = sub_uint_mod(x1, barrett_reduce_64(x0, q1), q1);
      d = multiply_uint_mod(d, q0InvModQ1, q1);
      const u128 X = u128(x0) + u128(q0.value()) * d;
      // The integer c0 + c1*s is far below q/2 in magnitude, so the centered
      // representative is exact; reduce it modulo 2^72.
      const u128 W = (X >= halfQ ? X - q : X) & mask;
      const u128 A = (W >> 36) * tv;
      const u128 B = (W & lowMask) * tv + (u128(1) << 71);
      uint64_t m = uint64_t((A + (B >> 36)) >> 36);
      if (m >= tv) m -= tv;
      coeffs[j] = mulT(m, kappa, tv);
    }
  }
};

// A seeded ciphertext saved without compression holds one run of `words`
// residues. Returns the offset of that run in the saved stream.
inline size_t findResidueRun(const std::string& s, size_t words) {
  for (size_t p = 80; p + 8 + words * 8 <= s.size(); ++p) {
    uint64_t v;
    std::memcpy(&v, s.data() + p, 8);
    if (v == words) return p + 8;
  }
  throw std::logic_error("packQuery: residue run not found");
}

// Packs `count` words of at most `bits` bits each.
inline void packBits(const char* src, size_t count, unsigned bits, std::string& out) {
  const size_t base = out.size(), bytes = (count * bits + 7) / 8;
  out.resize(base + bytes + 16);
  char* dst = out.data() + base;
  u128 acc = 0;
  unsigned have = 0;
  for (size_t i = 0; i < count; ++i) {
    uint64_t w;
    std::memcpy(&w, src + i * 8, 8);
    if (bits < 64 && (w >> bits)) throw std::logic_error("packQuery: residue above its width");
    acc |= u128(w) << have;
    have += bits;
    if (have >= 64) {
      const uint64_t lo = uint64_t(acc);
      std::memcpy(dst, &lo, 8);
      dst += 8;
      acc >>= 64;
      have -= 64;
    }
  }
  const uint64_t lo = uint64_t(acc);
  std::memcpy(dst, &lo, 8);
  out.resize(base + bytes);
}
inline const char* unpackBits(const char* src, size_t count, unsigned bits, char* dst) {
  const size_t bytes = (count * bits + 7) / 8;
  const uint64_t mask = bits < 64 ? (uint64_t(1) << bits) - 1 : ~uint64_t(0);
  size_t bitPos = 0;
  for (size_t i = 0; i < count; ++i, bitPos += bits) {
    const size_t byte = bitPos >> 3;
    u128 v = 0;
    std::memcpy(&v, src + byte, std::min<size_t>(16, bytes - byte));
    const uint64_t w = uint64_t(v >> (bitPos & 7)) & mask;
    std::memcpy(dst + i * 8, &w, 8);
  }
  return src + bytes;
}

// `widths` holds the bit length of every ciphertext prime; the run consists
// of n residues for each prime.
inline void packQuery(const std::string& s, size_t n, const std::vector<unsigned>& widths,
                      std::string& out) {
  const size_t words = n * widths.size();
  const size_t head = findResidueRun(s, words);
  const size_t tail = s.size() - head - words * 8;
  const uint32_t h32 = uint32_t(head), t32 = uint32_t(tail);
  out.append(reinterpret_cast<const char*>(&h32), 4);
  out.append(reinterpret_cast<const char*>(&t32), 4);
  out.append(s.data(), head);
  for (size_t l = 0; l < widths.size(); ++l)
    packBits(s.data() + head + l * n * 8, n, widths[l], out);
  out.append(s.data() + head + words * 8, tail);
}

// Restores one ciphertext stream from `src`; returns the bytes consumed.
inline size_t unpackQuery(const char* src, size_t n, const std::vector<unsigned>& widths,
                          std::string& out) {
  const size_t words = n * widths.size();
  uint32_t h32, t32;
  std::memcpy(&h32, src, 4);
  std::memcpy(&t32, src + 4, 4);
  const char* p = src + 8;
  out.assign(p, h32);
  p += h32;
  const size_t base = out.size();
  out.resize(base + words * 8);
  for (size_t l = 0; l < widths.size(); ++l)
    p = unpackBits(p, n, widths[l], out.data() + base + l * n * 8);
  out.append(p, t32);
  p += t32;
  return size_t(p - src);
}
inline std::vector<unsigned> residueWidths(const seal::SEALContext& context) {
  std::vector<unsigned> w;
  for (const auto& m : context.first_context_data()->parms().coeff_modulus())
    w.push_back(unsigned(m.bit_count()));
  return w;
}

}  // namespace opt
}  // namespace rlweOkvs
