#include "rlwe-okvs/sspmt.h"

#include <cmath>
#include <cstdlib>
#include <limits>
#include <iomanip>
#include <memory>
#include <numeric>
#include <set>
#include <stdexcept>
#include <utility>

#include "GMW/Gmw.h"
#include "okvs.h"
#include "seal/util/numth.h"
#include "seal/util/ntt.h"
#include "seal/util/polyarithsmallmod.h"
#include "seal/util/uintarithsmallmod.h"

#include "macoro/when_all.h"

using namespace std;
using namespace seal;
using namespace oc;
using namespace volePSI;

namespace rlweOkvs {
namespace {
uint32_t chunkEnvOrDefault(const char *name, uint32_t fallback) {
  if (const char *value = std::getenv(name)) {
    auto parsed = static_cast<uint32_t>(std::strtoul(value, nullptr, 10));
    if (parsed > 0) {
      return parsed;
    }
  }
  return fallback;
}

uint32_t encodedBatchChunk() {
  return chunkEnvOrDefault("RLWE_OKVS_ENCODED_BATCH_CHUNK", 8);
}

uint32_t decodedLayerChunk() {
  return chunkEnvOrDefault("RLWE_OKVS_DECODED_LAYER_CHUNK", 8);
}

// Rejection removes the small modulo bias of reducing a random uint64_t.
uint64_t uniformFieldElement(PRNG& prng, const Modulus& modulus,
                             uint64_t candidate) {
  const uint64_t threshold = (uint64_t(0) - modulus.value()) % modulus.value();
  while (candidate < threshold) candidate = prng.get<uint64_t>();
  return seal::util::barrett_reduce_64(candidate, modulus);
}

}

void sspmtParams::configurePlainModulus(EncryptionParameters& parms) const {
  if (hePlainCrt) parms.set_plain_modulus_crt(crtFactors);
  else parms.set_plain_modulus(resolvePlainModulus());
}

Modulus sspmtParams::resolvePlainModulus() const {
  if (hePlainCrt) return Modulus(crtFactors[0] * crtFactors[1]);
  // Five 60-bit coefficient primes include the old fourth 60-bit plaintext
  // prime. Preserve that old choice when possible, otherwise select a distinct
  // batching prime; SEAL requires gcd(t, Q) = 1.
  const auto coefficientPrimes = CoeffModulus::Create(heNumSlots, heCoeffModulus);
  const auto candidates = seal::util::get_primes(
      2 * heNumSlots, hePlainModulusBits, coefficientPrimes.size() + 4);
  for (size_t i = 3; i < candidates.size(); ++i) {
    bool used = false;
    for (const auto& q : coefficientPrimes) used |= q == candidates[i];
    if (!used) return candidates[i];
  }
  throw std::invalid_argument("no distinct batching plaintext prime");
}

uint32_t SspmtSender::sequenceLayers(const std::vector<uint32_t> &itemBin,
                                     const std::vector<uint32_t> &itemBlock,
                                     uint32_t numSlots, uint32_t spanBlocks,
                                     std::vector<uint32_t> &itemToLayer,
                                     std::vector<uint32_t> &layerMinBlock,
                                     std::vector<uint32_t> &layerMaxBlock) {
  const uint32_t n = static_cast<uint32_t>(itemBin.size());
  itemToLayer.assign(n, UINT32_MAX);
  layerMinBlock.clear();
  layerMaxBlock.clear();
  if (n == 0) {
    return 0;
  }

  uint32_t max_block = 0;
  for (uint32_t i = 0; i < n; ++i) {
    max_block = std::max(max_block, itemBlock[i]);
  }

  std::vector<std::vector<uint32_t>> block_items(max_block + 1);
  for (uint32_t i = 0; i < n; ++i) {
    block_items[itemBlock[i]].push_back(i);
  }

  // Blocks are processed left to right, so a layer's min block is fixed at
  // creation and span admissibility is purely "min_block + spanBlocks > blk".
  // Layers are created with nondecreasing min block; the admissible ones form
  // a suffix [firstActive, end), and scanning it in order is exactly
  // "smallest anchor first" (earliest-expiring first).
  std::vector<std::vector<uint8_t>> used_bins;
  uint32_t firstActive = 0;

  for (uint32_t blk = 0; blk <= max_block; ++blk) {
    while (firstActive < layerMinBlock.size() &&
           layerMinBlock[firstActive] + spanBlocks <= blk) {
      ++firstActive;
    }
    for (uint32_t idx : block_items[blk]) {
      const uint32_t r = itemBin[idx];
      bool placed = false;
      for (uint32_t li = firstActive; li < used_bins.size(); ++li) {
        if (used_bins[li][r]) {
          continue;
        }
        used_bins[li][r] = 1;
        layerMaxBlock[li] = blk;
        itemToLayer[idx] = li;
        placed = true;
        break;
      }
      if (!placed) {
        used_bins.emplace_back(numSlots, 0);
        used_bins.back()[r] = 1;
        layerMinBlock.push_back(blk);
        layerMaxBlock.push_back(blk);
        itemToLayer[idx] = static_cast<uint32_t>(used_bins.size()) - 1;
      }
    }
  }
  return static_cast<uint32_t>(used_bins.size());
}

uint32_t SspmtSender::sequenceLayersOptimal(
    const std::vector<uint32_t> &itemBin,
    const std::vector<uint32_t> &itemBlock, uint32_t numSlots,
    uint32_t numBlocks, uint32_t spanBlocks,
    std::vector<uint32_t> &itemToLayer, std::vector<uint32_t> &layerMinBlock,
    std::vector<uint32_t> &layerMaxBlock) {
  const uint32_t n = static_cast<uint32_t>(itemBin.size());
  itemToLayer.assign(n, UINT32_MAX);
  layerMinBlock.clear();
  layerMaxBlock.clear();
  if (n == 0) {
    return 0;
  }
  const uint32_t b = numBlocks;
  const uint32_t z = std::max<uint32_t>(spanBlocks, 1);

  std::vector<std::vector<uint32_t>> block_items(b);
  for (uint32_t i = 0; i < n; ++i) {
    block_items[itemBlock[i]].push_back(i);
  }

  // --- Phase 1: how many windows, and where ---------------------------------
  // cnt[x][bin] counts the items of that bin with block in [x, y] as y sweeps,
  // and Mrun[x] = M([x, y]). pref[s] is the number of windows placed at starts
  // <= s (final for s < y, since windows are only ever added at the current
  // y). The supply reaching an interval [x, y] is total - pref[x-z], so the
  // shortfall over all x is max_x (Mrun[x] + pref[x-z]) - total.
  std::vector<std::vector<uint32_t>> cnt(b, std::vector<uint32_t>(numSlots, 0));
  std::vector<uint32_t> Mrun(b, 0);
  std::vector<uint64_t> pref(b, 0);
  std::vector<uint32_t> anchors;
  uint64_t total = 0;

  for (uint32_t y = 0; y < b; ++y) {
    for (uint32_t idx : block_items[y]) {
      const uint32_t bin = itemBin[idx];
      for (uint32_t x = 0; x <= y; ++x) {
        const uint32_t c = ++cnt[x][bin];
        if (c > Mrun[x]) {
          Mrun[x] = c;
        }
      }
    }

    uint64_t need = 0;
    for (uint32_t x = 0; x <= y; ++x) {
      const uint64_t supplyBelow = (x >= z) ? pref[x - z] : 0;
      need = std::max(need, (uint64_t)Mrun[x] + supplyBelow);
    }
    if (need > total) {
      anchors.insert(anchors.end(), need - total, y);
      total = need;
    }
    pref[y] = total;
  }

  // --- Phase 2: assign, leftmost admissible window first ---------------------
  // Anchors are nondecreasing and each bin's items arrive in block order, so a
  // single forward pointer per bin suffices: windows before it are either used
  // by this bin or can no longer cover its remaining items.
  const uint32_t L = static_cast<uint32_t>(anchors.size());
  std::vector<uint32_t> ptr(numSlots, 0);
  std::vector<uint32_t> lmin(L, UINT32_MAX), lmax(L, 0);

  for (uint32_t y = 0; y < b; ++y) {
    for (uint32_t idx : block_items[y]) {
      const uint32_t bin = itemBin[idx];
      uint32_t &p = ptr[bin];
      const uint32_t lo = (y >= z - 1) ? (y - z + 1) : 0;
      while (p < L && anchors[p] < lo) {
        ++p;
      }
      if (p == L || anchors[p] > y) {
        // Only reachable if a Hall constraint was violated, which phase 1
        // rules out.
        throw RTE_LOC;
      }
      itemToLayer[idx] = p;
      lmin[p] = std::min(lmin[p], y);
      lmax[p] = std::max(lmax[p], y);
      ++p;
    }
  }

  // --- Phase 3: drop the windows no item landed in --------------------------
  std::vector<uint32_t> remap(L, UINT32_MAX);
  uint32_t kept = 0;
  for (uint32_t l = 0; l < L; ++l) {
    if (lmin[l] != UINT32_MAX) {
      remap[l] = kept++;
      layerMinBlock.push_back(lmin[l]);
      layerMaxBlock.push_back(lmax[l]);
    }
  }
  for (uint32_t i = 0; i < n; ++i) {
    itemToLayer[i] = remap[itemToLayer[i]];
  }
  return kept;
}

void SspmtSender::sequenceTwoTier(const std::vector<uint32_t>& itemBin) {
  if (mOverflowLayers >= mLayerBudget) {
    throw std::invalid_argument("overflowLayers must be below the layer budget");
  }
  const uint32_t Lm = mLayerBudget - mOverflowLayers;
  const uint32_t Lo = mOverflowLayers;
  const uint32_t b = mNumBlocks;
  const uint32_t z = std::min(mSpanBlocks, b);
  // Public schedule: Lm windows of z blocks, starts evenly spaced over
  // [-(z-1), b).
  std::vector<int64_t> starts(Lm);
  for (uint32_t j = 0; j < Lm; ++j) {
    starts[j] = int64_t(uint64_t(j) * (b + z - 1) / Lm) - int64_t(z - 1);
  }
  std::vector<std::vector<uint32_t>> items(b);
  for (uint32_t i = 0; i < mN; ++i) items[mItemToBlockIdx[i]].push_back(i);

  mItemToRowIdx.assign(mN, 0);
  mItemToShift.assign(mN, 0);
  mLayerMinBlock.assign(mNumLayers, UINT32_MAX);
  mLayerMaxBlock.assign(mNumLayers, 0);
  auto place = [&](uint32_t item, uint32_t layer, uint8_t row, uint32_t shift) {
    mItemToLayerIdx[item] = layer;
    mItemToRowIdx[item] = row;
    mItemToShift[item] = static_cast<uint8_t>(shift);
    const uint32_t block = mItemToBlockIdx[item];
    mLayerMinBlock[layer] = std::min(mLayerMinBlock[layer], block);
    mLayerMaxBlock[layer] = std::max(mLayerMaxBlock[layer], block);
  };

  // Main tier: each column fills its own two slots of the earliest-expiring
  // active window. Earlier windows are full or expired, so one cursor per
  // column is enough.
  std::vector<uint32_t> cursor(mRowSlots, 0);
  std::vector<uint8_t> used(mRowSlots, 0);
  std::vector<std::vector<uint32_t>> overflow(mRowSlots);
  uint64_t overflowCount = 0;
  for (uint32_t block = 0; block < b; ++block) {
    for (uint32_t item : items[block]) {
      const uint32_t col = itemBin[item];
      uint32_t& wdw = cursor[col];
      while (wdw < Lm && starts[wdw] + int64_t(z) <= int64_t(block)) {
        ++wdw;
        used[col] = 0;
      }
      if (wdw < Lm && starts[wdw] <= int64_t(block)) {
        place(item, wdw, used[col], 0);
        if (++used[col] == 2) { ++wdw; used[col] = 0; }
      } else {
        overflow[col].push_back(item);
        ++overflowCount;
      }
    }
  }

  // Overflow tier: Lo full-range layers, 2*Lo slots per column, an item of
  // column tau may use columns tau, tau-1, ..., tau-overflowShift (cyclic).
  // Sweeping the columns downwards and serving the oldest pending items first
  // is the work-conserving FIFO queue; it meets every deadline iff a feasible
  // placement exists. Start the sweep where that queue is empty.
  const uint32_t cap = 2 * Lo;
  uint64_t backlog = 0;
  int64_t startCol = -1;
  for (uint32_t step = 0; step < 2 * mRowSlots && startCol < 0; ++step) {
    const uint32_t col = (2 * mRowSlots - 1 - step) % mRowSlots;
    backlog += overflow[col].size();
    backlog -= std::min<uint64_t>(backlog, cap);
    if (step >= mRowSlots && backlog == 0) {
      startCol = (col + mRowSlots - 1) % mRowSlots;
    }
  }
  if (startCol < 0) {
    std::cout << "two-tier sequencing: overflow tier is overloaded ("
              << overflowCount << " items)" << std::endl;
    throw RTE_LOC;
  }
  // Any placement with shifts <= overflowShift is valid. The queue order
  // (policy 2) is the one the budget is proven for. Policy 0 first tries to
  // keep every column's own items at shift zero in the low overflow layers
  // and to put only the excess, shifted, into the high ones: a layer then
  // sees few distinct rotation amounts. It falls back to the queue order.
  struct Placement { uint32_t item, slot, shift; };
  std::vector<Placement> placements;
  const auto sweep = [&](uint32_t policy) -> bool {
    placements.clear();
    std::vector<std::pair<uint32_t, uint32_t>> queue;  // (item, source column)
    size_t head = 0;
    std::vector<uint32_t> slotsUsed(mRowSlots, 0);
    const uint32_t steps =
        mRowSlots + (mOverflowDebugDelay ? mOverflowShift : 0);
    for (uint32_t step = 0; step < steps; ++step) {
      const uint32_t col =
          (uint32_t(startCol) + 2 * mRowSlots - step) % mRowSlots;
      uint32_t low = slotsUsed[col], high = cap;
      if (step < mRowSlots) {
        for (uint32_t item : overflow[col]) {
          if (policy == 0 && low < high) placements.push_back({item, low++, 0});
          else queue.push_back({item, col});
        }
      }
      while (low < high && head < queue.size()) {
        const uint32_t shift =
            (queue[head].second + mRowSlots - col) % mRowSlots;
        if (shift < mOverflowDebugDelay) break;
        if (shift > mOverflowShift) return false;
        const uint32_t slot = (policy == 2 || shift == 0) ? low++ : --high;
        placements.push_back({queue[head].first, slot, shift});
        ++head;
      }
      slotsUsed[col] = low;
    }
    return head == queue.size();
  };
  uint32_t policyUsed = mOverflowDebugDelay ? 2 : mOverflowPolicy;
  if (!sweep(policyUsed)) {
    policyUsed = 2;
    if (!sweep(2)) {
      std::cout << "two-tier sequencing: an overflow item needs a shift above "
                << mOverflowShift << std::endl;
      throw RTE_LOC;
    }
  }
  uint32_t maxShift = 0;
  uint64_t nearShift = 0, shiftedItems = 0;
  for (const auto& pl : placements) {
    maxShift = std::max(maxShift, pl.shift);
    nearShift += pl.shift <= 2;
    shiftedItems += pl.shift != 0;
    place(pl.item, Lm + pl.slot / 2, static_cast<uint8_t>(pl.slot % 2), pl.shift);
  }
  mNumRealLayers = 0;
  for (uint32_t l = 0; l < mNumLayers; ++l) {
    mNumRealLayers += mLayerMinBlock[l] != UINT32_MAX;
  }
  std::cout << "TWO_TIER main=" << Lm << " overflow_layers=" << Lo
            << " overflow_shift=" << mOverflowShift
            << " overflow_items=" << overflowCount
            << " max_shift_used=" << maxShift
            << " items_with_shift_le2=" << nearShift
            << " shifted_items=" << shiftedItems
            << " policy=" << policyUsed
            << " nonempty_layers=" << mNumRealLayers << std::endl;
}

void SspmtSender::sequencing(const std::vector<uint32_t> &start_pos_spacing) {
  std::vector<uint32_t> item_binidx(mN);
  for (uint32_t i = 0; i < mN; ++i) {
    uint32_t pos = start_pos_spacing[i];
    item_binidx[i] = pos % mRowSlots;
    mItemToBlockIdx[i] = pos / mRowSlots;
  }

  if (mOverflowLayers) {
    sequenceTwoTier(item_binidx);
  } else if (mColumnShift) {
    mNumRealLayers = sequencePairsShift(
        item_binidx, mItemToBlockIdx, mRowSlots, mSpanBlocks, mColumnShift,
        mItemToLayerIdx, mItemToRowIdx, mItemToShift, mLayerMinBlock,
        mLayerMaxBlock);
    uint64_t shifted = 0;
    for (auto d : mItemToShift) shifted += d != 0;
    std::cout << "COLUMN_SHIFT max=" << mColumnShift << " real_pairs="
              << mNumRealLayers << " budget=" << mLayerBudget
              << " shifted_items=" << shifted << std::endl;
    if (mNumRealLayers > mLayerBudget) {
      std::cout << "sequencing: " << mNumRealLayers << " layers exceed the "
                << mLayerBudget << " layer budget" << std::endl;
      throw RTE_LOC;
    }
  } else {
  mItemToShift.assign(mN, 0);
  mNumRealLayers = sequencePairs(item_binidx, mItemToBlockIdx, mRowSlots,
                                mSpanBlocks, mItemToLayerIdx, mItemToRowIdx,
                                mLayerMinBlock, mLayerMaxBlock);

  // The realized layer count is a function of Y (its collision structure), so
  // it is padded up to the public budget before anything leaves this party.
  //
  // The budget bounds the *minimum* layer count, so overshooting it with the
  // greedy is not yet the abort event: fall back to the optimal sequencing
  // first. The globally alternating fixed labels preserve the interval
  // demand ceil(max_tau Q_tau / 2) in both paths.
  if (mNumRealLayers > mLayerBudget) {
    mNumRealLayers = sequencePairsOptimal(
        item_binidx, mItemToBlockIdx, mRowSlots, mNumBlocks, mSpanBlocks,
        mItemToLayerIdx, mItemToRowIdx, mLayerMinBlock, mLayerMaxBlock);
  }
  if (mNumRealLayers > mLayerBudget) {
    std::cout << "sequencing: " << mNumRealLayers << " layers exceed the "
              << mLayerBudget << " layer budget" << std::endl;
    throw RTE_LOC;
  }
  }

  // The layout. Padding layers hold no item; their anchor is bookkeeping only.
  // They are left where the sequencer put them, in a suffix: the sequencer
  // front-loads each bin, so early layers are denser, but that is a prior the
  // receiver can compute from the public parameters alone -- its view is
  // uniform shares, with nothing in it that correlates with occupancy, so
  // there is nothing for the prior to be applied to. (Where slot coordinates
  // do become visible, as in the PSU transfer, permuting the layers would not
  // be enough either; that needs the permute+share step noted in pso.h.)
  mSlotToItem.assign(static_cast<size_t>(mNumLayers) * mNumSlots, UINT32_MAX);
  for (uint32_t i = 0; i < mN; ++i) {
    const uint32_t outCol =
        (item_binidx[i] + mRowSlots - mItemToShift[i]) % mRowSlots;
    const uint32_t slot = mItemToRowIdx[i] * mRowSlots + outCol;
    mSlotToItem[static_cast<size_t>(mItemToLayerIdx[i]) * mNumSlots + slot] = i;
  }

  mLayerMinBlock.resize(mNumLayers);
  mLayerMaxBlock.resize(mNumLayers);
  mLayerIsPadding.assign(mNumLayers, 0);
  if (mOverflowLayers) {
    // Two-tier: layer indices are fixed by the public schedule, so an empty
    // layer can sit anywhere, not only in a suffix.
    std::vector<uint8_t> used(mNumLayers, 0);
    for (uint32_t i = 0; i < mN; ++i) used[mItemToLayerIdx[i]] = 1;
    for (uint32_t l = 0; l < mNumLayers; ++l) {
      if (!used[l]) {
        mLayerMinBlock[l] = 0;
        mLayerMaxBlock[l] = 0;
        mLayerIsPadding[l] = 1;
      }
    }
    return;
  }
  for (uint32_t l = mNumRealLayers; l < mNumLayers; ++l) {
    mLayerMinBlock[l] = 0;
    mLayerMaxBlock[l] = 0;
    mLayerIsPadding[l] = 1;
  }

}

void SspmtSender::init(uint32_t n, uint32_t nReceiver, sspmtParams ssParams,
                       oc::block seed) {
  EncryptionParameters parms(scheme_type::bgv);
  mNumSlots = ssParams.heNumSlots;
  parms.set_poly_modulus_degree(mNumSlots);

  mN = n;
  mNreceiver = nReceiver;
  mM = roundUpTo(ssParams.bandExpansion * n, mNumSlots);
  mW = ssParams.bandWidth;
  if (mW == 0 || mW > mM || mNumSlots < 4 || (mNumSlots & 1)) {
    throw std::invalid_argument("invalid dense decode geometry");
  }
  mRowSlots = mNumSlots / 2;
  mNumBlocks = mM / mRowSlots;
  mNumBatch = mM / mNumSlots;
  mSpanBlocks = ssParams.resolveSpanBlocks(mN);
  mFloodBits = ssParams.floodBits;
  mDecodeMode = ssParams.decodeMode;
  mColumnShift = ssParams.columnShift;
  mOverflowLayers = ssParams.twoTierActive(mN) ? ssParams.overflowLayers : 0;
  mOverflowShift = ssParams.overflowShift;
  mOverflowDebugDelay = ssParams.overflowDebugDelay;
  mOverflowFloodBits = ssParams.overflowFloodBits;
  mOverflowPolicy = ssParams.overflowPolicy;
  if (mOverflowFloodBits > 62) throw std::invalid_argument("overflowFloodBits");
  if ((mColumnShift || mOverflowLayers) && mDecodeMode != DecodeMode::OutputWrap) {
    throw std::invalid_argument("column shifts require the OutputWrap decode");
  }
  if (mOverflowShift > 255 || (mOverflowLayers && mColumnShift)) {
    throw std::invalid_argument("invalid two-tier parameters");
  }
  mPrng.SetSeed(seed);

  // The layout is fixed by the public parameters, not by the sequencing --
  // the sender pads up to it. Setting the layer count here rather than in
  // sequencing() is what lets setup() size the GMW before any input is known.
  mLayerBudget = ssParams.resolveOutputBudget(mN, mM, mSpanBlocks);
  mNumLayers = mLayerBudget;

  mItemToBlockIdx.resize(mN);
  mItemToLayerIdx.resize(mN);

  parms.set_coeff_modulus(
      CoeffModulus::Create(mNumSlots, ssParams.heCoeffModulus));
  mModulus = ssParams.resolvePlainModulus();
  ssParams.configurePlainModulus(parms);
  mEqualityBits = ssParams.equalityBitLength(mN);

  mContext = make_shared<SEALContext>(parms, true, sec_level_type::tc128);
  if (!mContext->parameters_set()) {
    throw std::invalid_argument(mContext->parameter_error_message());
  }
  mBatchEncoder = make_unique<BatchEncoder>(*mContext);
  mEvaluator = make_unique<Evaluator>(*mContext);

  // Compute the public correction factor of the exact modulus-switch path.
  // Every fresh input has factor 1 and plaintext multiplies/rotations preserve
  // it. Preparing masks with this factor avoids SEAL's scalar factor balancing.
  auto level = mContext->first_context_data();
  if (ssParams.heReturnModuli < 2 ||
      ssParams.heReturnModuli > level->parms().coeff_modulus().size()) {
    throw std::invalid_argument("invalid returned ciphertext modulus count");
  }
  mReturnCorrectionFactor = 1;
  while (level->parms().coeff_modulus().size() > ssParams.heReturnModuli) {
    uint64_t inverse;
    if (!seal::util::try_invert_uint_mod(
            level->parms().coeff_modulus().back().value(), mModulus, inverse)) {
      throw std::logic_error("noninvertible BGV modulus-switch prime");
    }
    mReturnCorrectionFactor = seal::util::multiply_uint_mod(
        mReturnCorrectionFactor, inverse, mModulus);
    level = level->next_context_data();
  }
  mReturnParms = level->parms_id();
};

void SspmtSender::addFloodingNoise(seal::Ciphertext &ct, uint32_t floodBits) {
  // BGV keeps the message in the low bits: c0 + c1*s = m + t*e, so the noise
  // has to be added as a multiple of t. Ciphertexts are stored in NTT form,
  // hence the transform before accumulating.
  const auto ctxData = mContext->get_context_data(ct.parms_id());
  const auto &coeffMod = ctxData->parms().coeff_modulus();
  const auto ntt = ctxData->small_ntt_tables();
  const size_t N = ctxData->parms().poly_modulus_degree();
  const uint64_t t = mModulus.value();
  const uint64_t bound = uint64_t(1) << floodBits;
  const uint64_t mask = (uint64_t(1) << (floodBits + 1)) - 1;

  std::vector<uint64_t> raw(N), tmp(N);
  mPrng.get<uint64_t>(raw);

  for (size_t i = 0; i < coeffMod.size(); ++i) {
    const auto &q = coeffMod[i];
    const uint64_t tq = seal::util::barrett_reduce_64(t, q);
    const uint64_t bq = seal::util::barrett_reduce_64(bound, q);
    for (size_t j = 0; j < N; ++j) {
      // e uniform over [-2^floodBits, 2^floodBits)
      uint64_t v = seal::util::barrett_reduce_64(raw[j] & mask, q);
      v = seal::util::sub_uint_mod(v, bq, q);
      tmp[j] = seal::util::multiply_uint_mod(v, tq, q);
    }
    seal::util::ntt_negacyclic_harvey(tmp.data(), ntt[i]);
    uint64_t *c0 = ct.data(0) + i * N;
    seal::util::add_poly_coeffmod(c0, tmp.data(), N, q, c0);
  }
}

void SspmtSender::buildFloodedMasks() {
  // Masks are the sender's own randomness, so the whole thing is offline.
  mMasks.resize(static_cast<size_t>(mNumLayers) * mNumSlots);
  mFloodedMasks.resize(mNumLayers);

  vector<uint64_t> raw(mNumSlots);
  Plaintext ptxt;
  for (uint32_t lay = 0; lay < mNumLayers; ++lay) {
    mPrng.get<uint64_t>(raw);
    for (uint32_t bin = 0; bin < mNumSlots; ++bin) {
      raw[bin] = uniformFieldElement(mPrng, mModulus, raw[bin]);
      mMasks[(size_t)lay * mNumSlots + bin] = raw[bin];
    }
    mBatchEncoder->encode(raw, ptxt);

    mEncryptor->encrypt_zero(mReturnParms, mFloodedMasks[lay]);
    // Zero remains zero under any nonzero BGV correction factor. add_plain
    // then encodes factor * mask, so decryption still recovers the same mask.
    // Both real and padding outputs use this same public factor.
    mFloodedMasks[lay].correction_factor() = mReturnCorrectionFactor;
    mEvaluator->add_plain_inplace(mFloodedMasks[lay], ptxt);
    const bool overflowLayer =
        mOverflowLayers && lay >= mNumLayers - mOverflowLayers;
    addFloodingNoise(mFloodedMasks[lay], overflowLayer && mOverflowFloodBits
                                             ? mOverflowFloodBits
                                             : mFloodBits);
  }
}

void SspmtSender::initGmw() {
  const u64 keyBitLength = mEqualityBits;
  auto cir = isZeroCircuit(keyBitLength);
  mGmw.setTimer(getTimer());
  mGmw.init(getLayoutSize(), cir, 1, mOTeBatchSize, 0, mPrng.get());
}

Proto SspmtSender::setup(Socket &chl) {
  if (mSetupDone) {
    co_return;
  }

  setTimePoint("Sender::Setup begin");
  profileMark("init");

  // The receiver's public key re-randomizes returned ciphertexts. The row
  // rotation and row-swap keys follow in a separate setup message.
  string pkstr;
  co_await chl.recvResize(pkstr);
  {
    stringstream pkstream(pkstr);
    PublicKey pk;
    pk.load(*mContext, pkstream);
    mEncryptor = make_unique<Encryptor>(*mContext, pk);
  }
  string gkstr;
  co_await chl.recvResize(gkstr);
  stringstream gkstream(gkstr);
  mGaloisKeys.load(*mContext, gkstream);
  co_await chl.recv(mRowMapSeed);
  cout << "SSPMT_ROWMAP role=sender seed=" << mRowMapSeed << endl;
  cout << "Sender receives " << gkstr.size() << " Bytes of Galois keys" << endl;
  profileMark("keys_recv");
  buildFloodedMasks();
  setTimePoint("Sender::Setup (keys & flooded masks)");
  profileMark("flood_masks");

  initGmw();
  co_await mGmw.generateTriple(chl);
  mSetupDone = true;
  setTimePoint("Sender::Setup (GMW triples)");
  profileMark("gmw_triples");
}

Proto SspmtSender::run(const std::vector<oc::block> &Y, oc::BitVector &results,
                       Socket &chl) {
  // The triples are input independent; if the offline phase was skipped they
  // are generated here instead, before any input-dependent work starts.
  co_await setup(chl);

  mRowRotations = mColumnSwaps = mDirectMults = mCrossMults = mEncodedDiagonals = 0;
  preprocess(Y);
  vector<vector<Ciphertext>> encoded_in_he(mNumBatch);
  co_await recv_encoded_chunks(encoded_in_he, chl);
  prepareRotations(encoded_in_he);
  co_await send_decoded_chunks(encoded_in_he, chl);
  cout << "DENSE_OPS input_ct=" << mNumBatch
       << " real_pairs=" << mNumRealLayers << " padded_pairs=" << mNumLayers
       << " row_rotations=" << mRowRotations << " column_swaps=" << mColumnSwaps
       << " direct_mults=" << mDirectMults << " cross_mults=" << mCrossMults
       << " encoded_diagonals=" << mEncodedDiagonals
       << " decode_mode=" << (mDecodeMode == DecodeMode::OutputWrap ? "wrap" : "swap")
       << endl;

  const u64 nInst = getLayoutSize();
  const u64 keyBitLength = mEqualityBits;
  const u64 keyByteLength = oc::divCeil(keyBitLength, 8);

  oc::Matrix<u8> gmwin(nInst, keyByteLength, oc::AllocType::Uninitialized);
  for (size_t i = 0; i < nInst; i++) {
    memcpy(&gmwin(i, 0), &mMasks[i], keyByteLength);
  }
  mGmw.setInput(0, gmwin);
  co_await mGmw.run(chl);  // triples already generated -> online only

  auto rr = mGmw.getOutputView(0);
  results.resize(nInst);
  std::copy(rr.begin(), rr.end(), results.data());
  setTimePoint("Sender::Online GMW");
  profileMark("gmw_online");
}

void SspmtSender::preprocess(const std::vector<oc::block> &Y) {
  PrimeFieldOkvs okvs;
  okvs.init(Y.size(), mM, mW, mModulus);
  vector<uint64_t> bands_flat(size_t(mN) * mW);
  vector<uint32_t> start_pos(mN);
  okvs.setRowMapSeed(mRowMapSeed);
  okvs.generate_band(Y, bands_flat, start_pos, oc::ZeroBlock);
  setTimePoint("Sender::Generate Bands");
  profileMark("bands");

  vector<uint32_t> start_pos_spacing(mN);
  for (uint32_t i = 0; i < mN; ++i) {
    const uint32_t col = start_pos[i] / mNumBlocks;
    const uint32_t block = start_pos[i] % mNumBlocks;
    start_pos_spacing[i] = block * mRowSlots + col;
  }
  sequencing(start_pos_spacing);
  setTimePoint("Sender::Sequencing");
  profileMark("sequencing");

  struct BinMeta {
    uint32_t slot;
    const uint64_t* band;
    uint32_t start;
    uint32_t shift;
  };
  struct Contrib {
    uint32_t slot;
    uint64_t coefficient;
    bool cross;
  };
  // Chunk by unwrapped *pair* index: even/odd blocks must be collected
  // together before encoding, including at chunk and wrap boundaries.
  constexpr uint32_t PAIR_CHUNK = 64;
  vector<BinMeta> metadata;
  metadata.reserve(mNumSlots);
  vector<uint32_t> counts(PAIR_CHUNK), offsets(PAIR_CHUNK + 1), next(PAIR_CHUNK);
  vector<Contrib> contributions;
  vector<uint64_t> direct(mNumSlots, 0), cross(mNumSlots, 0);
  vector<uint8_t> shiftSeen(256, 0);
  vector<uint32_t> layerShifts;
  mDecodeTerms.clear();
  mDecodeTerms.resize(mNumLayers);

  for (uint32_t layer = 0; layer < mNumLayers; ++layer) {
    if (mLayerIsPadding[layer]) continue;
    metadata.clear();
    for (uint32_t slot = 0; slot < mNumSlots; ++slot) {
      const uint32_t item = mSlotToItem[size_t(layer) * mNumSlots + slot];
      if (item != UINT32_MAX) {
        metadata.push_back({slot, bands_flat.data() + size_t(item) * mW,
                            mItemToBlockIdx[item], mItemToShift[item]});
      }
    }

    const uint64_t firstPair = uint64_t(mLayerMinBlock[layer]) / 2;
    const uint64_t lastPair = (uint64_t(mLayerMaxBlock[layer]) + mW - 1) / 2;
    // One pass per output-column shift d: an item placed d columns to the
    // left of its inputs joins rotation bucket (wrap + d).
    layerShifts.clear();
    std::fill(shiftSeen.begin(), shiftSeen.end(), 0);
    for (const auto& bm : metadata) shiftSeen[bm.shift] = 1;
    for (uint32_t d = 0; d < shiftSeen.size(); ++d) {
      if (shiftSeen[d]) layerShifts.push_back(d);
    }
    for (uint32_t d : layerShifts)
    for (uint64_t beginPair = firstPair; beginPair <= lastPair; beginPair += PAIR_CHUNK) {
      const uint64_t endPair = std::min(lastPair + 1, beginPair + PAIR_CHUNK);
      const uint32_t len = endPair - beginPair;
      std::fill_n(counts.begin(), len, 0);

      // Two passes retain the baseline's compact flat contribution buffer.
      for (const auto& bm : metadata) {
        if (bm.shift != d) continue;
        const uint64_t lo = std::max<uint64_t>(bm.start, 2 * beginPair);
        const uint64_t hi = std::min<uint64_t>(uint64_t(bm.start) + mW, 2 * endPair);
        for (uint64_t B = lo; B < hi; ++B) {
          if (bm.band[B - bm.start] != 0) ++counts[B / 2 - beginPair];
        }
      }
      offsets[0] = 0;
      for (uint32_t j = 0; j < len; ++j) offsets[j + 1] = offsets[j] + counts[j];
      std::copy_n(offsets.begin(), len, next.begin());
      contributions.resize(offsets[len]);

      for (const auto& bm : metadata) {
        if (bm.shift != d) continue;
        const uint32_t outRow = bm.slot / mRowSlots;
        const uint32_t col = bm.slot % mRowSlots;
        const uint64_t lo = std::max<uint64_t>(bm.start, 2 * beginPair);
        const uint64_t hi = std::min<uint64_t>(uint64_t(bm.start) + mW, 2 * endPair);
        for (uint64_t B = lo; B < hi; ++B) {
          const uint64_t coefficient = bm.band[B - bm.start];
          if (!coefficient) continue;
          const uint32_t inputRow = B & 1; // b is even
          const uint32_t j = B / 2 - beginPair;
          // R^w(c) * d = R^w(c * R^-w(d)). SEAL's positive
          // rotate_rows moves left, so move the plaintext coefficient right.
          // Store the shifted slot here so scratch clearing uses it too.
          const uint32_t inputCol = mDecodeMode == DecodeMode::OutputWrap
              ? uint32_t((uint64_t(col) + B / mNumBlocks + d) % mRowSlots)
              : col;
          contributions[next[j]++] = {
              inputRow * mRowSlots + inputCol, coefficient, inputRow != outRow};
        }
      }

      for (uint32_t j = 0; j < len; ++j) {
        if (offsets[j] == offsets[j + 1]) continue;
        const uint64_t v = beginPair + j;
        DecodeTerm term{uint32_t(v % mNumBatch), uint32_t(v / mNumBatch) + d,
                        std::nullopt, std::nullopt};
        bool hasDirect = false, hasCross = false;
        for (uint32_t c = offsets[j]; c < offsets[j + 1]; ++c) {
          const auto& cv = contributions[c];
          (cv.cross ? cross : direct)[cv.slot] = cv.coefficient;
          (cv.cross ? hasCross : hasDirect) = true;
        }
        if (hasDirect) {
          term.direct.emplace();
          mBatchEncoder->encode(direct, *term.direct);
          ++mEncodedDiagonals;
        }
        if (hasCross) {
          term.cross.emplace();
          mBatchEncoder->encode(cross, *term.cross);
          ++mEncodedDiagonals;
        }
        mDecodeTerms[layer].push_back(std::move(term));
        for (uint32_t c = offsets[j]; c < offsets[j + 1]; ++c) {
          const auto& cv = contributions[c];
          (cv.cross ? cross : direct)[cv.slot] = 0;
        }
      }
    }
  }
  setTimePoint("Sender::HE Encode");
  profileMark("diagonal_encode");
}

uint32_t SspmtSender::maxWrapForPair(uint32_t pair) const {
  const uint64_t betaMax = std::min<uint64_t>(mNumBlocks - 1, mM - mW);
  const uint64_t maxB = betaMax + mW - 1;
  return uint32_t((maxB - 2ULL * pair) / mNumBlocks);
}

void SspmtSender::prepareRotations(
    std::vector<std::vector<seal::Ciphertext>>& inputs) {
  if (mDecodeMode == DecodeMode::OutputWrap) {
    // The output rotations are included in the decode stage instead.
    setTimePoint("Sender::Input row rotations skipped");
    profileMark("row_rotations");
    return;
  }
  for (uint32_t pair = 0; pair < mNumBatch; ++pair) {
    inputs[pair].resize(size_t(maxWrapForPair(pair)) + 1);
    for (uint32_t wrap = 1; wrap < inputs[pair].size(); ++wrap) {
      mEvaluator->rotate_rows(inputs[pair][wrap - 1], 1, mGaloisKeys,
                             inputs[pair][wrap]);
      ++mRowRotations;
    }
  }
  setTimePoint("Sender::Prepare row rotations");
  profileMark("row_rotations");
}

void SspmtSender::encrypted_decode(
    const std::vector<std::vector<seal::Ciphertext>> &encoded_in_he,
    std::vector<seal::Ciphertext> &decoded_in_he, uint32_t layerBegin,
    uint32_t layerEnd) {
  decoded_in_he.resize(layerEnd - layerBegin);
  for (uint32_t layer = layerBegin; layer < layerEnd; ++layer) {
    Ciphertext& out = decoded_in_he[layer - layerBegin];
    if (mLayerIsPadding[layer]) {
      out = mFloodedMasks[layer];
      continue;
    }

    std::optional<Ciphertext> direct, cross;
    auto multiplyAdd = [&](std::optional<Ciphertext>& acc,
                           const Ciphertext& ct,
                           const std::optional<Plaintext>& diagonal,
                           uint64_t& count) {
      if (!diagonal) return;
      Ciphertext term;
      mEvaluator->multiply_plain(ct, *diagonal, term);
      ++count;
      if (acc) mEvaluator->add_inplace(*acc, term);
      else acc = std::move(term);
    };
    auto finishSwap = [&](std::optional<Ciphertext>& directAcc,
                          std::optional<Ciphertext>& crossAcc) {
      if (!crossAcc) return;
      mEvaluator->rotate_columns_inplace(*crossAcc, mGaloisKeys);
      ++mColumnSwaps;
      if (directAcc) mEvaluator->add_inplace(*directAcc, *crossAcc);
      else directAcc = std::move(crossAcc);
    };
    if (mDecodeMode == DecodeMode::OutputSwap) {
      for (const auto& term : mDecodeTerms[layer]) {
        const auto& ct = encoded_in_he[term.inputPair][term.wrap];
        multiplyAdd(direct, ct, term.direct, mDirectMults);
        multiplyAdd(cross, ct, term.cross, mCrossMults);
      }
      finishSwap(direct, cross);
    } else {
      struct WrapBucket {
        std::optional<Ciphertext> direct, cross;
      };
      uint32_t maxWrap = 0;
      for (const auto& term : mDecodeTerms[layer]) {
        maxWrap = std::max(maxWrap, term.wrap);
      }
      std::vector<WrapBucket> buckets(size_t(maxWrap) + 1);
      for (const auto& term : mDecodeTerms[layer]) {
        const auto& ct = encoded_in_he[term.inputPair][0];
        auto& bucket = buckets[term.wrap];
        multiplyAdd(bucket.direct, ct, term.direct, mDirectMults);
        multiplyAdd(bucket.cross, ct, term.cross, mCrossMults);
      }
      // First finish each bucket's output swap, then undo its column shift.
      // Horner folding computes sum_w R^w(T_w) with only maxWrap rotations,
      // using the same +1 key as the input-rotation path, including gaps.
      for (size_t wrap = buckets.size(); wrap-- > 0;) {
        auto& bucket = buckets[wrap];
        finishSwap(bucket.direct, bucket.cross);
        if (direct) {
          mEvaluator->rotate_rows_inplace(*direct, 1, mGaloisKeys);
          ++mRowRotations;
        }
        if (bucket.direct) {
          if (direct) mEvaluator->add_inplace(*direct, *bucket.direct);
          else direct = std::move(bucket.direct);
        }
      }
    }
    if (!direct) {
      out = mFloodedMasks[layer];
      continue;
    }

    out = std::move(*direct);
    // Finish all output swaps and wraps before attaching slot-indexed masks.
    // Flooding remains at the return level, after modulus switching.
    mEvaluator->mod_switch_to_inplace(out, mReturnParms);
    if (out.correction_factor() != mReturnCorrectionFactor) {
      throw std::logic_error("unexpected BGV return correction factor");
    }
    mEvaluator->add_inplace(out, mFloodedMasks[layer]);
  }
}

Proto SspmtSender::recv_encoded_chunks(
    std::vector<std::vector<seal::Ciphertext>> &encoded_in_he, Socket &chl) {
  SEALContext context = *mContext;
  size_t recvBytes = 0;
  uint64_t recvCtxts = 0;
  string recvstring;
  stringstream recvstream;

  const uint32_t chunkSize = encodedBatchChunk();
  for (uint32_t jBegin = 0; jBegin < mNumBatch; jBegin += chunkSize) {
    const uint32_t jEnd = std::min<uint32_t>(mNumBatch, jBegin + chunkSize);
    co_await chl.recvResize(recvstring);
    recvBytes += recvstring.size();

    recvstream.clear();
    recvstream.str(recvstring);

    for (uint32_t j = jBegin; j < jEnd; ++j) {
      encoded_in_he[j].resize(1);
      encoded_in_he[j][0].load(context, recvstream);
      ++recvCtxts;
    }
  }

  cout << "Sender receives " << recvCtxts << " Ctxts of OKVS Encoding, "
       << recvBytes << " Bytes" << endl;

  setTimePoint("Sender::Recv ctxts & Serialize");
  profileMark("input_recv");
}

Proto SspmtSender::send_decoded_chunks(
    const std::vector<std::vector<seal::Ciphertext>> &encoded_in_he,
    Socket &chl) {
  // The layer count is the public budget, known to both parties from the
  // parameters, so it is never transmitted: the realized count depends on Y.
  size_t sentBytes = 0;
  std::vector<Ciphertext> decoded_chunk;
  stringstream sendstream;
  const uint32_t chunkSize = decodedLayerChunk();

  for (uint32_t layerBegin = 0; layerBegin < mNumLayers;
       layerBegin += chunkSize) {
    const uint32_t layerEnd =
        std::min<uint32_t>(mNumLayers, layerBegin + chunkSize);

    encrypted_decode(encoded_in_he, decoded_chunk, layerBegin, layerEnd);

    sendstream.clear();
    sendstream.str("");
    for (size_t i = 0; i < decoded_chunk.size(); ++i) {
      decoded_chunk[i].save(sendstream);
    }

    auto payload = sendstream.str();
    sentBytes += payload.size();
    co_await chl.send(move(payload));
  }

  cout << "Sender sends " << mNumLayers << " decoded ctxts, " << sentBytes
       << " Bytes" << endl;

  setTimePoint("Sender::Encrypted OKVS Decoding & Send Back");
  profileMark("decode_send");
}

void SspmtReceiver::init(uint32_t n, uint32_t nSender, sspmtParams ssParams,
                         oc::block seed) {
  EncryptionParameters parms(scheme_type::bgv);
  mNumSlots = ssParams.heNumSlots;
  parms.set_poly_modulus_degree(mNumSlots);

  mN = n;
  mNsender = nSender;
  mM = roundUpTo(ssParams.bandExpansion * n, mNumSlots);
  mW = ssParams.bandWidth;
  if (mW == 0 || mW > mM || mNumSlots < 4 || (mNumSlots & 1)) {
    throw std::invalid_argument("invalid dense decode geometry");
  }
  mRowSlots = mNumSlots / 2;
  mNumBlocks = mM / mRowSlots;
  mNumBatch = mM / mNumSlots;
  mPrng.SetSeed(seed);

  // Same public formula as the sender's, over the sender's set size: both
  // parties must agree on the layout size without communicating it.
  mLayerBudget = ssParams.resolveOutputBudget(
      mNsender, mM, ssParams.resolveSpanBlocks(mNsender));

  parms.set_coeff_modulus(
      CoeffModulus::Create(mNumSlots, ssParams.heCoeffModulus));
  mModulus = ssParams.resolvePlainModulus();
  ssParams.configurePlainModulus(parms);
  mEqualityBits = ssParams.equalityBitLength(mNsender);

  mContext = make_shared<SEALContext>(parms, true, sec_level_type::tc128);
  if (!mContext->parameters_set()) {
    throw std::invalid_argument(mContext->parameter_error_message());
  }
  if (ssParams.heReturnModuli < 2 ||
      ssParams.heReturnModuli >
          mContext->first_context_data()->parms().coeff_modulus().size()) {
    throw std::invalid_argument("invalid returned ciphertext modulus count");
  }
  KeyGenerator keygen(*mContext);
  SecretKey secret_key = keygen.secret_key();
  PublicKey public_key;
  keygen.create_public_key(public_key);
  stringstream gkstream;
  keygen.create_galois_keys(std::vector<int>{1, 0}).save(gkstream);
  mGaloisKeyPayload = gkstream.str();

  mPublicKey = public_key;
  mEncryptor = make_unique<Encryptor>(*mContext, public_key);
  mEncryptor->set_secret_key(secret_key);

  mBatchEncoder = make_unique<BatchEncoder>(*mContext);
  mDecryptor = make_unique<Decryptor>(*mContext, secret_key);
};

void SspmtReceiver::initGmw() {
  const u64 keyBitLength = mEqualityBits;
  auto cir = isZeroCircuit(keyBitLength);
  mGmw.setTimer(getTimer());
  mGmw.init(getLayoutSize(), cir, 1, mOTeBatchSize, 1, mPrng.get());
}

Proto SspmtReceiver::setup(Socket &chl) {
  if (mSetupDone) {
    co_return;
  }

  setTimePoint("Receiver::Setup begin");
  profileMark("init");

  {
    stringstream pkstream;
    mPublicKey.save(pkstream);
    auto payload = pkstream.str();
    co_await chl.send(move(payload));
  }

  co_await chl.send(coproto::copy(mGaloisKeyPayload));
  mRowMapSeed = mPrng.get<oc::block>();
  co_await chl.send(coproto::copy(mRowMapSeed));
  cout << "SSPMT_ROWMAP role=recver seed=" << mRowMapSeed << endl;
  profileMark("keys_send");
  initGmw();
  co_await mGmw.generateTriple(chl);
  mSetupDone = true;
  setTimePoint("Receiver::Setup (GMW triples)");
  profileMark("gmw_triples");
}

Proto SspmtReceiver::run(const std::vector<oc::block> &X,
                         oc::BitVector &results, Socket &chl) {
  co_await setup(chl);

  co_await send_encoded_chunks(X, chl);

  // The equality runs over the whole L x H rectangle -- no occupancy is
  // received -- so slot (layer i, bin b) matches iff the Y-item sitting there
  // (if any) is in X; empty slots decode to 0 and never match.
  vector<Ciphertext> decoded_in_he;
  co_await recv_decoded_chunks(decoded_in_he, chl);

  const size_t nInst = getLayoutSize();
  const u64 keyBitLength = mEqualityBits;
  const u64 keyByteLength = oc::divCeil(keyBitLength, 8);

  // This is remaining decryption headroom AFTER masking and flooding. It
  // does not measure the pre-flood computation noise or certify its hiding.
  {
    int minBudget = INT32_MAX, maxBudget = 0;
    const bool crt = mContext->first_context_data()->parms().plain_modulus_is_crt();
    unsigned __int128 maximumPhase = 0, phaseQ = 0;
    for (size_t i = 0; i < mLayerBudget; ++i) {
      int budget;
      if (crt) {
        // Diagnostic-only extension: up to three returned RNS primes whose
        // product fits in the existing 128-bit phase-observation format.
        const auto phasePrimeCount = decoded_in_he[i].coeff_modulus_size();
        if (phasePrimeCount < 2 || phasePrimeCount > 3)
          throw std::logic_error("CRT phase diagnostic supports two or three returned primes");
        uint64_t norm[3] = {}, q[3] = {};
        budget = mDecryptor->invariant_noise_budget_with_phase(decoded_in_he[i], norm, q);
        if (norm[2] != 0 || q[2] != 0 || (q[1] >> 63) != 0)
          throw std::logic_error("CRT phase diagnostic requires Q below 2^127");
        const unsigned __int128 phase = norm[0] + (static_cast<unsigned __int128>(norm[1]) << 64);
        phaseQ = q[0] + (static_cast<unsigned __int128>(q[1]) << 64);
        maximumPhase = std::max(maximumPhase, phase);
      } else budget = mDecryptor->invariant_noise_budget(decoded_in_he[i]);
      minBudget = std::min(minBudget, budget);
      maxBudget = std::max(maxBudget, budget);
    }
    cout << "Return noise budget: " << minBudget << " - " << maxBudget
         << " bits" << endl;
    if (crt) {
      const bool strict = 2 * maximumPhase < phaseQ;
      const long double margin = static_cast<long double>(phaseQ) / (2 * static_cast<long double>(maximumPhase));
      cout << std::setprecision(17) << "CRT_RETURN_PHASE norm_hi=" << uint64_t(maximumPhase >> 64)
           << " norm_lo=" << uint64_t(maximumPhase) << " q_hi=" << uint64_t(phaseQ >> 64)
           << " q_lo=" << uint64_t(phaseQ) << " strict=" << (strict ? "pass" : "fail")
           << " phase_margin_min=" << margin << " fractional_budget_min=" << std::log2(margin)
           << " integer_min_budget=" << minBudget << " ciphertexts=" << mLayerBudget << endl;
      if (!strict) throw std::runtime_error("invalid centered CRT phase");
    }
  }

  oc::Matrix<u8> gmwin(nInst, keyByteLength, oc::AllocType::Uninitialized);
  vector<uint64_t> decodeVec(mNumSlots);
  Plaintext ptxt;
  for (size_t i = 0; i < mLayerBudget; ++i) {
    mDecryptor->decrypt(decoded_in_he[i], ptxt);
    mBatchEncoder->decode(ptxt, decodeVec);
    for (uint32_t bin = 0; bin < mNumSlots; ++bin) {
      auto tmp = util::sub_uint_mod(decodeVec[bin], mIndicatorStr, mModulus);
      memcpy(&gmwin(i * mNumSlots + bin, 0), &tmp, keyByteLength);
    }
  }
  setTimePoint("Receiver::Decrypt");
  profileMark("decrypt");

  mGmw.setInput(0, gmwin);
  co_await mGmw.run(chl);  // triples already generated -> online only

  auto rr = mGmw.getOutputView(0);
  results.resize(nInst);
  std::copy(rr.begin(), rr.end(), results.data());
  setTimePoint("Receiver::Online GMW");
  profileMark("gmw_online");
}

Proto SspmtReceiver::send_encoded_chunks(const std::vector<oc::block> &X,
                                         Socket &chl) {
  do {
    mIndicatorStr = uniformFieldElement(mPrng, mModulus, mPrng.get<uint64_t>());
  } while (mContext->first_context_data()->parms().plain_modulus_is_crt() &&
           (mIndicatorStr % sspmtParams::crtFactors[0] == 0 ||
            mIndicatorStr % sspmtParams::crtFactors[1] == 0));
  vector<uint64_t> val(mN, mIndicatorStr);

  PrimeFieldOkvs okvs;
  // okvs.setTimer(getTimer());
  okvs.init(X.size(), mM, mW, mModulus);

  vector<uint64_t> encoded(mM);

  okvs.setRowMapSeed(mRowMapSeed);
  if (!okvs.encode(X, val, encoded)) throw RTE_LOC;

  vector<uint64_t> encoded_spacing(mM);
  for (uint32_t i = 0; i < encoded.size(); i++) {
    uint32_t block = i / mRowSlots;
    uint32_t col = i % mRowSlots;
    encoded_spacing[i] = encoded[col * mNumBlocks + block];
  }
  encoded = encoded_spacing;

  setTimePoint("Receiver::OKVS Encoding");
  profileMark("okvs_encode");

  vector<uint64_t> plainVec(mNumSlots);
  Plaintext ptxt;
  stringstream ctxtstream;
  const uint64_t sentCtxts = mNumBatch;

  const uint32_t chunkSize = encodedBatchChunk();
  for (uint32_t jBegin = 0; jBegin < mNumBatch; jBegin += chunkSize) {
    const uint32_t jEnd = std::min<uint32_t>(mNumBatch, jBegin + chunkSize);
    ctxtstream.clear();
    ctxtstream.str("");

    for (uint32_t j = jBegin; j < jEnd; ++j) {
      std::copy_n(encoded.data() + size_t(j) * mNumSlots,
                  mNumSlots, plainVec.data());
      mBatchEncoder->encode(plainVec, ptxt);
      mEncryptor->encrypt_symmetric(ptxt).save(ctxtstream);
    }

    auto payload = ctxtstream.str();
    co_await chl.send(move(payload));
  }

  cout << "Receiver sends " << sentCtxts << " Ctxts of OKVS Encoding" << endl;

  setTimePoint("Receiver::Encryption & Send");
  profileMark("input_encrypt_send");
}

Proto SspmtReceiver::recv_decoded_chunks(
    std::vector<seal::Ciphertext> &decoded_in_he, Socket &chl) {
  const uint32_t numLayers = mLayerBudget;
  decoded_in_he.resize(numLayers);
  SEALContext context = *mContext;
  string recvstring;
  stringstream recvstream;

  const uint32_t chunkSize = decodedLayerChunk();
  for (uint32_t layerBegin = 0; layerBegin < numLayers;
       layerBegin += chunkSize) {
    const uint32_t layerEnd =
        std::min<uint32_t>(numLayers, layerBegin + chunkSize);
    co_await chl.recvResize(recvstring);

    recvstream.clear();
    recvstream.str(recvstring);

    for (uint32_t i = layerBegin; i < layerEnd; ++i) {
      decoded_in_he[i].unsafe_load(context, recvstream);
    }
  }

  setTimePoint("Receiver::Recv back and Serialize");
  profileMark("output_recv");
}
}  // namespace rlweOkvs
