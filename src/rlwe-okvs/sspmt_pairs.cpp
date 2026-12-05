#include "rlwe-okvs/sspmt.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

namespace rlweOkvs {
namespace {

void checkPairInput(const std::vector<uint32_t>& bins,
                    const std::vector<uint32_t>& blocks,
                    uint32_t rowSlots, uint32_t spanBlocks) {
  if (bins.size() != blocks.size() || bins.size() > UINT32_MAX ||
      rowSlots == 0 || spanBlocks == 0) {
    throw std::invalid_argument("invalid pair sequencing dimensions");
  }
  for (uint32_t bin : bins) {
    if (bin >= rowSlots) {
      throw std::invalid_argument("pair sequencing bin is outside its row");
    }
  }
}

void resetPairOutput(size_t count, std::vector<uint32_t>& itemToPair,
                     std::vector<uint8_t>& itemToRow,
                     std::vector<uint32_t>& minimum,
                     std::vector<uint32_t>& maximum) {
  itemToPair.assign(count, UINT32_MAX);
  itemToRow.assign(count, UINT8_MAX);
  minimum.clear();
  maximum.clear();
}

// The same log-space binomial tail used by the one-row certificate. The
// caller handles p == 1 separately, avoiding log(0) and 0 * -infinity.
double pairLogBinomUpperTail(uint64_t n, double logP, double logQ,
                             double logFactorialN, uint64_t k, double mean) {
  if (k == 0) return 0.0;
  if (k > n) return -std::numeric_limits<double>::infinity();
  double maxLog = -std::numeric_limits<double>::infinity();
  double sum = 0.0;
  for (uint64_t j = k; j <= n; ++j) {
    const double term =
        logFactorialN - std::lgamma(static_cast<double>(j) + 1.0) -
        std::lgamma(static_cast<double>(n - j) + 1.0) +
        static_cast<double>(j) * logP + static_cast<double>(n - j) * logQ;
    if (term > maxLog) {
      sum = (maxLog == -std::numeric_limits<double>::infinity())
                ? 1.0
                : sum * std::exp(maxLog - term) + 1.0;
      maxLog = term;
    } else {
      sum += std::exp(term - maxLog);
    }
    if (static_cast<double>(j) > mean && term < maxLog - 80.0) break;
  }
  return maxLog + std::log(sum);
}

std::vector<uint64_t> pairHallCaps(uint64_t n, uint32_t rowSlots,
                                    uint64_t range, uint32_t blocks,
                                    uint32_t lambda) {
  const double logEps = -static_cast<double>(lambda) * std::log(2.0) -
                        std::log(static_cast<double>(rowSlots)) -
                        2.0 * std::log(static_cast<double>(blocks));
  const double logFactorialN = std::lgamma(static_cast<double>(n) + 1.0);
  std::vector<uint64_t> caps(blocks);
  uint64_t threshold = 0;
  for (uint64_t g = 1; g <= blocks; ++g) {
    const uint64_t covered = std::min(g, range);
    uint64_t demand;
    if (covered == range) {
      // A short position range can fit entirely in this interval. Its
      // occupancy is at most n deterministically, even when range < blocks.
      demand = n;
    } else {
      const double p = static_cast<double>(covered) / static_cast<double>(range);
      const double logP = std::log(static_cast<double>(covered)) -
                          std::log(static_cast<double>(range));
      const double logQ = std::log1p(-p);
      const double mean = static_cast<double>(n) * p;
      while (threshold <= n &&
             pairLogBinomUpperTail(n, logP, logQ, logFactorialN, threshold,
                                   mean) > logEps) {
        ++threshold;
      }
      demand = std::min(threshold, n);
    }
    // Two items of each bin fit in one pair. Keep the one-window rounding
    // margin of the public uniform-density Hall certificate.
    caps[g - 1] = demand / 2 + demand % 2 + 1;
  }
  return caps;
}

uint64_t pairBudgetForSpan(const std::vector<uint64_t>& caps,
                           uint32_t blocks, uint32_t span) {
  const uint64_t totalStarts = uint64_t(blocks) + span - 1;
  uint64_t budget = 0;
  for (uint64_t g = 1; g <= blocks; ++g) {
    if (caps[g - 1] > std::numeric_limits<uint64_t>::max() / totalStarts) {
      throw std::overflow_error("pair budget numerator overflow");
    }
    const uint64_t numerator = caps[g - 1] * totalStarts;
    const uint64_t denominator = g + span - 1;
    const uint64_t candidate = numerator / denominator +
                               (numerator % denominator != 0);
    budget = std::max(budget, candidate);
  }
  return budget;
}

struct IntervalTerm {
  uint32_t count;
  long double probability, logProbability, logComplement, logMultiplicity;
};

std::vector<IntervalTerm> intervalTerms(const sspmtParams& params,
                                      uint64_t queries, uint64_t length,
                                      uint32_t span, uint32_t capacity) {
  if ((capacity != 1 && capacity != 2) || params.heNumSlots < 2 ||
      params.heNumSlots % 2 != 0 || length == 0 ||
      length % params.heNumSlots != 0 || params.bandWidth == 0 ||
      params.bandWidth > length || span == 0) {
    throw std::invalid_argument("invalid geometry for the interval budget");
  }
  const uint32_t columns = params.heNumSlots / capacity;
  const uint64_t blocks = length / columns;
  if (blocks > UINT32_MAX || queries > UINT32_MAX) {
    throw std::overflow_error("interval budget dimensions exceed uint32");
  }
  span = std::min<uint64_t>(span, blocks);
  const uint64_t range = length - params.bandWidth + 1;
  const uint64_t maximumCount = std::min<uint64_t>(queries, (blocks + span - 1) / span);
  std::vector<IntervalTerm> terms;
  terms.reserve(maximumCount);
  for (uint64_t k = 1; k <= maximumCount; ++k) {
    const uint64_t covered = blocks - (k - 1) * (span - 1);
    const long double p = std::min<long double>(1.0L,
        static_cast<long double>(covered) / range);
    // The expanded intervals have positive lengths summing to covered,
    // giving choose(covered-1,k-1) families and columns^k slot choices.
    const long double logMultiplicity =
        std::lgamma(static_cast<long double>(covered)) -
        std::lgamma(static_cast<long double>(k)) -
        std::lgamma(static_cast<long double>(covered - k + 1)) +
        k * std::log(static_cast<long double>(columns));
    terms.push_back({static_cast<uint32_t>(k), p, std::log(p),
                     p == 1.0L ? 0.0L : std::log1p(-p), logMultiplicity});
  }
  return terms;
}

long double intervalLogTail(uint64_t n, uint64_t threshold,
                            const IntervalTerm& term, long double logFactorial) {
  if (threshold > n) return -std::numeric_limits<long double>::infinity();
  if (threshold == 0 || term.probability == 1.0L) return 0.0L;
  long double current = logFactorial -
      std::lgamma(static_cast<long double>(threshold) + 1.0L) -
      std::lgamma(static_cast<long double>(n - threshold) + 1.0L) +
      threshold * term.logProbability + (n - threshold) * term.logComplement;
  long double maximum = current, sum = 1.0L;
  for (uint64_t j = threshold; j < n; ++j) {
    // Adjacent binomial PMF ratio, with long-double log-space accumulation.
    current += std::log(static_cast<long double>(n - j)) -
               std::log(static_cast<long double>(j + 1)) +
               term.logProbability - term.logComplement;
    if (current > maximum) {
      sum = sum * std::exp(maximum - current) + 1.0L;
      maximum = current;
    } else {
      sum += std::exp(current - maximum);
    }
    if (j + 1 > n * term.probability && current < maximum - 100.0L) break;
  }
  return std::min(0.0L, maximum + std::log(sum));
}

long double intervalLogBound(uint64_t n, uint32_t budget, uint32_t capacity,
                             const std::vector<IntervalTerm>& terms,
                             long double logFactorial) {
  long double result = -std::numeric_limits<long double>::infinity();
  for (const auto& term : terms) {
    // If sum_i ceil(Z_i/capacity) >= budget+1, the total count is at least
    // both budget+1 and capacity*(budget+1)-(capacity-1)*k. The first lower
    // bound is necessary when k is large relative to a small query count.
    const int64_t roundedThreshold = int64_t(capacity) * (int64_t(budget) + 1) -
                                     int64_t(capacity - 1) * term.count;
    const uint64_t threshold = static_cast<uint64_t>(std::max<int64_t>(
        int64_t(budget) + 1, roundedThreshold));
    const long double value = term.logMultiplicity +
        intervalLogTail(n, threshold, term, logFactorial);
    if (value == -std::numeric_limits<long double>::infinity()) continue;
    if (result == -std::numeric_limits<long double>::infinity()) result = value;
    else {
      const long double maximum = std::max(result, value);
      result = maximum + std::log1p(std::exp(std::min(result, value) - maximum));
    }
  }
  return result;
}

}  // namespace

uint32_t SspmtSender::sequencePairs(
    const std::vector<uint32_t>& itemBin,
    const std::vector<uint32_t>& itemBlock, uint32_t rowSlots,
    uint32_t spanBlocks, std::vector<uint32_t>& itemToPair,
    std::vector<uint8_t>& itemToRow, std::vector<uint32_t>& pairMinBlock,
    std::vector<uint32_t>& pairMaxBlock) {
  checkPairInput(itemBin, itemBlock, rowSlots, spanBlocks);
  resetPairOutput(itemBin.size(), itemToPair, itemToRow, pairMinBlock,
                  pairMaxBlock);
  if (itemBin.empty()) return 0;
  const uint32_t last = *std::max_element(itemBlock.begin(), itemBlock.end());
  if (last == UINT32_MAX) {
    throw std::overflow_error("pair sequencing block count overflow");
  }
  std::vector<std::vector<uint32_t>> items(size_t(last) + 1);
  for (size_t i = 0; i < itemBin.size(); ++i) {
    items[itemBlock[i]].push_back(static_cast<uint32_t>(i));
  }
  // Assign each tau's block-sorted queries to GLOBAL alternating lanes.
  // Parity never resets at an expired window. With a fixed (row,tau) label,
  // earlier windows are full or expired, so one forward cursor implements
  // the first-fit rule without an occupancy table per output.
  std::vector<uint32_t> cursor(size_t(rowSlots) * 2, 0);
  std::vector<uint8_t> nextRow(rowSlots, 0);
  uint32_t firstActive = 0;
  for (uint32_t block = 0; block <= last; ++block) {
    while (firstActive < pairMinBlock.size() &&
           uint64_t(pairMinBlock[firstActive]) + spanBlocks <= block) {
      ++firstActive;
    }
    for (uint32_t item : items[block]) {
      const uint32_t bin = itemBin[item];
      const uint8_t row = nextRow[bin];
      nextRow[bin] ^= 1;
      uint32_t& pair = cursor[size_t(row) * rowSlots + bin];
      pair = std::max(pair, firstActive);
      if (pair == pairMinBlock.size()) {
        pairMinBlock.push_back(block);
        pairMaxBlock.push_back(block);
      }
      itemToPair[item] = pair;
      itemToRow[item] = row;
      pairMaxBlock[pair] = block;
      ++pair;
    }
  }
  return static_cast<uint32_t>(pairMinBlock.size());
}

uint32_t SspmtSender::sequencePairsShift(
    const std::vector<uint32_t>& itemBin,
    const std::vector<uint32_t>& itemBlock, uint32_t rowSlots,
    uint32_t spanBlocks, uint32_t maxShift, std::vector<uint32_t>& itemToPair,
    std::vector<uint8_t>& itemToRow, std::vector<uint8_t>& itemToShift,
    std::vector<uint32_t>& pairMinBlock,
    std::vector<uint32_t>& pairMaxBlock) {
  checkPairInput(itemBin, itemBlock, rowSlots, spanBlocks);
  if (maxShift >= rowSlots || maxShift > 255) {
    throw std::invalid_argument("invalid column shift");
  }
  resetPairOutput(itemBin.size(), itemToPair, itemToRow, pairMinBlock,
                  pairMaxBlock);
  itemToShift.assign(itemBin.size(), 0);
  if (itemBin.empty()) return 0;
  const uint32_t last = *std::max_element(itemBlock.begin(), itemBlock.end());
  std::vector<std::vector<uint32_t>> items(size_t(last) + 1);
  for (size_t i = 0; i < itemBin.size(); ++i) {
    items[itemBlock[i]].push_back(static_cast<uint32_t>(i));
  }
  // cursor[row * rowSlots + col]: first pair this lane has not used yet.
  std::vector<uint32_t> cursor(size_t(rowSlots) * 2, 0);
  uint32_t firstActive = 0;
  for (uint32_t block = 0; block <= last; ++block) {
    while (firstActive < pairMinBlock.size() &&
           uint64_t(pairMinBlock[firstActive]) + spanBlocks <= block) {
      ++firstActive;
    }
    for (uint32_t item : items[block]) {
      const uint32_t bin = itemBin[item];
      uint32_t bestPair = UINT32_MAX, bestLane = 0, bestShift = 0;
      uint8_t bestRow = 0;
      for (uint32_t d = 0; d <= maxShift; ++d) {
        const uint32_t col = (bin + rowSlots - d) % rowSlots;
        for (uint8_t row = 0; row < 2; ++row) {
          const uint32_t lane = uint32_t(row) * rowSlots + col;
          const uint32_t pair = std::max(cursor[lane], firstActive);
          if (pair < bestPair) {
            bestPair = pair; bestLane = lane; bestShift = d; bestRow = row;
          }
        }
      }
      if (bestPair == pairMinBlock.size()) {
        pairMinBlock.push_back(block);
        pairMaxBlock.push_back(block);
      }
      itemToPair[item] = bestPair;
      itemToRow[item] = bestRow;
      itemToShift[item] = static_cast<uint8_t>(bestShift);
      pairMaxBlock[bestPair] = block;
      cursor[bestLane] = bestPair + 1;
    }
  }
  return static_cast<uint32_t>(pairMinBlock.size());
}

uint32_t SspmtSender::sequencePairsOptimal(
    const std::vector<uint32_t>& itemBin,
    const std::vector<uint32_t>& itemBlock, uint32_t rowSlots,
    uint32_t numBlocks, uint32_t spanBlocks,
    std::vector<uint32_t>& itemToPair, std::vector<uint8_t>& itemToRow,
    std::vector<uint32_t>& pairMinBlock, std::vector<uint32_t>& pairMaxBlock) {
  checkPairInput(itemBin, itemBlock, rowSlots, spanBlocks);
  if (numBlocks == 0) {
    throw std::invalid_argument("pair sequencing requires nonzero block count");
  }
  for (uint32_t block : itemBlock) {
    if (block >= numBlocks) {
      throw std::invalid_argument("pair sequencing block is out of range");
    }
  }
  resetPairOutput(itemBin.size(), itemToPair, itemToRow, pairMinBlock,
                  pairMaxBlock);
  if (itemBin.empty()) return 0;
  const uint32_t span = std::min(spanBlocks, numBlocks);
  if (uint64_t(numBlocks) * rowSlots >
      std::numeric_limits<size_t>::max() / sizeof(uint32_t)) {
    throw std::overflow_error("optimal pair sequencing table overflow");
  }
  std::vector<std::vector<uint32_t>> items(numBlocks);
  for (size_t i = 0; i < itemBin.size(); ++i) {
    items[itemBlock[i]].push_back(static_cast<uint32_t>(i));
  }

  // Preserve the same global lane labels in the optimal fallback. Every
  // block interval contains a consecutive subsequence of each tau's ranks;
  // its maximum fixed-lane demand is therefore ceil(max_tau Q_tau / 2).
  std::vector<uint32_t> labels(itemBin.size());
  std::vector<uint8_t> nextRow(rowSlots, 0);
  for (uint32_t block = 0; block < numBlocks; ++block) {
    for (uint32_t item : items[block]) {
      const uint32_t bin = itemBin[item];
      itemToRow[item] = nextRow[bin];
      labels[item] = uint32_t(nextRow[bin]) * rowSlots + bin;
      nextRow[bin] ^= 1;
    }
  }
  return sequenceLayersOptimal(labels, itemBlock, rowSlots * 2,
      numBlocks, span, itemToPair, pairMinBlock, pairMaxBlock);
}

long double sspmtParams::twoTierOverflowLogBound(u64 queryCount,
                                                 u64 okvsLength, u32 spanBlocks,
                                                 u32 mainLayerCount,
                                                 u32 overflowLayerCount,
                                                 u32 shift) const {
  const uint64_t H = heNumSlots / 2;
  if (!H || okvsLength % H || bandWidth == 0 || bandWidth > okvsLength ||
      !mainLayerCount || !overflowLayerCount || shift + 1 >= H) {
    throw std::invalid_argument("invalid two-tier geometry");
  }
  const uint32_t b = static_cast<uint32_t>(okvsLength / H);
  const uint32_t z = std::min(spanBlocks, b);
  const long double rate = static_cast<long double>(queryCount) /
                           static_cast<long double>(okvsLength - bandWidth + 1);
  constexpr uint32_t maxArrivals = 48, maxOverflow = 320;
  std::vector<long double> arrive(maxArrivals);
  long double arriveTail = 1.0L;  // upper bound on Pr(count >= maxArrivals)
  {
    long double term = std::exp(-rate), sum = 0.0L;
    for (uint32_t a = 0; a < maxArrivals; ++a) {
      arrive[a] = term;
      sum += term;
      term *= rate / (a + 1);
    }
    // Geometric domination of the remaining Poisson terms.
    arriveTail = term / (1.0L - rate / (maxArrivals + 1));
    (void)sum;
  }
  // Window j covers blocks [start_j, start_j + z) with
  // start_j = floor(j (b + z - 1) / Lm) - (z - 1).
  std::vector<uint32_t> opens(b, 0), closes(b + z + 1, 0);
  uint32_t maxActive = 0;
  for (uint32_t j = 0; j < mainLayerCount; ++j) {
    const int64_t start =
        int64_t(uint64_t(j) * (b + z - 1) / mainLayerCount) - int64_t(z - 1);
    ++opens[start < 0 ? 0 : start];
    ++closes[start + z];
  }
  {
    uint32_t active = 0;
    for (uint32_t y = 0; y < b; ++y) {
      active += opens[y];
      active -= closes[y];
      maxActive = std::max(maxActive, active);
    }
  }
  const uint32_t states = 2 * maxActive + 1;
  // P[u][o]: u used slots among the active windows, o overflow so far.
  std::vector<long double> P(size_t(states) * maxOverflow, 0.0L), Q;
  P[0] = 1.0L;
  long double dropped = 0.0L;
  uint32_t active = 0;
  for (uint32_t y = 0; y < b; ++y) {
    for (uint32_t e = 0; e < closes[y]; ++e) {
      // The earliest window closes: its (at most two) used slots leave.
      Q.assign(P.size(), 0.0L);
      for (uint32_t u = 0; u < states; ++u) {
        const uint32_t nu = u >= 2 ? u - 2 : 0;
        for (uint32_t o = 0; o < maxOverflow; ++o) {
          Q[size_t(nu) * maxOverflow + o] += P[size_t(u) * maxOverflow + o];
        }
      }
      P.swap(Q);
      --active;
    }
    active += opens[y];
    const uint32_t cap = 2 * active;
    Q.assign(P.size(), 0.0L);
    for (uint32_t u = 0; u <= cap; ++u) {
      const long double* row = &P[size_t(u) * maxOverflow];
      long double mass = 0.0L;
      for (uint32_t o = 0; o < maxOverflow; ++o) mass += row[o];
      if (mass == 0.0L) continue;
      dropped += arriveTail * mass;
      for (uint32_t a = 0; a < maxArrivals; ++a) {
        const uint32_t nu = std::min(u + a, cap);
        const uint32_t over = u + a - nu;
        long double* out = &Q[size_t(nu) * maxOverflow];
        for (uint32_t o = 0; o < maxOverflow; ++o) {
          if (o + over < maxOverflow) out[o + over] += arrive[a] * row[o];
          else dropped += arrive[a] * row[o];
        }
      }
    }
    P.swap(Q);
  }
  std::vector<long double> pmf(maxOverflow, 0.0L);
  for (uint32_t u = 0; u < states; ++u) {
    for (uint32_t o = 0; o < maxOverflow; ++o) {
      pmf[o] += P[size_t(u) * maxOverflow + o];
    }
  }
  // log E[exp(theta O')] on a grid; a truncated column counts as O' = 0.
  constexpr uint32_t grid = 240;
  std::vector<long double> theta(grid), logMgf(grid);
  for (uint32_t i = 0; i < grid; ++i) {
    theta[i] = 0.01L * (i + 1);
    long double sum = dropped;
    for (uint32_t o = 0; o < maxOverflow; ++o) {
      sum += pmf[o] * std::exp(theta[i] * o);
    }
    logMgf[i] = std::log(sum);
  }
  const auto chernoff = [&](uint64_t columns, uint64_t limit) {
    long double best = 0.0L;  // probabilities are clipped at one
    for (uint32_t i = 0; i < grid; ++i) {
      best = std::min(best, columns * logMgf[i] - theta[i] * (limit + 1));
    }
    return std::exp(best);
  };
  const uint64_t capacity = 2ULL * overflowLayerCount;
  long double arcs = 0.0L;
  for (uint64_t k = 1; k + shift <= H; ++k) {
    arcs += chernoff(k, capacity * (k + shift));
  }
  const long double total =
      H * arcs + chernoff(H, capacity * H) + H * dropped;
  return std::log(2.0L * total);
}

u32 sspmtParams::resolveOutputBudget(u64 queryCount, u64 okvsLength,
                                    u32 spanBlocks) const {
  if (!layerBudget && twoTierActive(queryCount)) {
    return mainLayers + overflowLayers;
  }
  return useIntervalPairBudget
      ? resolveIntervalBudget(queryCount, okvsLength, spanBlocks, 2)
      : resolvePairBudget(queryCount, okvsLength, spanBlocks);
}

u32 sspmtParams::resolveSpanBlocks(u64 n) const {
  if (span_blocks) return span_blocks;
  if (n == 0) return 1;
  if (heNumSlots < 2 || heNumSlots % 2 != 0) {
    throw std::invalid_argument("invalid row geometry for span selection");
  }
  const uint64_t m = roundUpTo(bandExpansion * n, heNumSlots);
  if (m == 0 || bandWidth == 0 || bandWidth > m) {
    throw std::invalid_argument("invalid OKVS geometry for span selection");
  }
  const uint32_t rowSlots = heNumSlots / 2;
  const uint64_t blockCount = m / rowSlots;
  if (blockCount > UINT32_MAX || n > UINT32_MAX) {
    throw std::overflow_error("span selection dimensions exceed uint32");
  }
  const uint32_t blocks = static_cast<uint32_t>(blockCount);
  const auto caps = pairHallCaps(n, rowSlots, m - bandWidth + 1,
                                  blocks, layerBudgetLambda);
  const double floor = static_cast<double>(caps.back());
  std::vector<double> objective(blocks);
  double best = std::numeric_limits<double>::max();
  for (uint32_t span = 1; span <= blocks; ++span) {
    objective[span - 1] =
        static_cast<double>(pairBudgetForSpan(caps, blocks, span)) / floor +
        spanCostRatio * span;
    best = std::min(best, objective[span - 1]);
  }
  // This is the baseline's public cost heuristic evaluated on the actual
  // H-column, capacity-two geometry. It never inspects the input-dependent
  // layout. The coefficients are retained rather than fitted to this run.
  uint32_t selected = 1;
  for (uint32_t span = 1; span <= blocks; ++span) {
    if (objective[span - 1] <= best * (1.0 + spanTimeSlack)) selected = span;
  }
  return selected;
}

u32 sspmtParams::resolvePairBudget(u64 queryCount, u64 okvsLength,
                                  u32 spanBlocks) const {
  if (heNumSlots < 2 || heNumSlots % 2 != 0 || okvsLength == 0 ||
      okvsLength % heNumSlots != 0 || bandWidth == 0 ||
      bandWidth > okvsLength || spanBlocks == 0) {
    throw std::invalid_argument("invalid geometry for the public pair budget");
  }
  const uint32_t rowSlots = heNumSlots / 2;
  const uint64_t blockCount = okvsLength / rowSlots;
  if (blockCount > UINT32_MAX || queryCount > UINT32_MAX) {
    throw std::overflow_error("public pair budget dimensions exceed uint32");
  }
  if (layerBudget) return layerBudget;
  if (queryCount == 0) return 0;
  const uint32_t blocks = static_cast<uint32_t>(blockCount);
  const uint32_t span = std::min(spanBlocks, blocks);
  const uint64_t range = okvsLength - bandWidth + 1;
  const auto caps = pairHallCaps(queryCount, rowSlots, range, blocks,
                                  layerBudgetLambda);
  const uint64_t budget = pairBudgetForSpan(caps, blocks, span);
  if (budget > UINT32_MAX) {
    throw std::overflow_error("public pair budget exceeds uint32");
  }
  return static_cast<uint32_t>(budget);
}

u32 sspmtParams::resolveIntervalBudget(u64 queryCount, u64 okvsLength,
                                      u32 spanBlocks, u32 capacity) const {
  const auto terms = intervalTerms(*this, queryCount, okvsLength, spanBlocks,
                                    capacity);
  if (layerBudget) return layerBudget;
  if (queryCount == 0) return 0;
  const long double logFactorial = std::lgamma(static_cast<long double>(queryCount) + 1.0L);
  const long double target = -static_cast<long double>(layerBudgetLambda) * std::log(2.0L);
  uint32_t lo = static_cast<uint32_t>((queryCount + heNumSlots - 1) / heNumSlots);
  uint32_t hi = static_cast<uint32_t>(queryCount);
  while (lo < hi) {
    const uint32_t mid = lo + (hi - lo) / 2;
    if (intervalLogBound(queryCount, mid, capacity, terms, logFactorial) <= target)
      hi = mid;
    else lo = mid + 1;
  }
  return lo;
}

long double sspmtParams::intervalOverflowLogBound(
    u64 queryCount, u64 okvsLength, u32 spanBlocks, u32 budget,
    u32 capacity) const {
  const auto terms = intervalTerms(*this, queryCount, okvsLength, spanBlocks,
                                    capacity);
  return intervalLogBound(queryCount, budget, capacity, terms,
      std::lgamma(static_cast<long double>(queryCount) + 1.0L));
}

}  // namespace rlweOkvs
