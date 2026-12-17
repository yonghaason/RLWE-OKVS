#include "Dense_tests.h"

#include "rlwe-okvs/sspmt.h"
#include "rlwe-okvs/okvs.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <functional>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <vector>

namespace {

void requireDense(bool condition, const char* message) {
  if (!condition) throw std::runtime_error(message);
}

void checkSessionRowMap() {
  using rlweOkvs::PrimeFieldOkvs;
  uint32_t start = UINT32_MAX;
  requireDense(!PrimeFieldOkvs::reduceStartCandidate(0, 10, start) &&
                   !PrimeFieldOkvs::reduceStartCandidate(5, 10, start),
               "row-map rejection failed below 2^64 mod range");
  requireDense(PrimeFieldOkvs::reduceStartCandidate(6, 10, start) && start == 6,
               "row-map threshold endpoint was rejected");
  requireDense(PrimeFieldOkvs::reduceStartCandidate(UINT64_MAX, 10, start) && start == 5,
               "row-map uint64 endpoint reduction is wrong");
  requireDense(PrimeFieldOkvs::reduceStartCandidate(0, 1, start) && start == 0,
               "singleton row-map domain is wrong");
  // Independent known-answer vector: AES-128 with the zero key maps the zero
  // block to 66e94bd4ef8a2c3b..., whose low 64 bits reduce to this start.
  requireDense(PrimeFieldOkvs::sessionStart(oc::ZeroBlock, oc::ZeroBlock, 1785813) == 599776,
               "session row-map disagrees with the independent AES vector");
  uint32_t changed = 0;
  for (uint64_t i = 0; i < 256; ++i) {
    const auto key = oc::block(0x13528fc, i);
    const auto first = PrimeFieldOkvs::sessionStart(key, oc::ZeroBlock, 997);
    const auto repeat = PrimeFieldOkvs::sessionStart(key, oc::ZeroBlock, 997);
    const auto fresh = PrimeFieldOkvs::sessionStart(key, oc::OneBlock, 997);
    requireDense(first < 997 && fresh < 997 && first == repeat,
                 "session map lost its range or deterministic key consistency");
    changed += first != fresh;
  }
  requireDense(changed > 240, "session seed does not change row-map positions");
  // Opting into the row map must preserve the upstream band coefficients.
  rlweOkvs::sspmtParams params;
  params.initialize(1 << 20);
  PrimeFieldOkvs legacy, session;
  legacy.init(4, 128, 8, params.resolvePlainModulus());
  session.init(4, 128, 8, params.resolvePlainModulus());
  session.setRowMapSeed(oc::block(9, 12));
  std::vector<oc::block> keys{oc::block(1, 1), oc::block(2, 3), oc::block(4, 5), oc::block(6, 7)};
  std::vector<uint64_t> legacyBands(32), sessionBands(32);
  std::vector<uint32_t> legacyStarts(4), sessionStarts(4);
  legacy.generate_band(keys, legacyBands, legacyStarts, oc::ZeroBlock);
  session.generate_band(keys, sessionBands, sessionStarts, oc::ZeroBlock);
  requireDense(legacyBands == sessionBands, "row-map change altered band coefficients");
}

long double smallChoose(uint32_t n, uint32_t k) {
  if (k > n) return 0;
  long double result = 1;
  for (uint32_t i = 1; i <= k; ++i) result *= static_cast<long double>(n - i + 1) / i;
  return result;
}

// Small-parameter probability oracle using ordinary binomial coefficients
// and powers, independently of the production log-space PMF recurrence.
long double directIntervalBound(uint32_t n, uint32_t degree, uint32_t length,
                                uint32_t width, uint32_t span,
                                uint32_t limit, uint32_t capacity) {
  const uint32_t columns = degree / capacity, blocks = length / columns;
  span = std::min(span, blocks);
  const uint32_t range = length - width + 1;
  long double total = 0;
  for (uint32_t k = 1; k <= std::min(n, (blocks + span - 1) / span); ++k) {
    const uint32_t covered = blocks - (k - 1) * (span - 1);
    const long double p = std::min(1.0L, static_cast<long double>(covered) / range);
    const int64_t minimum = std::max<int64_t>(limit + 1,
        int64_t(capacity) * (limit + 1) - int64_t(capacity - 1) * k);
    long double tail = 0;
    for (uint32_t hits = 0; hits <= n; ++hits) {
      if (hits < minimum) continue;
      tail += smallChoose(n, hits) * std::pow(p, hits) * std::pow(1 - p, n - hits);
    }
    total += smallChoose(covered - 1, k - 1) * std::pow(static_cast<long double>(columns), k) * tail;
  }
  return total;
}

void checkIntervalBudgets(bool verbose) {
  rlweOkvs::sspmtParams params;
  params.heNumSlots = 4;
  params.layerBudgetLambda = 4;
  for (const uint32_t capacity : {1U, 2U}) {
    for (const uint32_t width : {1U, 15U, 16U}) {
      params.bandWidth = width;
      for (const uint32_t span : {1U, 3U, 20U}) {
        for (const uint32_t n : {0U, 1U, 6U}) {
          uint32_t expectedBudget = n;
          for (uint32_t limit = 0; limit <= n; ++limit) {
            const auto expected = directIntervalBound(n, 4, 16, width, span, limit, capacity);
            const auto observed = std::exp(params.intervalOverflowLogBound(n, 16, span, limit, capacity));
            requireDense(std::abs(observed - expected) <= 1e-11L * std::max(1.0L, expected),
                         "interval log-bound disagrees with direct probability sum");
            if (expected <= std::ldexp(1.0L, -4)) {
              expectedBudget = std::min(expectedBudget, limit);
            }
          }
          requireDense(params.resolveIntervalBudget(n, 16, span, capacity) == expectedBudget,
                       "interval budget is not the minimum meeting the target");
        }
      }
    }
  }
  // Reference values independently checked with an 80-digit binomial oracle.
  params.initialize(1 << 20);
  params.heNumSlots = 8192;
  params.layerBudgetLambda = 40;
  for (const uint32_t span : {62U, 40U, 45U, 50U, 55U, 60U, 65U,
                              70U, 75U, 80U, 85U, 90U, 95U, 100U}) {
    const auto literal = params.resolveIntervalBudget(1 << 20, 1785856, span, 1);
    const auto paired = params.resolveIntervalBudget(1 << 20, 1785856, span, 2);
    requireDense(literal == 231,
                 "one-row budget differs from high-precision reference");
    requireDense(paired == ((span == 40 || span == 45) ? 199U : 198U),
                 "paired interval certificate differs from high-precision reference");
    if (verbose) {
      params.span_blocks = span;
      std::cout << "LPRIME_BUDGET zeta=" << span
                << " integrated=" << params.resolvePairBudget(1 << 20, 1785856, span)
                << " paper_n=" << params.resolveLayerBudget(1 << 20)
                << " tight_n=" << literal << " tight_pair=" << paired
                << " tight_n_log2_bound=" << params.intervalOverflowLogBound(
                       1 << 20, 1785856, span, literal, 1) / std::log(2.0L)
                << std::endl;
    }
  }
  params.heNumSlots = 8;
  params.bandWidth = 24;
  requireDense(params.resolveIntervalBudget(17, 24, 6, 1) == 17 &&
                   params.resolveIntervalBudget(17, 24, 6, 2) == 9,
               "deterministic position range has wrong interval budget");
  params.layerBudget = 7;
  requireDense(params.resolveIntervalBudget(17, 24, 6, 2) == 7,
               "explicit interval budget was not preserved");
  params.layerBudget = 0;
  for (const uint32_t capacity : {0U, 3U}) {
    bool rejected = false;
    try { params.resolveIntervalBudget(17, 24, 6, capacity); }
    catch (const std::invalid_argument&) { rejected = true; }
    requireDense(rejected, "interval budget accepted unsupported capacity");
  }
}

struct PairLayout {
  std::vector<uint32_t> pair, minimum, maximum;
  std::vector<uint8_t> row;
};

PairLayout makePairLayout(const std::vector<uint32_t>& bins,
                         const std::vector<uint32_t>& blocks,
                         uint32_t slots, uint32_t numBlocks,
                         uint32_t span, bool optimal) {
  PairLayout result;
  const uint32_t count = optimal
      ? rlweOkvs::SspmtSender::sequencePairsOptimal(
            bins, blocks, slots, numBlocks, span, result.pair, result.row,
            result.minimum, result.maximum)
      : rlweOkvs::SspmtSender::sequencePairs(
            bins, blocks, slots, span, result.pair, result.row,
            result.minimum, result.maximum);
  requireDense(count == result.minimum.size(), "pair count is inconsistent");
  return result;
}

// The supplied comparison program's full occupancy-table first fit. Keep
// this slow reference independent of the production per-bin cursor shortcut.
PairLayout scanPairLayout(const std::vector<uint32_t>& bins,
                         const std::vector<uint32_t>& blocks,
                         uint32_t slots, uint32_t numBlocks, uint32_t span) {
  PairLayout result;
  result.pair.resize(bins.size());
  result.row.resize(bins.size());
  std::vector<std::vector<uint8_t>> occupancy;
  std::vector<uint8_t> nextRow(slots, 0);
  for (uint32_t block = 0; block < numBlocks; ++block) {
    for (size_t item = 0; item < bins.size(); ++item) {
      if (blocks[item] != block) continue;
      const uint8_t row = nextRow[bins[item]];
      nextRow[bins[item]] ^= 1;
      const uint32_t label = uint32_t(row) * slots + bins[item];
      size_t pair = 0;
      while (pair < occupancy.size() &&
             (uint64_t(result.minimum[pair]) + span <= block ||
              occupancy[pair][label] != 0)) ++pair;
      if (pair == occupancy.size()) {
        occupancy.emplace_back(2 * slots, 0);
        result.minimum.push_back(block);
        result.maximum.push_back(block);
      }
      result.pair[item] = static_cast<uint32_t>(pair);
      result.row[item] = row;
      occupancy[pair][label] = 1;
      result.maximum[pair] = block;
    }
  }
  return result;
}

void validatePairLayout(const PairLayout& layout,
                        const std::vector<uint32_t>& bins,
                        const std::vector<uint32_t>& blocks,
                        uint32_t slots, uint32_t span) {
  requireDense(layout.pair.size() == bins.size() &&
                   layout.row.size() == bins.size() &&
                   layout.minimum.size() == layout.maximum.size(),
               "missing pair assignment");
  const size_t pairs = layout.minimum.size();
  std::vector<uint8_t> occupied(pairs * 2 * slots, 0);
  std::vector<uint32_t> minimum(pairs, UINT32_MAX), maximum(pairs, 0);
  for (size_t i = 0; i < bins.size(); ++i) {
    const uint32_t pair = layout.pair[i];
    requireDense(pair < pairs && layout.row[i] < 2 && bins[i] < slots,
                 "pair assignment is outside the physical layout");
    const size_t physical = size_t(pair) * 2 * slots +
                            size_t(layout.row[i]) * slots + bins[i];
    requireDense(occupied[physical]++ == 0, "duplicate physical output slot");
    minimum[pair] = std::min(minimum[pair], blocks[i]);
    maximum[pair] = std::max(maximum[pair], blocks[i]);
  }
  for (size_t pair = 0; pair < pairs; ++pair) {
    requireDense(minimum[pair] == layout.minimum[pair] &&
                     maximum[pair] == layout.maximum[pair],
                 "pair extrema do not describe its assigned items");
    requireDense(uint64_t(maximum[pair]) - minimum[pair] + 1 <= span,
                 "pair exceeds its shared block window");
  }
}

// Independent interval packing lower bound. An interval with k occurrences
// of one bin needs ceil(k/2) pairs, and intervals separated by span blocks
// cannot use the same pair. This intentionally does not construct windows.
uint32_t intervalPairLowerBound(const std::vector<uint32_t>& bins,
                                const std::vector<uint32_t>& blocks,
                                uint32_t slots, uint32_t numBlocks,
                                uint32_t span) {
  if (bins.empty()) return 0;
  std::vector<uint32_t> dp(numBlocks, 0);
  for (uint32_t y = 0; y < numBlocks; ++y) {
    dp[y] = y ? dp[y - 1] : 0;
    for (uint32_t x = 0; x <= y; ++x) {
      std::vector<uint32_t> count(slots, 0);
      for (size_t i = 0; i < bins.size(); ++i) {
        if (x <= blocks[i] && blocks[i] <= y) ++count[bins[i]];
      }
      const uint32_t peak = *std::max_element(count.begin(), count.end());
      const uint32_t need = peak / 2 + peak % 2;
      dp[y] = std::max(dp[y], need + (x >= span ? dp[x - span] : 0));
    }
  }
  return dp.back();
}

// Independent tiny-instance oracle: enumerate set partitions directly, with
// no interval demands, greedy window anchors or assumptions about block order.
uint32_t exhaustivePairMinimum(const std::vector<uint32_t>& bins,
                               const std::vector<uint32_t>& blocks,
                               uint32_t slots, uint32_t span) {
  struct Group {
    uint32_t minimum, maximum;
    std::vector<uint8_t> occupancy;
  };
  uint32_t best = static_cast<uint32_t>(bins.size());
  std::vector<Group> groups;
  const std::function<void(size_t)> visit = [&](size_t item) {
    if (item == bins.size()) {
      best = std::min(best, static_cast<uint32_t>(groups.size()));
      return;
    }
    if (groups.size() >= best) return;
    for (size_t g = 0; g < groups.size(); ++g) {
      const auto oldMinimum = groups[g].minimum;
      const auto oldMaximum = groups[g].maximum;
      const auto minimum = std::min(oldMinimum, blocks[item]);
      const auto maximum = std::max(oldMaximum, blocks[item]);
      if (groups[g].occupancy[bins[item]] == 2 ||
          uint64_t(maximum) - minimum + 1 > span) continue;
      ++groups[g].occupancy[bins[item]];
      groups[g].minimum = minimum;
      groups[g].maximum = maximum;
      visit(item + 1);
      --groups[g].occupancy[bins[item]];
      groups[g].minimum = oldMinimum;
      groups[g].maximum = oldMaximum;
    }
    Group added{blocks[item], blocks[item], std::vector<uint8_t>(slots, 0)};
    added.occupancy[bins[item]] = 1;
    groups.push_back(std::move(added));
    visit(item + 1);
    groups.pop_back();
  };
  visit(0);
  return best;
}

template <typename F>
void requirePairException(F&& function, const char* message) {
  bool rejected = false;
  try {
    function();
  } catch (const std::invalid_argument&) {
    rejected = true;
  } catch (const std::overflow_error&) {
    rejected = true;
  }
  requireDense(rejected, message);
}

}  // namespace

void dense_sequencing_test(const oc::CLP& cmd) {
  using rlweOkvs::sspmtParams;
  checkSessionRowMap();
  checkIntervalBudgets(cmd.isSet("v"));
  for (bool optimal : {false, true}) {
    const std::vector<uint32_t> bins{2, 2, 2}, blocks{0, 3, 3};
    const auto shared = makePairLayout(bins, blocks, 4, 8, 4, optimal);
    validatePairLayout(shared, bins, blocks, 4, 4);
    requireDense(shared.minimum.size() == 2 &&
                     shared.pair[0] == shared.pair[1] &&
                     shared.row[0] == 0 && shared.row[1] == 1,
                 "same-bin items did not use both rows of the pair");

    const auto expired = makePairLayout({2, 2}, {0, 4}, 4, 8, 4, optimal);
    validatePairLayout(expired, {2, 2}, {0, 4}, 4, 4);
    requireDense(expired.row == std::vector<uint8_t>({0, 1}),
                 "global alternating lane parity reset at an expired window");
    requireDense(expired.minimum.size() == 2,
                 "a pair accepted an item at the exclusive span boundary");

    const auto single = makePairLayout({0, 0, 0, 0, 0}, {0, 0, 0, 0, 0},
                                       1, 1, 1, optimal);
    validatePairLayout(single, {0, 0, 0, 0, 0}, {0, 0, 0, 0, 0}, 1, 1);
    requireDense(single.minimum.size() == 3, "capacity-two count is incorrect");

    const auto empty = makePairLayout({}, {}, 4, 8, 4, optimal);
    validatePairLayout(empty, {}, {}, 4, 4);
    requireDense(empty.minimum.empty(), "empty input created a pair");
  }

  std::mt19937_64 rng(0x13528f6);
  const uint32_t trials = 2000;
  uint32_t exhaustiveCases = 0;
  for (uint32_t trial = 0; trial < trials; ++trial) {
    const uint32_t slots = 1 + rng() % 6;
    const uint32_t numBlocks = 1 + rng() % 12;
    const uint32_t span = 1 + rng() % (numBlocks + 3);
    const uint32_t count = rng() % 41;
    std::vector<uint32_t> bins(count), blocks(count);
    for (uint32_t i = 0; i < count; ++i) {
      bins[i] = rng() % slots;
      blocks[i] = rng() % numBlocks;
    }
    const auto greedy = makePairLayout(bins, blocks, slots, numBlocks, span, false);
    const auto scanned = scanPairLayout(bins, blocks, slots, numBlocks, span);
    requireDense(greedy.pair == scanned.pair && greedy.row == scanned.row &&
                     greedy.minimum == scanned.minimum && greedy.maximum == scanned.maximum,
                 "linear pair sequencer differs from full occupancy-table first fit");
    const auto optimal = makePairLayout(bins, blocks, slots, numBlocks, span, true);
    validatePairLayout(greedy, bins, blocks, slots, span);
    validatePairLayout(optimal, bins, blocks, slots, span);
    const uint32_t lower = intervalPairLowerBound(bins, blocks, slots, numBlocks,
                                                 span);
    requireDense(optimal.minimum.size() == lower,
                 "optimal pair layout differs from the interval lower bound");
    requireDense(greedy.minimum.size() == optimal.minimum.size(),
                 "global alternating first-fit differs from interval optimum");
    if (count <= 9) {
      requireDense(optimal.minimum.size() ==
                       exhaustivePairMinimum(bins, blocks, slots, span),
                   "optimal pair layout differs from exhaustive set partitions");
      ++exhaustiveCases;
    }

    // Without a binding window, both algorithms must reach the per-bin
    // capacity lower bound, including odd occupancies of the busiest bin.
    std::vector<uint32_t> binCounts(slots, 0);
    for (uint32_t bin : bins) ++binCounts[bin];
    const uint32_t peak = *std::max_element(binCounts.begin(), binCounts.end());
    for (bool useOptimal : {false, true}) {
      const auto unbounded = makePairLayout(bins, blocks, slots, numBlocks,
                                            numBlocks, useOptimal);
      validatePairLayout(unbounded, bins, blocks, slots, numBlocks);
      requireDense(unbounded.minimum.size() == peak / 2 + peak % 2,
                   "unconstrained pair count misses the occupancy lower bound");
    }
  }

  requirePairException([] { makePairLayout({0}, {}, 4, 8, 2, false); },
                       "pair sequencing accepted mismatched inputs");
  requirePairException([] { makePairLayout({4}, {0}, 4, 8, 2, false); },
                       "pair sequencing accepted an invalid bin");
  requirePairException([] { makePairLayout({0}, {8}, 4, 8, 2, true); },
                       "optimal pair sequencing accepted an invalid block");
  requirePairException([] { makePairLayout({0}, {0}, 4, 8, 0, false); },
                       "pair sequencing accepted a zero span");
  requirePairException([] { makePairLayout({0}, {UINT32_MAX}, 4, 8, 2, false); },
                       "pair sequencing did not reject a block-count overflow");

  sspmtParams params;
  params.heNumSlots = 8;
  params.bandWidth = 7;
  params.layerBudgetLambda = 40;
  const uint32_t queries = 128;
  const uint64_t length = 96;
  const uint32_t blockCount = length / (params.heNumSlots / 2);
  uint32_t previous = UINT32_MAX;
  for (uint32_t span = 1; span <= blockCount; ++span) {
    const uint32_t budget = params.resolvePairBudget(queries, length, span);
    requireDense(budget <= previous && budget >= queries / params.heNumSlots,
                 "public pair budget violates a span or capacity bound");
    previous = budget;
  }
  requireDense(params.resolvePairBudget(0, length, 4) == 0,
               "empty public pair budget is nonzero");
  requireDense(params.resolvePairBudget(queries, length, blockCount + 10) == previous,
               "a span beyond all blocks changed the public pair budget");
  const auto lowSecurity = params.resolvePairBudget(queries, length, 4);
  params.layerBudgetLambda = 60;
  requireDense(params.resolvePairBudget(queries, length, 4) >= lowSecurity,
               "stronger tail probability reduced the public pair budget");

  // A position range shorter than b used to make g/range exceed one.
  // Exercise p == 1 and the transition from a binomial to a deterministic cap.
  params.bandWidth = 24;
  requireDense(params.resolvePairBudget(17, 24, 6) >= 9,
               "deterministic same-bin demand exceeds the public pair budget");
  params.bandWidth = 23;
  requireDense(params.resolvePairBudget(17, 24, 6) >= 9,
               "short position range exceeds the public pair budget");
  params.layerBudget = 7;
  requireDense(params.resolvePairBudget(17, 24, 6) == 7,
               "explicit pair budget was not preserved");
  params.layerBudget = 0;
  requirePairException([&] { params.resolvePairBudget(17, 23, 6); },
                       "pair budget accepted a partial input pair");
  requirePairException([&] { params.resolvePairBudget(17, 24, 0); },
                       "pair budget accepted a zero span");
  requirePairException([&] {
    params.resolvePairBudget(std::numeric_limits<uint64_t>::max(), 24, 6);
  }, "pair budget accepted a query-count narrowing overflow");
  requirePairException([&] {
    params.resolvePairBudget(17, (uint64_t(UINT32_MAX) + 1) * 4, 6);
  }, "pair budget accepted a block-count narrowing overflow");
  params.bandWidth = 0;
  requirePairException([&] { params.resolvePairBudget(17, 24, 6); },
                       "pair budget accepted a zero band width");

  if (cmd.isSet("v")) {
    std::cout << "Dense sequencing: " << trials
              << " random layouts, interval lower bounds, physical slots, "
                 "span boundaries and public pair budgets; "
              << exhaustiveCases << " independent exhaustive partitions passed\n";
  }
}
