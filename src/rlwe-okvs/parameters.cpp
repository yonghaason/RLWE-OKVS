#include "rlwe-okvs/sspmt.h"

#include <array>

namespace rlweOkvs {
namespace {

struct ParameterRow {
    int size;
    unsigned width;
    double expansion;
    unsigned span;
    unsigned plainBits;
    // Data primes followed by the special prime; a trailing zero is unused.
    std::array<int, 5> coeffBits;
    unsigned floodBits;
    // Two-tier sequencing (zero overflow layers: interval budget instead).
    unsigned mainLayers, overflowLayers, overflowShift, overflowFloodBits;
    unsigned floodModuli;
};

// The expansion is 1 + epsilon. The composite plaintext at 2^22 has
// log2(P) approximately 62.000506 and requires 63 bits to represent.
constexpr ParameterRow deployed[] = {
    // The flooding value is the sum of three uniform values of floodBits + 1
    // bits each, the same for both tiers.
    {1 << 16, 55, 1.5, 12, 56, {58, 58, 60, 38, 0}, 57, 11, 1, 32, 0, 0},
    {1 << 18, 57, 1.5, 22, 58, {60, 60, 60, 38, 0}, 58, 38, 2, 32, 0, 0},
    // Four data primes: one is removed before flooding at three primes and
    // one more before the response is rescaled.
    {1 << 20, 59, 1.5, 35, 60, {47, 47, 46, 46, 32}, 76, 144, 3, 32, 0, 3},
    // The 18-bit prime stays through the flooding level and is removed after.
    {1 << 22, 46, 1.7, 51, 63, {60, 60, 18, 60, 20}, 65, 568, 2, 64, 0, 3},
};

} // namespace

void sspmtParams::initialize(int n) {
    // Preserve the generic geometry for sizes outside the four paper cases.
    constexpr ParameterRow fallback{0, 53, 1.5, 0, 60, {56, 60, 60, 38, 0}, 52, 0, 0, 0, 0, 0};
    const ParameterRow* row = &fallback;
    for (const auto& candidate : deployed) {
        if (candidate.size == n) {
            row = &candidate;
            break;
        }
    }

    heNumSlots = 1 << 13;
    heReturnModuli = 2;
    heFloodModuli = row->floodModuli;
    heCoeffModulus.clear();
    for (int bits : row->coeffBits) {
        if (bits) heCoeffModulus.push_back(bits);
    }
    hePlainModulusBits = row->plainBits;
    floodBits = row->floodBits;
    bandWidth = row->width;
    bandExpansion = row->expansion;
    span_blocks = row->span;
    mainLayers = row->mainLayers;
    overflowLayers = row->overflowLayers;
    overflowShift = row->overflowShift;
    overflowFloodBits = row->overflowFloodBits;
    twoTierQueries = row->overflowLayers ? static_cast<u64>(n) : 0;
#ifdef RLWE_CRT32
    hePlainCrt = n == (1 << 22);
#endif
}

} // namespace rlweOkvs
