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
    std::array<int, 4> coeffBits;
    unsigned floodBits;
};

// The expansion is 1 + epsilon. The composite plaintext at 2^22 has
// log2(P) approximately 62.000506 and requires 63 bits to represent.
constexpr ParameterRow deployed[] = {
    {1 << 16, 29, 2.1, 12, 56, {56, 56, 60, 38}, 50},
    {1 << 18, 43, 1.7, 22, 58, {58, 58, 60, 38}, 52},
    {1 << 20, 44, 1.7, 35, 60, {60, 60, 60, 38}, 54},
    {1 << 22, 46, 1.7, 51, 63, {60, 60, 60, 38}, 56},
};

} // namespace

void sspmtParams::initialize(int n) {
    // Preserve the generic geometry for sizes outside the four paper cases.
    constexpr ParameterRow fallback{0, 53, 1.5, 0, 60, {56, 60, 60, 38}, 52};
    const ParameterRow* row = &fallback;
    for (const auto& candidate : deployed) {
        if (candidate.size == n) {
            row = &candidate;
            break;
        }
    }

    heNumSlots = 1 << 13;
    heReturnModuli = 2;
    heCoeffModulus.assign(row->coeffBits.begin(), row->coeffBits.end());
    hePlainModulusBits = row->plainBits;
    floodBits = row->floodBits;
    bandWidth = row->width;
    bandExpansion = row->expansion;
    span_blocks = row->span;
#ifdef RLWE_CRT32
    hePlainCrt = n == (1 << 22);
#endif
}

} // namespace rlweOkvs
