#pragma once

#include "rlwe-okvs/sspmt.h"

namespace rlweOkvs {

// Reduced-size correctness tests retain their original fixture parameters.
inline sspmtParams benchmarkParameters(oc::u64 n) {
    sspmtParams params;
    if (n == (1ULL << 16) || n == (1ULL << 18) ||
        n == (1ULL << 20) || n == (1ULL << 22)) {
        params.initialize(static_cast<int>(n));
    } else {
        params.initialize(1 << 16);
        params.heCoeffModulus = {56, 60, 60, 38};
        params.floodBits = 48;
        params.span_blocks = 0;
    }
    return params;
}

} // namespace rlweOkvs
