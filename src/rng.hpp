#pragma once
// -----------------------------------------------------------------------------
//  PCG32 — small, fast, and with independent streams, which is what lets the
//  parameter sweep run in parallel while each individual run stays reproducible.
//  Reference: M.E. O'Neill, "PCG: A Family of Simple Fast Space-Efficient
//  Statistically Good Algorithms for Random Number Generation" (2014).
// -----------------------------------------------------------------------------
#include <cstdint>

class Pcg32 {
public:
    Pcg32(uint64_t seed, uint64_t stream) {
        state_ = 0;
        inc_   = (stream << 1u) | 1u;   // stream id must be odd
        next_u32();
        state_ += seed;
        next_u32();
    }

    uint32_t next_u32() {
        const uint64_t old = state_;
        state_ = old * 6364136223846793005ULL + inc_;
        const uint32_t xorshifted = static_cast<uint32_t>(((old >> 18u) ^ old) >> 27u);
        const uint32_t rot        = static_cast<uint32_t>(old >> 59u);
        return (xorshifted >> rot) | (xorshifted << ((-rot) & 31u));
    }

    // Uniform in [0,1). 2^-32 of resolution is plenty for this model.
    double uniform() { return next_u32() * 2.3283064365386963e-10; }

    // Uniform integer in [0,n).
    uint32_t below(uint32_t n) { return static_cast<uint32_t>(uniform() * n); }

private:
    uint64_t state_, inc_;
};
