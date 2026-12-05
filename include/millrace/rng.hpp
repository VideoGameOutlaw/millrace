// Small deterministic generator (xorshift32). Integer only, so every
// compiler and the JavaScript port produce the same sequence.
#pragma once

#include <cstdint>

namespace millrace {

class Rng {
public:
    explicit Rng(std::uint32_t seed) {
        s_ = seed * 2654435761u + 0x9E3779B9u;
        if (s_ == 0u) s_ = 1u;
        for (int k = 0; k < 4; ++k) next();
    }
    std::uint32_t next() {
        s_ ^= s_ << 13;
        s_ ^= s_ >> 17;
        s_ ^= s_ << 5;
        return s_;
    }
    // Uniform in [0, 1) with 24 bits; exact in double.
    double uniform() { return static_cast<double>(next() >> 8) / 16777216.0; }

private:
    std::uint32_t s_;
};

}  // namespace millrace
