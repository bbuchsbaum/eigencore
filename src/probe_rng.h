#ifndef EIGENCORE_PROBE_RNG_H
#define EIGENCORE_PROBE_RNG_H

#include <cmath>
#include <cstdint>

namespace eigencore_probe {
// Private, reproducible starts for independent complement searches.
// Each caller selects a stream without consuming the caller's R RNG.
struct Rng {
  uint64_t state;
  uint64_t next() {
    uint64_t z = (state += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
  }
  double uniform() {  // in (0, 1)
    return (static_cast<double>(next() >> 11) + 0.5) * (1.0 / 9007199254740992.0);
  }
  double normal() {
    const double u1 = uniform();
    const double u2 = uniform();
    return std::sqrt(-2.0 * std::log(u1)) * std::cos(6.283185307179586 * u2);
  }
};

}  // namespace eigencore_probe
#endif
