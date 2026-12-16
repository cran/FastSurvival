// Random numbers of the generation in one enrollment stream per simulated
// trial (simdata_core_trial.cpp). Pure C++ (no R headers), so that the
// numbers can be reproduced outside R (tools/generation/trial_reference.py).
//
// Every simulated trial has a generator of its own for its patients (purpose
// 0; the permuted allocation and the fixed subgroup counts use the keys of the
// patients, so that no other purpose is used). A
// generator is xoroshiro128++ (Blackman and Vigna), the default generator of
// dqrng, and its state is made from (seed, stream, simulated trial, purpose)
// by splitmix64, so that a trial gets the same numbers whatever the number of
// simulated trials of the call. The jumps of dqrng (stream k starts k jumps
// of 2^64 draws ahead) are not used, because the k-th trial would need k
// jumps.
#ifndef FASTSURVIVAL_TRIAL_RNG_H
#define FASTSURVIVAL_TRIAL_RNG_H

#include <cstdint>
#include <cmath>

// One step of splitmix64 (Steele, Lea, and Flood 2014) on the state x.
static inline std::uint64_t fs_splitmix64(std::uint64_t& x) {
  x += 0x9e3779b97f4a7c15ULL;
  std::uint64_t z = x;
  z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
  z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
  return z ^ (z >> 31);
}

// Mix the value v into the hash h.
static inline std::uint64_t fs_mix(std::uint64_t h, std::uint64_t v) {
  std::uint64_t x = h ^ v;
  return fs_splitmix64(x);
}

struct FsRng {
  std::uint64_t s0, s1;

  static inline std::uint64_t rotl(std::uint64_t x, int k) {
    return (x << k) | (x >> (64 - k));
  }

  // xoroshiro128++ 1.0
  std::uint64_t next() {
    const std::uint64_t a = s0;
    std::uint64_t b = s1;
    const std::uint64_t r = rotl(a + b, 17) + a;
    b ^= a;
    s0 = rotl(a, 49) ^ b ^ (b << 21);
    s1 = rotl(b, 28);
    return r;
  }

  // Uniform on [0, 1) with 53 random bits.
  double unif() {
    return (double) (next() >> 11) * (1.0 / 9007199254740992.0);
  }
};

// Unit exponential from a uniform u in [0, 1): -log(1 - u).
static inline double fs_exp_of(double u) { return -std::log1p(-u); }

// Generator of the simulated trial 'sim' (0-based) for the given purpose.
static inline FsRng fs_trial_rng(std::uint64_t seed, std::uint64_t stream,
                                 std::uint64_t sim, std::uint64_t purpose) {
  std::uint64_t h = fs_mix(0x46617374537276ULL, seed);  // "FastSrv"
  h = fs_mix(h, stream);
  h = fs_mix(h, sim);
  h = fs_mix(h, purpose);
  FsRng g;
  std::uint64_t x = h;
  g.s0 = fs_splitmix64(x);
  g.s1 = fs_splitmix64(x);
  if (g.s0 == 0 && g.s1 == 0) g.s1 = 1;  // the all-zero state is excluded
  return g;
}

#endif
