#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
random_generation.py

Pure-Python reimplementation of R's Mersenne-Twister RNG so that
    set.seed(seed); runif(n, min, max)
can be reproduced bit-for-bit in Python. This is what Uniform.r / RandomGeneration.r
depend on (via GLUE_multhr.r `set.seed(base_seed)`).

Ported from R's src/main/RNG.c:
  * RNG_Init  : initial LCG scramble (50 steps) then fill the 625-word MT seed
                array with the LCG, then FixupSeeds sets mti = 624.
  * MT_genrand: standard MT19937 (N=624, M=397, MATRIX_A=0x9908b0df, tempering
                masks 0x9d2c5680 / 0xefc60000), scaled by 2.3283064365386963e-10.
  * unif_rand : fixup(MT_genrand()) with i2_32m1 = 2.328306437080797e-10.
  * runif(min,max) = min + (max-min) * unif_rand().           (R's runif)

All 32-bit ops are masked to uint32.
"""

MASK32 = 0xFFFFFFFF

N = 624
M = 397
MATRIX_A = 0x9908B0DF
UPPER_MASK = 0x80000000
LOWER_MASK = 0x7FFFFFFF
TEMPERING_B = 0x9D2C5680
TEMPERING_C = 0xEFC60000

_SCALE = 2.3283064365386963e-10        # 2^-32 used inside MT_genrand
_I2_32M1 = 2.328306437080797e-10       # used by fixup()


class RRNG:
    """R-compatible Mersenne-Twister stream."""

    def __init__(self, seed):
        self.mt = [0] * N     # state (R's dummy[1..624])
        self.mti = N + 1
        self.set_seed(seed)

    # ---- RNG_Init (RNG.c) ----
    def set_seed(self, seed):
        seed = seed & MASK32
        # 50-step initial scrambling
        for _ in range(50):
            seed = (69069 * seed + 1) & MASK32
        # fill 625 seed words: i_seed[0] (mti) + 624 state words
        i_seed = [0] * (N + 1)
        for j in range(N + 1):
            seed = (69069 * seed + 1) & MASK32
            i_seed[j] = seed
        # FixupSeeds(initial=TRUE): mti = 624
        self.mt = i_seed[1:]          # 624 state words
        self.mti = 624                # forces regeneration on first draw

    # ---- MT_genrand (RNG.c) ----
    def _genrand(self):
        mag01 = (0x0, MATRIX_A)
        mt = self.mt
        if self.mti >= N:
            for kk in range(N - M):
                y = (mt[kk] & UPPER_MASK) | (mt[kk + 1] & LOWER_MASK)
                mt[kk] = mt[kk + M] ^ (y >> 1) ^ mag01[y & 0x1]
            for kk in range(N - M, N - 1):
                y = (mt[kk] & UPPER_MASK) | (mt[kk + 1] & LOWER_MASK)
                mt[kk] = mt[kk + (M - N)] ^ (y >> 1) ^ mag01[y & 0x1]
            y = (mt[N - 1] & UPPER_MASK) | (mt[0] & LOWER_MASK)
            mt[N - 1] = mt[M - 1] ^ (y >> 1) ^ mag01[y & 0x1]
            self.mti = 0

        y = mt[self.mti]
        self.mti += 1
        y ^= (y >> 11)
        y ^= (y << 7) & TEMPERING_B
        y ^= (y << 15) & TEMPERING_C
        y ^= (y >> 18)
        y &= MASK32
        return y * _SCALE

    # ---- fixup + unif_rand (RNG.c) ----
    def unif_rand(self):
        x = self._genrand()
        if x <= 0.0:
            return 0.5 * _I2_32M1
        if (1.0 - x) <= 0.0:
            return 1.0 - 0.5 * _I2_32M1
        return x

    # ---- runif ----
    def runif(self, n, lo=0.0, hi=1.0):
        return [lo + (hi - lo) * self.unif_rand() for _ in range(n)]
