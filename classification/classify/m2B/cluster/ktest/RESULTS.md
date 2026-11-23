# Kernel parametrization (affine Grassmannian charts) vs direct minors -- 2026-10-03, laptop (8 cores, 11 GB)
Script: ../m2b_primes_kernel.m2 (args: mat out [S0|-] [auto|all|none|i,j] [decomp|elim] [p]); compare: ../compare_primes.m2

| combo | field | direct minors | kernel charts | notes |
|---|---|---|---|---|
| st076_c2211 (N=2, s var) | QQ exact | 89.5 s wall, 3 primes | block 1 only (6 charts): 365 s wall, 3 primes, SAME | all blocks (72 chart tuples): first tuple unfinished at 600 s |
| st104_c3300 (N=16) | QQ[zz] exact | ~2 s | first chart (4 eqs, 3 Y vars) unfinished at 100 s | eliminate Y and all minimalPrimes strategies hang over QQ[zz]; Magma over Q(zeta16) also > 3 min |
| st104_c3300 | ZZ/17 probe | 1.1 s, 3 primes | 2.0 s, 3 primes | mod 17 the chart has exactly the 3 components (dim 7, rank 3): no extra lower-rank components |
| st129_c51 (N=2) | ZZ/32003 probe | 133 s (117 s building 6x6 minors, 16 s decomposition), 6 primes | first of 56 charts unfinished at 900 s / 8.8 GB | QQ exact: first chart aborted at ~10 GB locally |

Conclusion: naive chart encoding + generic minimalPrimes over (c, Y) is slower than the direct minors on every test,
and unusable over QQ[zz] (elimination with the cyclotomic variable blows up; over toField(Q(zz)) eliminate takes 0.7 s but
M2 has no minimalPrimes there).
