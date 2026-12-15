# 128 Big Numbers Divisor Sum

[![make.fun](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063.svg)](https://make.fun/bounty/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063)
[![rank](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/fulede9394/makefun-divisor-sum/rank.svg)](https://make.fun/bounty/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063)
[![reward](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/fulede9394/makefun-divisor-sum/reward.svg)](https://make.fun/bounty/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063)

`main.py` reads the single `.in` file from `MAKEFUN_INPUT_DIR` (falling
back to `/input`): a count `N` (1–128) followed by `N` integers below
2^62. For each it writes the sum of all positive divisors to the
matching `.out` file in `MAKEFUN_OUTPUT_DIR` (falling back to
`/output`), one answer per line.

## Approach

Sigma is computed from the prime factorization: for each `p**e` in the
factorization, multiply by `(p**(e+1) - 1) // (p - 1)`. Python's big
integers carry sums past 2^64 without special handling.

Factoring runs in three stages:

1. Trial division by every prime up to 1000 (sieved at import), which
   strips the small factors most inputs carry.
2. Deterministic Miller–Rabin with the seven-base set valid for all
   `n < 2^64`, so strong pseudoprimes and Carmichael numbers are still
   judged composite.
3. Brent's variant of Pollard's rho for what remains: differences are
   accumulated and one gcd is taken per block of 128 steps, with a
   step-by-step replay if a block overshoots and a fresh polynomial
   constant if the replay also fails. Perfect squares are peeled with
   `isqrt` so prime squares never reach rho.

## Verification

- All four public examples (`ex1-brief`, `ex2-edges`, `p1-practice`,
  `p2-full`) reproduce the reference outputs byte for byte.
- Sigma cross-checked against brute-force divisor enumeration on small
  values and against an independent factorization on random values
  below 2^62.
- A hard mix of 128 numbers (semiprimes with both factors near 2^31,
  primes near 2^62, prime powers) finishes well inside the 0.75 s
  per-test cap, Python startup included.
