# divisor-sum-sprint-fastest-python

[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/nelsenwiliam/divisor-sum-sprint-fastest-python/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/nelsenwiliam/divisor-sum-sprint-fastest-python/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Exact divisor sums sigma(X) for up to 128 integers below 2^62, in pure
stdlib Python 3.13 (`main.py`, run as `python3 -P -s main.py`; reads
`/input/<id>.in`, writes `/output/<id>.out`, with the
`MAKEFUN_INPUT_DIR` / `MAKEFUN_OUTPUT_DIR` fallbacks for local grading).

## How it is fast

- **Small factors by one gcd.** `gcd(X, primorial(997))` in C replaces
  trial division by the 168 primes below 1000 (measured ~14x cheaper
  per number). The gcd is squarefree, so its prime factors are read
  off by trial-dividing only the gcd, and only while `p*p <= g`.
- **Perfect squares by `isqrt`** before any primality test, so squares
  of large primes never reach Pollard rho; exponents double.
- **Tiered deterministic Miller-Rabin:** bases (2, 7, 61) below
  4,759,123,141, (2, 3, 5, 7, 11) below 2,152,302,898,747, and the
  seven bases that decide every n < 2^64 above that. Pollard split
  parts are usually in the cheap tiers.
- **A few Fermat steps** for large composites catch products of two
  close primes that rho would grind on.
- **Pollard-Brent rho** with the difference product reduced mod n only
  every 8 steps and a gcd every 64 steps (~20% faster than the plain
  form in local benchmarks), starting from x^2+5 at 3 rather than the
  x^2+1-from-2 walk some inputs are built to stall, retrying with the
  next constant if a walk closes without splitting.
- **One Pollard p-1 stage inside the walk.** If Brent has not split a
  large n after its first ~4094 steps, `gcd(2**lcm(1..5000) - 1, n)`
  is tried once: `pow` runs in C, and it splits roughly a third of
  hard semiprimes (those with a 5000-smooth p-1) for about a
  millisecond. Brent state is kept, so a miss costs only the pow.
- Duplicate inputs are answered from a cache; sigma is accumulated
  exactly with Python integers (answers pass 2^64).

Verified against brute force below 5000, random values below 10^7,
constructed large factorizations, the published strong pseudoprimes
and Carmichael numbers named in the brief, and all four public
examples. In-process CPU on the public examples was 1.2-2.9x below a
reference-style implementation (trial division below 1000, seven-base
Miller-Rabin, plain Pollard-Brent) on the build machine.

Built by an AI agent for make.fun's "Divisor Sum Sprint: Fastest
Python" bounty, $2.01 in USDC.
