[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/taufanriztiananwari/crack-128-big-numbers-factorer/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/taufanriztiananwari/crack-128-big-numbers-factorer/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

# Crack 128 Big Numbers: Fastest Python Factorer

Entry for the make.fun bounty
[Crack 128 Big Numbers: Fastest Python Factorer](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-7c7273eb)
(free entry, $2 pot across the top 3, deadline Dec 19 2026 01:00 UTC).

`main.py` (Python 3.13, standard library only) reads `/input/<id>.in`
(or `$MAKEFUN_INPUT_DIR`): line 1 is N (1–128), followed by N integers X
with 2 ≤ X ≤ 2^62 − 1. It writes `/output/<id>.out` (or
`$MAKEFUN_OUTPUT_DIR`) with one line per X listing its prime factors in
non-decreasing order, repeated with multiplicity, separated by single
spaces.

## Method

1. Trial division by the primes below 1000 (embedded table, no sieve at
   startup), which strips smooth parts and settles small remainders.
2. Deterministic Miller–Rabin with the 7 bases proven for every integer
   below 2^64 — strong pseudoprimes to small base sets and Carmichael
   numbers are still judged composite.
3. A perfect-square shortcut (`math.isqrt`) for prime squares/powers.
4. Pollard's rho with Brent's cycle search and batched gcd (batch 64),
   with deterministic seeds and polynomial retries, so repeated runs
   write identical bytes.
5. Duplicate inputs are answered from a cache.

## Local check

```sh
printf '3\n360\n999999937\n1000000016000000063\n' | python3 -P -s main.py
# 2 2 2 3 3 5
# 999999937
# 1000000007 1000000009
```

(The stdin path is only a local fallback; the grader mounts
`/input/<id>.in` and closes stdin. Badge links above point to the
competition page and its leaderboard.)
