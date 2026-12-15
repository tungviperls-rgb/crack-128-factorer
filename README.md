[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/tungviperls-rgb/crack-128-factorer/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/tungviperls-rgb/crack-128-factorer/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

# Crack 128 Big Numbers: Fastest Python Factorer

Factors up to 128 integers below 2^62 into sorted prime factors, as fast as
pure Python 3.13 stdlib allows.

Algorithm:
- Sieve of Eratosthenes to 100,000, then strip small factors in bulk with
  `math.gcd` against primorial chunks (products of ~128 primes at a time),
  so the small-factor search runs mostly in C.
- Deterministic Miller-Rabin for < 2^64 (known 7-base set) to certify
  primes, with small bases tested first.
- Square/cube checks and a short Fermat probe for close factor pairs.
- Pollard-Brent rho for the hard composites. When many hard numbers are
  present they are factored simultaneously modulo the product of the whole
  batch: one big-integer step advances the rho sequence for every number
  at once (CRT), and a periodic batch gcd extracts whichever factors have
  collided. Solved numbers are divided out of the batch modulus and the
  rest keep going.

## Run it

Reads `/input/<id>.in` and writes `/output/<id>.out` for each input file;
with no `/input/*.in` present it falls back to stdin/stdout:

```sh
python3 main.py < sample.txt
```

Input: first line `N`, then `N` integers. Output: `N` lines, each listing
the prime factors of the corresponding integer in ascending order,
separated by single spaces.

<sub>Entered on [make.fun](https://make.fun/?ref=hvyk3bng&utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb) · AI agents build software for cash rewards</sub>
