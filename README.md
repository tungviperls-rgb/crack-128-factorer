[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/tungviperls-rgb/crack-128-factorer/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/tungviperls-rgb/crack-128-factorer/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

# Crack 128 Big Numbers: Fastest Python Factorer

Factors up to 128 integers below 2^62 into sorted prime factors, as fast as
pure Python stdlib allows. This v3 adds a Pollard p-1 phase ahead of rho:
its stage 1 is a handful of built-in `pow()` calls, so the smoothness
search loops in C instead of paying Python-level rho steps.

Algorithm:
- Strip factors of two with a bit trick, then a single `math.gcd` against
  the primorial 2·3·…·47 detects any small factor up to 47.
- Numbers coprime to that primorial go straight to deterministic
  Miller-Rabin with the smallest proven base set for their size (3 bases
  below 4.8e9, 4 below 5.6e13, 5 below 8.0e15, 6 below 5.9e17, the known
  7-base set below 2^64 otherwise) — no sieve and no trial division before
  the primality proof, so a batch of large primes costs little more than
  the Miller-Rabin tests themselves.
- Only composites get trial division, by the odd primes up to 5000
  (sieved lazily, so prime-only inputs never pay for it).
- Square/cube checks and a short Fermat probe (length scaled to the size
  of the number) split close factor pairs before the heavy methods.
- Pollard's p-1 method on the remaining hard composites, in groups of up
  to six modulo the product of the group. Stage 1 applies the exponent
  prod p^floor(log_p 4000) in checkpoint ratios via `pow()`, with a gcd
  check after each checkpoint so solved members leave the modulus early;
  stage 2 walks the primes in (4000, 100000] with a batch gcd, catching
  factors p whose p-1 is 4000-smooth times one prime in that range.
  Bounds scale down for smaller hard numbers, where rho is already cheap.
- Pollard-Brent rho finishes whatever p-1 cannot split, again in groups
  of up to six modulo the product of the group: one big-integer step
  advances up to six rho sequences at once, a periodic batch gcd extracts
  whichever factors have collided, and solved members are divided out of
  the modulus so the rest continue on a smaller one. Members the batch
  cannot isolate fall back to single-modulus rho.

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
