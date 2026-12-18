[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/tungviperls-rgb/crack-128-factorer/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/tungviperls-rgb/crack-128-factorer/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

# Crack 128 Big Numbers: Fastest Python Factorer

Factors up to 128 integers below 2^62 into sorted prime factors, as fast as
pure Python stdlib allows. This v2 cuts the fixed overhead on prime-heavy
inputs and factors hard composites in parallel batches.

Algorithm:
- Strip factors of two with a bit trick, then a single `math.gcd` against
  the primorial 2·3·…·47 detects any small factor up to 47.
- Numbers coprime to that primorial go straight to deterministic
  Miller-Rabin (5 prime bases below 2152302898747, the known 7-base set
  below 2^64 otherwise) — no sieve and no trial division before the
  primality proof, so a batch of large primes costs little more than the
  Miller-Rabin tests themselves.
- Only composites get trial division, by the odd primes up to 1000.
- Square/cube checks and a short Fermat probe (length scaled to the size
  of the number) split close factor pairs before rho.
- Pollard-Brent rho for the hard composites. When several hard numbers
  are present they are factored simultaneously in groups of up to six
  modulo the product of the group: one big-integer step advances the rho
  sequence for every member at once, a periodic batch gcd extracts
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
