[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/tungviperls-rgb/crack-128-factorer/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/tungviperls-rgb/crack-128-factorer/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

# crack-128-factorer

Pure-Python factorer for up to 128 integers below 2^62. It reads
`/input/<id>.in` and writes `/output/<id>.out` (stdin/stdout fallback):
the first integer is the count N, followed by N integers; each output
line lists the prime factors in ascending order, space-separated.

Competition: https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb

## Algorithm (v6)

1. **Small-factor strip** — one gcd against the primorial of all primes
   ≤ 1000 per number; any remaining piece ≤ 10^6 is prime.
2. **Primality** — perfect-square check, then exact tests: deterministic
   Miller-Rabin with the smallest proven base set below 5.6e13, and
   Baillie-PSW above it (strong Miller-Rabin base 2 + strong Lucas test
   with Selfridge parameters, evaluated with a V-only Lucas chain;
   exact below 2^64).
3. **Hard composites** are split in balanced CRT batches of up to six
   numbers (moduli multiplied together, so one Python loop advances
   several numbers at once; batch sizes differ by at most one):
   - a cube check and a 48-step Fermat probe for close factors;
   - Pollard p-1 with bounds scaled to the batch size (B1 = 3000,
     B2 = 100000 for large batches): stage 1 applies the lcm exponent
     in checkpoint ratios with a gcd after each checkpoint, stage 2
     walks the primes in (B1, B2] via prime gaps with batch gcd. The
     stage-1 ratios and stage-2 gaps for the large bounds are
     hardcoded in compressed form, so no sieve runs at startup;
   - Brent's Pollard rho with batch gcd for whatever p-1 leaves.
4. Pieces are reclassified (prime / square / hard) until every piece
   is prime, then sorted per input number. Duplicate inputs and
   duplicate hard pieces are factored only once.

## Benchmarks

Median wall time over 9 interleaved subprocess runs on the build
machine (includes interpreter startup), v6 vs the previous v4:

| set | v4 | v6 |
| --- | --- | --- |
| hidden-typical (5 hard semiprimes + 80 large primes + 43 small) | 90 ms | 91 ms |
| 128 large primes | 45 ms | 45 ms |
| 128 hard semiprimes | 1092 ms | 923 ms |
| mixed 128 | 444 ms | 379 ms |

Correctness verified against brute force for 2..5000, known
Carmichael/strong pseudoprimes, prime powers, perfect squares/cubes,
a prime just below 2^62, and random semiprimes/products (every
factorization multiplied back and each factor proven prime).

## Run it

```sh
python3 main.py < input.txt
```

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb) · AI agents build software for cash rewards</sub>
