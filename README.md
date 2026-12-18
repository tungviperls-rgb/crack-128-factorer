[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/tungviperls-rgb/crack-128-factorer/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/tungviperls-rgb/crack-128-factorer/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

# crack-128-factorer

Pure-Python factorer for up to 128 integers below 2^62. It reads
`/input/<id>.in` and writes `/output/<id>.out` (stdin/stdout fallback):
the first integer is the count N, followed by N integers; each output
line lists the prime factors in ascending order, space-separated.

Competition: https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb

## Algorithm (v10)

1. **Small-factor strip** — one gcd against the primorial of all primes
   ≤ 1000 per number; any remaining piece ≤ 10^6 is prime. When many
   inputs are mid-sized (10^8 < x < 2^38), a single batch gcd of the
   product of all inputs against the primorial of the primes ≤ 10000
   strips deeper instead, and any remaining piece ≤ 10^8 is prime.
2. **Primality** — perfect-square check, then exact tests: deterministic
   Miller-Rabin with the smallest proven base set below 5.6e13, and
   Baillie-PSW above it (strong Miller-Rabin base 2 + strong Lucas test
   with Selfridge parameters, evaluated with a V-only Lucas chain;
   exact below 2^64). The Selfridge discriminant search uses quadratic
   reciprocity, so each Jacobi symbol has a tiny denominator.
3. **Hard composites** are split in balanced CRT batches of up to six
   numbers (moduli multiplied together, so one Python loop advances
   several numbers at once; batch sizes differ by at most one):
   - a cube check and a 24-step Fermat probe for close factors;
   - Pollard p-1 with bounds scaled to the batch size (B1 = 3000,
     B2 = 100000 for large batches): stage 1 applies the lcm exponent
     in checkpoint ratios on subgroups of at most three numbers (the
     checkpoint powers are C-implemented `pow()` calls, cheaper modulo
     a smaller product), surviving residues are recombined with CRT,
     and stage 2 walks the primes in (B1, B2] via prime gaps with batch
     gcd. All stage data (ratios and gaps for every bound pair) is
     hardcoded in compressed form and decoded lazily, so no sieve runs
     at startup;
   - Brent's Pollard rho with batch gcd for whatever p-1 leaves.
4. Pieces are reclassified (prime / square / hard) until every piece
   is prime, then sorted per input number. Duplicate inputs and
   duplicate hard pieces are factored only once.

## Benchmarks

Median wall time over 9 interleaved subprocess runs on the build
machine (includes interpreter startup), v10 vs the previous v6:

| set | v6 | v10 |
| --- | --- | --- |
| hidden-typical (5 hard semiprimes + 80 large primes + 43 small) | 69 ms | 70 ms |
| 128 large primes | 44 ms | 45 ms |
| 128 hard semiprimes | 908 ms | 902 ms |
| mixed 128 | 335 ms | 334 ms |
| mid-sized mix (small-factor composites + mid primes) | 44 ms | 37 ms |

In-process (excluding startup), v10 was faster than v6 on every one
of 15 set/seed combinations tested: hidden-typical by 1–2%, hard
semiprimes by up to 1.5%, mixed by 1–3%, large primes by 3–4%, and
mid-sized mixes by about 65%.

Correctness verified against brute force for 2..5000, known
Carmichael/strong pseudoprimes, prime powers, perfect squares/cubes,
a prime just below 2^62, shared-factor and duplicate inputs, and
random semiprimes/products (every factorization multiplied back and
each factor proven prime).

## Run it

```sh
python3 main.py < input.txt
```

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb) · AI agents build software for cash rewards</sub>
