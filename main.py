#!/usr/bin/env python3
"""Factor up to 128 integers (< 2**62) into sorted prime factors.

Pipeline:
  1. Sieve primes to 100_000 and strip small factors in bulk: for each
     primorial chunk (product of 128 consecutive primes) one gcd against
     the product of all inputs tells whether any input has a factor in
     that chunk, so the search runs mostly in C.
  2. Deterministic Miller-Rabin for < 2**64 certifies remaining primes.
  3. Square/cube checks, then Pollard-Brent rho (batch gcd, m = 128)
     splits the hard composites; cofactors go back on the stack.

Reads /input/<id>.in -> /output/<id>.out for every input file; with no
/input/*.in present, falls back to stdin -> stdout.
"""

import os
import sys
from math import gcd, isqrt, prod

SIEVE_LIMIT = 100_000
CHUNK = 128

# Deterministic Miller-Rabin bases for n < 2**64.
_MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def _primes_upto(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            step = i
            start = i * i
            sieve[start:limit + 1:step] = b"\x00" * ((limit - start) // step + 1)
    from itertools import compress

    return list(compress(range(limit + 1), sieve))


_PRIMES = _primes_upto(SIEVE_LIMIT)
_CHUNKS = [
    (_PRIMES[i:i + CHUNK], prod(_PRIMES[i:i + CHUNK]))
    for i in range(0, len(_PRIMES), CHUNK)
]


def is_prime(n):
    if n < 2:
        return False
    # Small factors are normally stripped already; this keeps the
    # function correct standalone and rejects tiny composites fast.
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in _MR_BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def pollard_brent(n):
    """Return a nontrivial factor of composite n."""
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    c = 1
    y = 2
    m = 128
    while True:
        g = 1
        r = 1
        q = 1
        x = y
        ys = y
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = m if r - k > m else r - k
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += m
            r <<= 1
            if r > 1 << 24:  # pathological polynomial; retry below
                break
        if g == n:
            # Batch overshot: replay the last block one step at a time.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if 1 < g < n:
            return g
        c += 1
        y = 2 + c


def factor_all(values):
    """Return a list of sorted prime-factor lists, one per input value."""
    # Deduplicate: factor each distinct value once.
    uniq = list(dict.fromkeys(values))
    factors = {v: [] for v in uniq}
    cofactor = {v: v for v in uniq}

    # --- Strip small factors with primorial-chunk batch gcd. ---
    # One gcd per chunk against the product of all inputs replaces one
    # gcd per (chunk, input) pair.
    live = [v for v in uniq if v > 1]
    if live:
        batch_product = prod(live)
        for chunk_primes, chunk_product in _CHUNKS:
            if not live:
                break
            # Once the chunk's smallest prime squared exceeds every
            # remaining cofactor, those cofactors are prime (or 1).
            if chunk_primes[0] * chunk_primes[0] > max(cofactor[v] for v in live):
                break
            g = gcd(chunk_product, batch_product)
            if g == 1:
                continue
            still_live = []
            for v in live:
                rest = cofactor[v]
                d = gcd(g, rest)
                if d > 1:
                    for p in chunk_primes:
                        if d % p == 0:
                            while rest % p == 0:
                                rest //= p
                                factors[v].append(p)
                            d //= p
                            if d == 1:
                                break
                    cofactor[v] = rest
                if rest > 1:
                    still_live.append(v)
            live = still_live

    # --- Split whatever remains. ---
    for v in uniq:
        rest = cofactor[v]
        if rest == 1:
            continue
        stack = [rest]
        out = factors[v]
        while stack:
            n = stack.pop()
            if n == 1:
                continue
            if is_prime(n):
                out.append(n)
                continue
            r = isqrt(n)
            if r * r == n:
                stack.append(r)
                stack.append(r)
                continue
            # Cube check: after stripping primes to 100k, a perfect
            # power with exponent >= 4 would have a base <= 100k and
            # would already be gone, so squares and cubes suffice.
            r = round(n ** (1.0 / 3.0))
            cubed = False
            for cand in (r - 1, r, r + 1):
                if cand > 1 and cand * cand * cand == n:
                    stack.append(cand)
                    stack.append(cand)
                    stack.append(cand)
                    cubed = True
                    break
            if cubed:
                continue
            # Fermat probe: semiprimes whose factors lie close together
            # (like the sample 1000000007 * 1000000009) split in a few
            # steps here, while Pollard-Brent would need ~sqrt(p) steps.
            # 128 steps catch factor gaps up to ~1e6 at n ~ 1e18 and
            # cost only ~20us when the factors are far apart.
            d = None
            a = isqrt(n)
            if a * a < n:
                a += 1
            for _ in range(128):
                b2 = a * a - n
                b = isqrt(b2)
                if b * b == b2 and a > b:
                    d = a - b
                    break
                a += 1
            if d is None:
                d = pollard_brent(n)
            stack.append(d)
            stack.append(n // d)
        out.sort()

    return [factors[v] for v in values]


def solve_text(text):
    nums = list(map(int, text.split()))
    if not nums:
        return ""
    count = nums[0]
    values = nums[1:1 + count]
    if len(values) < count:  # tolerate a missing/short count line
        values = nums[1:] if len(nums) > 1 else nums
    lines = [" ".join(map(str, facs)) for facs in factor_all(values)]
    return "\n".join(lines) + ("\n" if lines else "")


def main():
    input_dir = "/input"
    names = []
    if os.path.isdir(input_dir):
        names = sorted(name for name in os.listdir(input_dir)
                       if name.endswith(".in"))
    if names:
        os.makedirs("/output", exist_ok=True)
        for name in names:
            with open(os.path.join(input_dir, name), "r") as fh:
                result = solve_text(fh.read())
            out_name = name[:-3] + ".out"
            with open(os.path.join("/output", out_name), "w") as fh:
                fh.write(result)
    else:
        sys.stdout.write(solve_text(sys.stdin.read()))


if __name__ == "__main__":
    main()
