#!/usr/bin/env python3
"""Factor up to 128 integers (< 2**62) into sorted prime factors.

Pipeline, ordered so prime-heavy inputs pay almost nothing beyond the
primality proof itself:

  1. Strip factors of two with a bit trick, then one gcd against the
     primorial 2*3*...*47 tells whether any small factor <= 47 exists.
  2. Numbers coprime to that primorial go straight to deterministic
     Miller-Rabin (5 prime bases below 2152302898747, the known 7-base
     set below 2**64 otherwise) -- no sieve, no trial division first.
  3. Only composites get trial division by the odd primes up to 1000.
  4. Remaining hard composites are split by Pollard-Brent rho.  When
     several hard numbers are present they are factored simultaneously
     in groups of up to six modulo the product of the group: one
     big-integer step advances the rho sequence for every member at
     once, a periodic batch gcd extracts whichever factors have
     collided, and solved members are divided out of the modulus so
     the rest keep going on a smaller modulus.  Square/cube checks and
     a short Fermat probe run before rho for close factor pairs.

Reads /input/<id>.in -> /output/<id>.out for every input file; with no
/input/*.in present, falls back to stdin -> stdout.
"""

import os
import sys
from math import gcd, isqrt, prod

# Product of the primes <= 47; one gcd against it replaces trial
# division by those primes.
_PRIMORIAL_47 = 614889782588491410

# Deterministic Miller-Rabin base sets.  Testing 2, 3, 5, 7, 11 is
# exact below 2152302898747 (the smallest strong pseudoprime to those
# bases); the 7-base set is exact below 2**64.
_MR_SMALL = (2, 3, 5, 7, 11)
_MR_SMALL_LIMIT = 2152302898747
_MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def _odd_primes_upto(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(3, isqrt(limit) + 1, 2):
        if sieve[i]:
            step = 2 * i
            start = i * i
            sieve[start:limit + 1:step] = b"\x00" * (
                (limit - start) // step + 1)
    return tuple(i for i in range(3, limit + 1, 2) if sieve[i])


# Odd primes up to 1000, for trial-dividing composites only.  The
# second tuple lets numbers already known coprime to the primorial
# skip the primes <= 47 without slicing (and copying) per number.
_TRIAL_PRIMES = _odd_primes_upto(1000)
_TRIAL_PRIMES_FROM_53 = _TRIAL_PRIMES[_TRIAL_PRIMES.index(53):]


def is_prime(n):
    """Deterministic Miller-Rabin for n < 2**64.

    Callers guarantee n is odd and coprime to the small bases (it is
    either coprime to the primorial 47 or has no factor <= 1000); the
    even/small guards keep the function correct standalone anyway.
    """
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    bases = _MR_SMALL if n < _MR_SMALL_LIMIT else _MR_BASES
    for a in bases:
        if a >= n:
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


def _fermat_factor(n):
    """Return a factor of n if its factors lie close together.

    The probe length scales with n: for large n a Pollard-Brent run
    costs tens of milliseconds, so 128 steps (catching factor gaps up
    to ~10**6 at n ~ 10**18, like the sample 1000000007*1000000009)
    are negligible; for small n rho is cheap and a long probe would
    dominate, so only a few steps run.
    """
    if n > 10**16:
        steps = 128
    elif n > 10**12:
        steps = 32
    else:
        steps = 8
    a = isqrt(n)
    if a * a < n:
        a += 1
    for _ in range(steps):
        b2 = a * a - n
        b = isqrt(b2)
        if b * b == b2 and a > b:
            return a - b
        a += 1
    return None


def _easy_split(n):
    """Split n without rho if possible.

    Returns a proper factor, or None if n needs Pollard-Brent.  n is
    known composite with no prime factor <= 1000.  Squares (including
    even powers) and cubes are split directly; an odd power >= 5 has
    a base below 2**13, which rho finds in a few dozen steps.
    """
    r = isqrt(n)
    if r * r == n:
        return r
    r = round(n ** (1.0 / 3.0))
    for cand in (r - 1, r, r + 1):
        if cand > 1 and cand * cand * cand == n:
            return cand
    return _fermat_factor(n)


def pollard_brent(n, c_start=1):
    """Return a nontrivial factor of composite n (single modulus)."""
    c = c_start
    y = 2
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
                lim = 128 if r - k > 128 else r - k
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 128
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


def _pollard_batch(numbers):
    """Return {n: proper factor} for a list of hard composites.

    Numbers are factored in groups of up to six modulo the product of
    the group, so each Python-level rho step advances up to six
    sequences at once.  A batch gcd every 128 detection steps extracts
    the factors that have collided; solved members leave the modulus.
    Any member the batch cannot isolate (both of its factors collided
    inside one block, or a pathological polynomial) falls back to the
    single-modulus rho, so the result is always a proper factor.
    """
    out = {}
    # Largest first: similar-sized numbers share a group, so no group
    # waits on one much harder member than the rest.
    numbers = sorted(numbers, reverse=True)
    for start in range(0, len(numbers), 6):
        remaining = numbers[start:start + 6]
        if len(remaining) == 1:
            n = remaining[0]
            out[n] = pollard_brent(n)
            continue
        modulus = prod(remaining)
        c = 1
        y = 2
        r = 1
        q = 1
        while remaining:
            x = y
            for _ in range(r):
                y = (y * y + c) % modulus
            k = 0
            while k < r and remaining:
                ys = y
                lim = 128 if r - k > 128 else r - k
                for _ in range(lim):
                    y = (y * y + c) % modulus
                    q = q * (x - y) % modulus
                g = gcd(q, modulus)
                k += 128
                if g == 1:
                    continue
                still = []
                for n in remaining:
                    d = gcd(g, n)
                    if 1 < d < n:
                        out[n] = d
                    elif d == n:
                        # Both factors collided inside the accumulated
                        # product: replay the last block modulo n
                        # alone to isolate one of them.
                        yy = ys % n
                        xx = x % n
                        dd = 1
                        for _ in range(lim):
                            yy = (yy * yy + c) % n
                            dd = gcd(xx - yy, n)
                            if dd != 1:
                                break
                        if 1 < dd < n:
                            out[n] = dd
                        else:
                            out[n] = pollard_brent(n, c_start=2)
                    else:
                        still.append(n)
                remaining = still
                if remaining:
                    modulus = prod(remaining)
                    y %= modulus
                    x %= modulus
                    q = 1
            r <<= 1
            if r > 1 << 21 and remaining:
                # Far beyond the expected collision time for factors
                # below 2**31; finish the stragglers individually.
                for n in remaining:
                    out[n] = pollard_brent(n, c_start=2)
                remaining = []
    return out


def factor_all(values):
    """Return a list of sorted prime-factor lists, one per input value."""
    uniq = list(dict.fromkeys(values))
    factors = {v: [] for v in uniq}
    # Hard composite parts still needing rho, mapped to the owners
    # (distinct input values) each part belongs to.  The same hard
    # part can belong to several owners, or twice to one owner.
    hard_owners = {}

    def queue_big(owner, n):
        """Classify a part with no prime factor <= 1000.

        Primes go straight to the owner's factor list; easy splits
        recurse; the rest is queued for batch rho.
        """
        stack = [n]
        while stack:
            m = stack.pop()
            if m == 1:
                continue
            if is_prime(m):
                factors[owner].append(m)
                continue
            d = _easy_split(m)
            if d is not None and 1 < d < m:
                stack.append(d)
                stack.append(m // d)
            else:
                hard_owners.setdefault(m, []).append(owner)

    # --- Phase 1: small factors and primality, per distinct value. ---
    for v in uniq:
        out = factors[v]
        n = v
        if n % 2 == 0:
            twos = (n & -n).bit_length() - 1
            out.extend([2] * twos)
            n >>= twos
            if n == 1:
                continue
        known_composite = False
        if gcd(n, _PRIMORIAL_47) == 1:
            if is_prime(n):
                out.append(n)
                continue
            known_composite = True
            trial = _TRIAL_PRIMES_FROM_53
        else:
            trial = _TRIAL_PRIMES
        stripped = False
        for p in trial:
            if n % p == 0:
                stripped = True
                while n % p == 0:
                    n //= p
                    out.append(p)
                if n == 1:
                    break
        if n == 1:
            continue
        if stripped or not known_composite:
            # The cofactor may be prime; if nothing was stripped from
            # a number Miller-Rabin already rejected, it is the same
            # composite and needs no second test.
            if is_prime(n):
                out.append(n)
                continue
        queue_big(v, n)

    # --- Phase 2: batch rho on the hard parts, resolving splits. ---
    if hard_owners:
        splits = {}   # composite -> (d, n // d)
        pending = set(hard_owners)
        while pending:
            found = _pollard_batch(list(pending))
            next_pending = set()
            for n, d in found.items():
                splits[n] = (d, n // d)
                stack = [d, n // d]
                while stack:
                    m = stack.pop()
                    if m == 1 or m in splits or is_prime(m):
                        continue
                    dd = _easy_split(m)
                    if dd is not None and 1 < dd < m:
                        splits[m] = (dd, m // dd)
                        stack.append(dd)
                        stack.append(m // dd)
                    else:
                        next_pending.add(m)
            pending = next_pending - splits.keys()

        resolved = {}

        def resolve(n):
            """Prime factors of a hard part, memoized over the split tree."""
            if n in resolved:
                return resolved[n]
            if n not in splits:  # prime leaf
                return [n]
            d, e = splits[n]
            result = resolve(d) + resolve(e)
            resolved[n] = result
            return result

        for n, owners in hard_owners.items():
            primes = resolve(n)
            for owner in owners:
                factors[owner].extend(primes)

    for v in uniq:
        if len(factors[v]) > 1:
            factors[v].sort()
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
