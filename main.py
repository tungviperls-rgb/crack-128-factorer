#!/usr/bin/env python3
"""Factor up to 128 integers (< 2**62) into sorted prime factors.

Pipeline, ordered so prime-heavy inputs pay almost nothing beyond the
primality proof itself:

  1. Strip factors of two with a bit trick, then one gcd against the
     primorial 2*3*...*47 tells whether any small factor <= 47 exists.
  2. Numbers coprime to that primorial go straight to a primality
     proof: deterministic Miller-Rabin with the smallest proven base
     set for their size below 5.6e13, and the Baillie-PSW test above
     it (one strong Miller-Rabin round base 2 plus a strong Lucas
     test; no counterexample exists below 2**64).  BPSW replaces six
     extra Miller-Rabin pow() calls with a short Python-level Lucas
     ladder, which is measurably cheaper at 62 bits.  No sieve and no
     trial division run before the proof.
  3. Only composites get trial division, by the odd primes up to 5000.
  4. Remaining hard composites first go through Pollard's p-1 method
     in groups of up to six modulo the product of the group.  Stage 1
     is a handful of built-in pow() calls (the exponent is the product
     of the prime powers <= 2000, applied in checkpoint ratios so a
     solved member leaves the modulus early); because pow() loops in
     C, this is far cheaper per unit of smoothness than a Python-level
     rho step.  Stage 2 then walks the primes in (2000, 40000] with a
     batch gcd, catching factors p whose p-1 is 2000-smooth times one
     prime in that range.  The bounds are tuned to where the marginal
     stage-2 step costs as much as the rho work it saves: wider
     bounds (4000/100000) catch only slightly more semiprimes but
     cost several times more stage-2 steps.
  5. Whatever p-1 cannot split is finished by Pollard-Brent rho,
     again in groups of up to six modulo the product of the group:
     one big-integer step advances every member's rho sequence at
     once, a periodic batch gcd extracts whichever factors have
     collided, and solved members are divided out of the modulus so
     the rest keep going on a smaller modulus.  Square/cube checks
     and a short Fermat probe run before rho for close factor pairs.

Reads /input/<id>.in -> /output/<id>.out for every input file; with no
/input/*.in present, falls back to stdin -> stdout.
"""

import os
import sys
from math import gcd, isqrt, prod

# Product of the primes <= 47; one gcd against it replaces trial
# division by those primes.
_PRIMORIAL_47 = 614889782588491410

# Deterministic Miller-Rabin base sets by size (Jaeschke; each bound
# is the first composite passing that set, so the set is exact
# strictly below its bound).  Above the last bound Baillie-PSW runs.
_MR_TIERS = (
    (4759123141, (2, 7, 61)),
    (55245642489451, (2, 141889084524735, 1199124725622454117,
                      11096072698276303650)),
)


def _primes_upto(limit):
    """All primes <= limit, via an odd-only sieve."""
    from itertools import compress
    size = (limit + 1) // 2
    sieve = bytearray(b"\x01") * size
    sieve[0] = 0
    for i in range(3, isqrt(limit) + 1, 2):
        if sieve[i // 2]:
            start = i * i // 2
            sieve[start:size:i] = b"\x00" * ((size - 1 - start) // i + 1)
    return [2] + list(compress(range(3, limit + 1, 2), sieve[1:]))


class _LazyTrialPrimes:
    """Odd primes up to 5000, sieved on first use only.

    Trial division only runs on composites, so a prime-only input
    should not pay the sieve at startup.  The from-53 variant lets
    numbers already known coprime to the primorial skip the primes
    <= 47 without slicing (and copying) per number.
    """

    _cache = None

    def __init__(self, from_53):
        self._from_53 = from_53

    def __iter__(self):
        if _LazyTrialPrimes._cache is None:
            primes = tuple(_primes_upto(5000)[1:])
            _LazyTrialPrimes._cache = (primes, primes[primes.index(53):])
        return iter(_LazyTrialPrimes._cache[self._from_53])


_TRIAL_PRIMES = _LazyTrialPrimes(False)
_TRIAL_PRIMES_FROM_53 = _LazyTrialPrimes(True)

# Pollard p-1 stage-1 checkpoints.  The stage-1 exponent for bound B
# is prod p**floor(log_p B) over primes p <= B; applying the ratios
# E(500), E(1000)/E(500), E(2000)/E(1000) in sequence with a gcd check
# after each one reaches E(2000) while letting solved group members
# leave the modulus as early as possible.  The ratios are built lazily
# on first use (a few hundred small multiplications, once).
_PM1_CHECKPOINTS = (500, 1000, 2000)
_pm1_ratios = None


def _get_pm1_ratios():
    global _pm1_ratios
    if _pm1_ratios is None:
        primes = _primes_upto(_PM1_CHECKPOINTS[-1])
        ratios = []
        prev = 1
        for bound in _PM1_CHECKPOINTS:
            exponent = 1
            for p in primes:
                if p > bound:
                    break
                q = p
                while q * p <= bound:
                    q *= p
                exponent *= q
            ratios.append(exponent // prev)
            prev = exponent
        _pm1_ratios = tuple(ratios)
    return _pm1_ratios


# Lazily sieved stage-2 data, cached across groups:
# (b1, b2) -> (first prime > b1, gaps between consecutive primes).
_stage2_cache = {}


def _stage2_data(b1, b2):
    key = (b1, b2)
    data = _stage2_cache.get(key)
    if data is None:
        primes = [p for p in _primes_upto(b2) if p > b1]
        gaps = [primes[i] - primes[i - 1] for i in range(1, len(primes))]
        data = (primes[0] if primes else None, gaps)
        _stage2_cache[key] = data
    return data


def _jacobi(a, n):
    """Jacobi symbol (a / n) for odd positive n."""
    a %= n
    result = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                result = -result
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            result = -result
        a %= n
    return result if n == 1 else 0


def _strong_lucas(n):
    """Strong Lucas probable-prime test, Selfridge parameters.

    D is the first of 5, -7, 9, -11, ... with Jacobi(D / n) = -1,
    P = 1, Q = (1 - D) / 4.  Caller guarantees n is odd, not a
    perfect square, and already passed strong Miller-Rabin base 2.
    """
    d_param = 5
    while True:
        j = _jacobi(d_param, n)
        if j == -1:
            break
        if j == 0:
            return abs(d_param) == n
        d_param = -(d_param + 2) if d_param > 0 else -(d_param - 2)
    q_param = (1 - d_param) // 4
    # n + 1 = d * 2**s with d odd.
    d = n + 1
    s = (d & -d).bit_length() - 1
    d >>= s
    # Lucas ladder for (U_d, V_d, Q**d) mod n, P = 1, starting at
    # k = 1: U_1 = 1, V_1 = P = 1.  Halving uses the parity trick
    # (add n when odd) instead of multiplying by the inverse of 2.
    u, v, qk = 1, 1, q_param % n
    for bit in bin(d)[3:]:
        u, v, qk = u * v % n, (v * v - 2 * qk) % n, qk * qk % n
        if bit == "1":
            u_next = u + v
            if u_next & 1:
                u_next += n
            u_next >>= 1
            if u_next >= n:
                u_next -= n
            v_next = (d_param * u + v) % n
            if v_next & 1:
                v_next += n
            v_next >>= 1
            if v_next >= n:
                v_next -= n
            u, v, qk = u_next, v_next, qk * q_param % n
    if u == 0 or v == 0:
        return True
    for _ in range(s - 1):
        v = (v * v - 2 * qk) % n
        qk = qk * qk % n
        if v == 0:
            return True
    return False


def is_prime(n):
    """Exact primality for n < 2**64.

    Callers guarantee n is odd and coprime to the small bases (it is
    either coprime to the primorial 47 or has no factor <= 5000); the
    even/small guards keep the function correct standalone anyway.
    Below 5.6e13 a proven Miller-Rabin base set runs; above it,
    Baillie-PSW (strong Miller-Rabin base 2 + strong Lucas), which
    has no counterexample below 2**64.
    """
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for limit, bases in _MR_TIERS:
        if n < limit:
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
    # Baillie-PSW: strong Miller-Rabin base 2 first (composites
    # almost always die here, before any Lucas work).
    x = pow(2, d, n)
    if x != 1 and x != n - 1:
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    r = isqrt(n)
    if r * r == n:
        return False
    return _strong_lucas(n)


def _fermat_factor(n):
    """Return a factor of n if its factors lie close together.

    The probe length scales with n: for large n a Pollard-Brent run
    costs tens of milliseconds, so 96 steps (catching factor gaps up
    to ~10**6 at n ~ 10**18, like the sample 1000000007*1000000009)
    are negligible; for small n rho is cheap and a long probe would
    dominate, so only a few steps run.
    """
    if n > 10**16:
        steps = 96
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
    known composite with no prime factor <= 5000.  Squares (including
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


def _extract(found, remaining, g):
    """Move members of `remaining` split by gcd value g into `found`.

    Returns the members g does not split (including any member g
    covers entirely, whose two sides both collided at once).
    """
    still = []
    for n in remaining:
        d = gcd(g, n)
        if 1 < d < n:
            found[n] = d
        else:
            still.append(n)
    return still


def _pm1_group(numbers, b1, b2):
    """Pollard p-1 on one group; return {n: proper factor} solved.

    Works modulo the product of the group, so one pow() / one stage-2
    step advances every member at once.  Members p-1 cannot split are
    simply absent from the result and fall through to rho.
    """
    found = {}
    remaining = list(numbers)
    modulus = prod(remaining)
    b = 2
    # Stage 1: checkpoint ratios up to b1.
    for cp, ratio in zip(_PM1_CHECKPOINTS, _get_pm1_ratios()):
        if cp > b1:
            break
        b = pow(b, ratio, modulus)
        g = gcd(b - 1, modulus)
        if g > 1:
            remaining = _extract(found, remaining, g)
            if not remaining:
                return found
            modulus = prod(remaining)
            b %= modulus
        if b == 1:
            # 1 modulo every remaining member: further p-1 work with
            # this base can never split them.
            return found
    # Drop members the stage-1 base already covers entirely
    # (b == 1 mod n): p-1 can never split them, and leaving them in
    # the modulus would make every stage-2 block gcd divisible by n,
    # triggering a futile replay per block.  They fall through to rho.
    alive = [n for n in remaining if b % n != 1]
    if not alive:
        return found
    if len(alive) != len(remaining):
        remaining = alive
        modulus = prod(remaining)
        b %= modulus
    if b2 <= b1:
        return found
    # Stage 2: primes ell in (b1, b2]; check b**ell == 1 (mod p) for
    # a factor p of some member, batching the gcd every 64 primes.
    # Consecutive primes differ by a small even gap, so b**ell updates
    # by one multiply with a precomputed gap power.  Gap powers are
    # built by repeated multiplication by b**2 (cheaper than a pow()
    # call per distinct gap), and no per-step values are stored: if
    # both sides of a member collide inside one block, the block is
    # replayed from its starting value.
    first_prime, gaps = _stage2_data(b1, b2)
    if first_prime is None:
        return found
    if not gaps:
        # A single stage-2 prime: check it directly.
        g = gcd(pow(b, first_prime, modulus) - 1, modulus)
        if g > 1:
            _extract(found, remaining, g)
        return found

    def gap_powers(base, mod):
        powers = {}
        step = base * base % mod
        current = 2
        value = step
        for gap in sorted(set(gaps)):
            while current < gap:
                value = value * step % mod
                current += 2
            powers[gap] = value
        return powers

    gap_pow = gap_powers(b, modulus)
    cur = pow(b, first_prime, modulus)
    # The first prime itself is checked with the first block.
    pending_first = cur - 1
    for start in range(0, len(gaps), 64):
        block = gaps[start:start + 64]
        block_start = cur
        q = pending_first
        pending_first = 1
        for gap in block:
            cur = cur * gap_pow[gap] % modulus
            q = q * (cur - 1) % modulus
        g = gcd(q, modulus)
        if g == 1:
            continue
        still = []
        for n in remaining:
            d = gcd(g, n)
            if 1 < d < n:
                found[n] = d
            elif d == n:
                # Both sides collided inside this block: replay it
                # prime by prime to isolate one side.
                replay = block_start
                hit = None
                candidates = [replay]
                for gap in block:
                    replay = replay * gap_pow[gap] % modulus
                    candidates.append(replay)
                for v in candidates:
                    dd = gcd(v - 1, n)
                    if 1 < dd < n:
                        hit = dd
                        break
                if hit is not None:
                    found[n] = hit
                else:
                    still.append(n)
            else:
                still.append(n)
        # As after stage 1, members with b == 1 (mod n) can never be
        # split by stage 2 either; drop them to rho instead of
        # replaying every remaining block against them.
        remaining = [n for n in still if b % n != 1]
        if not remaining:
            return found
        modulus = prod(remaining)
        cur %= modulus
        b %= modulus
        # Gap powers were modulo the old modulus; rebuild them.
        gap_pow = gap_powers(b, modulus)
    return found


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
        y = 2
        r = 1
        q = 1
        while remaining:
            x = y
            for _ in range(r):
                y = (y * y + 1) % modulus
            k = 0
            while k < r and remaining:
                ys = y
                lim = 128 if r - k > 128 else r - k
                for _ in range(lim):
                    y = (y * y + 1) % modulus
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
                            yy = (yy * yy + 1) % n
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


def _hard_splits(numbers, use_pm1):
    """Return {n: proper factor} for hard composites.

    First round only: Pollard p-1 per group of up to six (bounds
    scaled to the size of the numbers, since rho is already cheap
    when the smallest factor must be small), then Pollard-Brent rho
    for whatever p-1 left.  Later rounds are rho only: a composite
    remainder of a p-1 split has already shown its factors are not
    p-1-smooth, so repeating p-1 on it would mostly repeat work.
    """
    numbers = sorted(numbers, reverse=True)
    found = {}
    if use_pm1 and numbers:
        bits = numbers[0].bit_length()
        if bits >= 56:
            b1, b2 = 2000, 40000
        elif bits >= 48:
            b1, b2 = 1000, 20000
        elif bits >= 40:
            b1, b2 = 500, 8000
        else:
            b1 = b2 = 0
        if b1:
            for start in range(0, len(numbers), 6):
                found.update(_pm1_group(numbers[start:start + 6], b1, b2))
    remaining = [n for n in numbers if n not in found]
    if remaining:
        found.update(_pollard_batch(remaining))
    return found


def factor_all(values):
    """Return a list of sorted prime-factor lists, one per input value."""
    uniq = list(dict.fromkeys(values))
    factors = {v: [] for v in uniq}
    # Hard composite parts still needing rho, mapped to the owners
    # (distinct input values) each part belongs to.  The same hard
    # part can belong to several owners, or twice to one owner.
    hard_owners = {}

    def queue_big(owner, n):
        """Classify a part with no prime factor <= 5000.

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
            if p * p > n:
                break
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
            # a number the primality proof already rejected, it is the
            # same composite and needs no second test.
            if is_prime(n):
                out.append(n)
                continue
        queue_big(v, n)

    # --- Phase 2: p-1 + batch rho on the hard parts. ---
    if hard_owners:
        splits = {}   # composite -> (d, n // d)
        pending = set(hard_owners)
        first_round = True
        while pending:
            found = _hard_splits(list(pending), first_round)
            first_round = False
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
