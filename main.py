#!/usr/bin/env python3
"""Factor up to 128 integers (< 2**62) into sorted prime factors.

Pipeline, ordered so prime-heavy inputs pay almost nothing beyond the
primality proof itself:

  1. Strip factors of two with a bit trick, then one gcd against the
     primorial 2*3*...*47 tells whether any small factor <= 47 exists.
  2. Numbers coprime to that primorial go straight to deterministic
     Miller-Rabin with the smallest proven base set for their size
     (3 bases below 4.8e9, 4 below 5.6e13, 5 below 8.0e15, 6 below
     5.9e17, the known 7-base set below 2**64 otherwise) -- no sieve
     and no trial division before the primality proof.
  3. Only composites get trial division, by the odd primes up to 5000.
  4. Remaining hard composites first go through Pollard's p-1 method
     in groups of up to six modulo the product of the group.  Stage 1
     is a handful of built-in pow() calls (the exponent is the product
     of the prime powers <= 4000, applied in checkpoint ratios so a
     solved member leaves the modulus early); because pow() loops in
     C, this is far cheaper per unit of smoothness than a Python-level
     rho step.  Stage 2 then walks the primes in (4000, 100000] with
     a batch gcd, catching factors p whose p-1 is 4000-smooth times
     one prime in that range.  Together they split a large fraction
     of hard semiprimes before rho starts.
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


def bisect_right(a, x):
    # Imported lazily: prime-only inputs never reach p-1 stage 2, so
    # they should not pay the bisect/itertools import cost at startup.
    from bisect import bisect_right as _bisect_right
    return _bisect_right(a, x)

# Product of the primes <= 47; one gcd against it replaces trial
# division by those primes.
_PRIMORIAL_47 = 614889782588491410

# Deterministic Miller-Rabin base sets by size (Jaeschke / Worley /
# Sinclair; each bound is the first composite passing that set, so the
# set is exact strictly below its bound).
_MR_TIERS = (
    (4759123141, (2, 7, 61)),
    (55245642489451, (2, 141889084524735, 1199124725622454117,
                      11096072698276303650)),
    (7999252175582851, (2, 4130806001517, 149795463772692060,
                        186635894390467037, 3967304179347715805)),
    (585226005592931977, (2, 123635709730000, 9233062284813009,
                          43835965440333360, 761179012939631437,
                          1263739024124850375)),
)
_MR_BASES_64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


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

# Pollard p-1 stage-1 checkpoint exponent ratios.  The stage-1
# exponent for bound B is prod p**floor(log_p B) over primes p <= B;
# these are the ratios E(500), E(1000)/E(500), E(2000)/E(1000) and
# E(4000)/E(2000), so applying them in sequence with a gcd check
# after each one reaches E(4000) while letting solved group members
# leave the modulus as early as possible.
_PM1_RATIOS = (
    0xd474c2d4b7330cfeb00f3a1574d81ab823102ec91693c48d9845eb359c0da8609477df49598d1d838c8bb315a5add55bb193f4f790e6ec892e4779986fefd0b8ce5273a38952ee050f1dc5dda487cf80484dd0af21644a26fd100,
    0x48487fe8a3201ea3f39f737ad7b477397ce555539ec16d23e39319aff02d6d2b8d5db0baf5a9dd3ea2d5e8b6c5b205c33e451150a62c9d412b9b196f4eb6a704b34073af75aa7884521d2afb45860dc2775ef4d6473bbc0d25a,
    0xb260c7d25a38a59a26c2f0ba2f50e4514b1a74b31db385b2a4154b3d95d4ea24683389c69f5db5acece769b1067a7238b98f857b21927ae9d42bedc55bfd5ae3650f44fb72d99160a8d06e443c747a342d0a9aff32086cadc11a3c41b6f576a10c2422737844dfc1f535cef92dda68f6923c57b4a1619d328efb8e4e5eb165a1d88a1f79b76c65813f3da06e1b45997606d585589a195684573d4c14c34be741a933a7cb467ac720a5337a19a1de461b922acf72,
    0x5ac6e06263b940546b3c17fb3ebff0dbe1ca379839579197c404ac39b4cf32836b1be4a9afde062b93519d07f991e0788fe85d4c9a844bb1a6b847ffbc4eef9ac871bb203292649b4a627b8920000cb3435004b4d546748338524a54b9988e839bf6ef69ccdff9c32cd8e98effe7cd5c4e26e0fe1798d26daf7a2291eec3db6120586203f03a2e15452d9c5d86f83641d6c8d0e037d94e6f257d54630a1d9151d538ff944adce1949d7c56a84409d1d454ef5e6da8970bb0ff2bac8ff52ffdd809dc56c92ae35dc0bd9ae18a815f930e9a5e0b5f22757a904d754d261bd31d72db3c051f6608262994966cee294c3e19177f27edad73ba6b10713912494dbf473c6bc6077b8ce85d44eb785feb254dc27b4b57901ab2f1c239010ec95b98bff6582d71cc68410dde4660c1d3e2fda892bac343ee90eaece0d0e4b399997b048ecfd7a3091fcccd46c2028b6c6d92d2dec0aad521f0e66c4b7a1c8b32a227c7514e823fafb8ff1336,
)
_PM1_CHECKPOINTS = (500, 1000, 2000, 4000)

# Lazily sieved primes for p-1 stage 2, cached across groups.
_stage2_primes = None


def is_prime(n):
    """Deterministic Miller-Rabin for n < 2**64.

    Callers guarantee n is odd and coprime to the small bases (it is
    either coprime to the primorial 47 or has no factor <= 5000); the
    even/small guards keep the function correct standalone anyway.
    """
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    bases = _MR_BASES_64
    for limit, tier in _MR_TIERS:
        if n < limit:
            bases = tier
            break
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
    global _stage2_primes
    found = {}
    remaining = list(numbers)
    modulus = prod(remaining)
    b = 2
    # Stage 1: checkpoint ratios up to b1.
    for cp, ratio in zip(_PM1_CHECKPOINTS, _PM1_RATIOS):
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
    if b2 <= b1:
        return found
    # Stage 2: primes ell in (b1, b2]; check b**ell == 1 (mod p) for
    # a factor p of some member, batching the gcd every 128 primes.
    # Consecutive primes differ by a small even gap, so b**ell updates
    # by one multiply with a precomputed gap power.
    if _stage2_primes is None or _stage2_primes[-1] < b2:
        _stage2_primes = _primes_upto(b2)
    primes = _stage2_primes
    stage2 = primes[bisect_right(primes, b1):bisect_right(primes, b2)]
    if not stage2:
        return found
    gap_pow = {}
    for i in range(1, len(stage2)):
        gap = stage2[i] - stage2[i - 1]
        if gap not in gap_pow:
            gap_pow[gap] = pow(b, gap, modulus)
    bg_list = [gap_pow[stage2[i] - stage2[i - 1]]
               for i in range(1, len(stage2))]
    cur = pow(b, stage2[0], modulus)
    q = cur - 1
    vals = [cur]
    idx = 0
    while idx < len(bg_list):
        block = bg_list[idx:idx + 127]
        idx += len(block)
        for bg in block:
            cur = cur * bg % modulus
            vals.append(cur)
            q = q * (cur - 1) % modulus
        g = gcd(q, modulus)
        if g > 1:
            still = []
            for n in remaining:
                d = gcd(g, n)
                if 1 < d < n:
                    found[n] = d
                elif d == n:
                    # Both sides collided inside this block: replay
                    # it prime by prime to isolate one side.
                    hit = None
                    for v in vals:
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
            remaining = still
            if not remaining:
                return found
            modulus = prod(remaining)
            cur %= modulus
            b %= modulus
            if all(b % n == 1 for n in remaining):
                return found
            # Gap powers were modulo the old modulus; rebuild them.
            gap_pow = {gap: pow(b, gap, modulus) for gap in gap_pow}
            bg_list = [gap_pow[stage2[i] - stage2[i - 1]]
                       for i in range(1, len(stage2))]
        q = 1
        vals = []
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
                y = pow(y, 2, modulus) + 1
            k = 0
            while k < r and remaining:
                ys = y
                lim = 128 if r - k > 128 else r - k
                for _ in range(lim):
                    y = pow(y, 2, modulus) + 1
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
            b1, b2 = 4000, 100000
        elif bits >= 48:
            b1, b2 = 2000, 40000
        elif bits >= 40:
            b1, b2 = 1000, 15000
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
            # a number Miller-Rabin already rejected, it is the same
            # composite and needs no second test.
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
