#!/usr/bin/env python3
"""Factor up to 128 integers (< 2**62) into sorted prime factors.

Pipeline: strip small factors with primorial gcds (deeper, to
10000, in one batch gcd when many inputs are mid-sized); exact
primality below 2**64 (deterministic Miller-Rabin tiers, then
Baillie-PSW); hard composites split in balanced CRT batches of
up to six via a cube/Fermat probe, Pollard p-1 (stage 1 on
subgroups of at most three, residues recombined with CRT, stage 2
walking prime gaps), and Brent Pollard rho with batch gcd.

Reads /input/<id>.in -> /output/<id>.out for every input file;
with no /input/*.in present, falls back to stdin -> stdout.  The
first integer is the count N, followed by N integers; each output
line lists the prime factors in ascending order, space-separated.
"""

import os
import sys
from math import gcd, isqrt, prod


def _primes_upto(limit):
    """All primes <= limit, via an odd-only sieve."""
    size = (limit + 1) // 2
    sieve = bytearray(b"\x01") * size
    sieve[0] = 0
    for i in range(3, isqrt(limit) + 1, 2):
        if sieve[i // 2]:
            start = i * i // 2
            sieve[start:size:i] = b"\x00" * ((size - 1 - start) // i + 1)
    return [2] + [i for i in range(3, limit + 1, 2) if sieve[i // 2]]


_SMALL_PRIMES = _primes_upto(1000)
_PRIMORIAL = prod(_SMALL_PRIMES)

# Deterministic Miller-Rabin base sets by size (each bound is the
# first composite passing that set, so the set is exact strictly
# below its bound).  Above the last bound Baillie-PSW runs.
_MR_TIERS = (
    (4759123141, (2, 7, 61)),
    (55245642489451, (2, 141889084524735, 1199124725622454117,
                      11096072698276303650)),
)

# Pollard p-1 bounds by batch size in bits: (min_bits, B1, B2).
# Rho is already cheap when the smallest factor must be small, so
# batches below 40 bits skip p-1 entirely, and medium batches get
# narrower bounds instead of paying a full stage-2 walk per batch.
_PM1_BOUNDS = ((56, 3000, 100000), (48, 1000, 20000), (40, 500, 8000))
_GROUP = 6
_RHO_BATCH = 128
_FERMAT_STEPS = 24

# Compressed p-1 stage data, decoded lazily on first use so that
# prime-only inputs never pay for it: the prime gaps between
# consecutive primes in (500, 100000] as bytes of gap // 2 + 35
# (9496 bytes; the stage-2 walk for each bound pair is a slice of
# it), followed by the four stage-1 checkpoint ratios for B1 = 3000
# (checkpoints 500, 1000, 2000, 3000; the ratios multiply to
# lcm(1..3000), and smaller B1 values reuse prefixes) as big-endian
# bytes of lengths 91, 90, 180, 182.
_STAGE_BLOB = (
    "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"
    "hXJuO+36i/YKW2qxyik5pww0GNK3LJYuXy4ISKqHb2OzUwyvPjCLljIHDNgiC4AnIrk/eE46Vf0i0P5JiMq3ODDJo8/ttAUKxDug"
    "NxOnrvCLQ6ZxTeXLKxyFzHTVwjOxVWNS82lcjmXWW44BmcvFqWvLaUPiDj5+VmqwNbrfLscutLPN9zi2OAsdgscu4JiBVBjS2srA"
    "8IsTtOhBmVKdE/7PygS5Ari4jUhaRX0u5n6HcycOc+BjHx4lNR2CfxkVyhMniWNel2+pzHwoI3lBAO0l9fdKPJ/TdiCM1kQ4ZMUJ"
    "v3CvYs+cy+v+K3x7JvXg1W6Vb2h4tIrv7EBpRnBHzgvAxIqxEuchPl/jaN6+yxwgfdiIiN4R7hY2t2qgJ/Mgowl1Pvjbwgbi5iEd"
    "/DqSLPbgk3iOMHxYIglI1U+fevpw2t7Zfd96yn/dcvaLr/zbP50/9bG3XbjrRV/Yf+4dv/bRh9/wk6e+7jvX/8UDn9/+5N3zPXu+"
    "fNbdR5/w0iueefEnr3vkj294w49+ePg1/9rs3L5+/OoZ//GlVzz8otf+z9P2f/mw/zzq5L/+gwee8rT9b/zRm6efePSEHd9d3/aa"
    "U/e+4zNnnbXjsaMePH7H/MYfP/WfH/z7z33x8PfveednHx3Ovfqilx/z64tHXnbkYa/61EPPvvP2t3/nW797yWnLQ3Z+d8+BP3vh"
    "sQ++/0PnnPel5o++/eLf2nv3Rx/c88HzPvHgnu133xj+8fG78hmPvOy057z6jp+/46oPvuvI03Zf/9Cj1QWLN9170yv+7tbHvnHh"
    "7c/Yd+n2nW+56jXHXrfvmw/1//bxl/9wz9fP/5mTv3/pF9523nvuv/jkXa/etxwOu/HH06EX3XbPc3ad9OEnLrvlp6rn77385K/c"
    "88TqM/87PHzBf1+36+wP3fLKd07Xfv/al5x7+/m3fP7Nz7viIxedf+UJu2+++LkvvOGyZ3zuqnNuPPpX95+9+/QjPnbaN0567+LA"
    "p0/Z94lj3r3Yd/Qt/3LKc6/r7rv05y6899Zd4b7fufffw3vuvOKtl//++x445XvhlK8c87Vrf/btv/BL4wsO3/PMj/zmx84+kP7q"
    "937l2S/582e9/p8eqO665gc3HfX4uZdfGO+76ebHj73rVfu//fSP/+He99170Ssv+IeT9rxpx9eu/ctjP3vI1fcfOOK919x56A3n"
    "nvknZ95z9YdPveSwS44+/dAjX/r8p6zOuPNTT7/3hu/99qXnHLH3A7vf+oEbn/jiZfd//Xk/eMtrv3nUga8+eMjerf2//I5b77s5"
    "X/bp33jWbXsPvO5vrtm3441nXvSus4648vXT/wFMEt0h"
)

# Stage-2 slices of the master gap bytes per bound pair:
# (B1, B2) -> (first prime > B1, gap start, gap end).
_STAGE2_SLICES = {
    (500, 8000): (503, 0, 911),
    (1000, 20000): (1009, 73, 2166),
    (3000, 100000): (3001, 335, 9496),
}
_stage_data = None


def _get_stage_data():
    """Decode the compressed stage data once, on first use.

    Returns (ratios_by_b1, gaps_by_bounds) where gaps_by_bounds
    maps (B1, B2) to (first_prime, encoded_gaps, distinct_bytes).
    """
    global _stage_data
    if _stage_data is None:
        from binascii import a2b_base64
        from zlib import decompress

        raw = decompress(a2b_base64(_STAGE_BLOB))
        master_gaps = raw[:9496]
        ratio_bytes = raw[9496:]
        ratios = []
        pos = 0
        for length in (91, 90, 180, 182):
            ratios.append(int.from_bytes(ratio_bytes[pos:pos + length],
                                         "big"))
            pos += length
        ratios_by_b1 = {500: ratios[:1], 1000: ratios[:2],
                        3000: ratios}
        gaps_by_bounds = {}
        for bounds, (first, start, end) in _STAGE2_SLICES.items():
            gaps = master_gaps[start:end]
            gaps_by_bounds[bounds] = (first, gaps, sorted(set(gaps)))
        _stage_data = (ratios_by_b1, gaps_by_bounds)
    return _stage_data


def _jacobi(a, n):
    """Jacobi symbol (a / n) for odd positive n."""
    a %= n
    result = 1
    while a:
        while not a & 1:
            a >>= 1
            if n & 7 in (3, 5):
                result = -result
        a, n = n, a
        if a & 3 == 3 and n & 3 == 3:
            result = -result
        a %= n
    return result if n == 1 else 0


def _strong_lucas(n):
    """Strong Lucas probable-prime test, Selfridge parameters.

    D is the first of 5, -7, 9, -11, ... with Jacobi(D / n) = -1,
    P = 1, Q = (1 - D) / 4.  The caller guarantees n is odd, not a
    perfect square, has no prime factor <= 1000, and already passed
    strong Miller-Rabin base 2.  A V-only chain is used: with
    gcd(D, n) = 1, U_d == 0 iff 2*V_{d+1} == P*V_d (mod n), because
    D*U_d = 2*V_{d+1} - P*V_d.  Every candidate D is 1 mod 4, so
    by quadratic reciprocity Jacobi(D / n) equals the tiny
    Jacobi(n mod |D| / |D|).
    """
    if n % 5 in (2, 3):
        # Jacobi(5 / n) = (n / 5) = -1 by quadratic reciprocity.
        d_param, q_param = 5, -1
    else:
        d_param = -7
        while True:
            j = _jacobi(n % -d_param if d_param < 0 else n % d_param,
                        -d_param if d_param < 0 else d_param)
            if j == -1:
                break
            if j == 0:
                return abs(d_param) == n
            d_param = -(d_param + 2) if d_param > 0 else -(d_param - 2)
            if d_param == 9:
                # Jacobi(9 / n) is 1 whenever it is defined; skip it.
                d_param = -11
        q_param = (1 - d_param) // 4
    # n + 1 = d * 2**s with d odd.
    d = n + 1
    s = (d & -d).bit_length() - 1
    d >>= s
    if q_param == -1:
        # Q = -1: Q**k is just a sign.  Maintain (V_k, V_{k+1})
        # starting from k = 1: V_1 = P = 1, V_2 = P**2 - 2Q = 3.
        vk, vk1 = 1, 3 % n
        sign = -1  # Q**k
        for bit in bin(d)[3:]:
            v2k = (vk * vk - 2 * sign) % n
            v2k1 = (vk * vk1 - sign) % n
            if bit == "0":
                vk, vk1 = v2k, v2k1
                sign = 1
            else:
                vk1 = (vk1 * vk1 + 2 * sign) % n
                vk = v2k1
                sign = -1
        if vk == 0 or (2 * vk1 - vk) % n == 0:
            return True
        v = vk
        for _ in range(s - 1):
            v = (v * v - 2 * sign) % n
            sign = 1
            if v == 0:
                return True
        return False
    # General Q: maintain (V_k, V_{k+1}, Q**k) from k = 1.
    vk, vk1 = 1, (1 - 2 * q_param) % n
    qk = q_param % n
    for bit in bin(d)[3:]:
        v2k = (vk * vk - 2 * qk) % n
        v2k1 = (vk * vk1 - qk) % n
        if bit == "0":
            vk, vk1 = v2k, v2k1
            qk = qk * qk % n
        else:
            vk1 = (vk1 * vk1 - 2 * qk * q_param) % n
            vk = v2k1
            qk = qk * qk * q_param % n
    if vk == 0 or (2 * vk1 - vk) % n == 0:
        return True
    v, qe = vk, qk
    for _ in range(s - 1):
        v = (v * v - 2 * qe) % n
        qe = qe * qe % n
        if v == 0:
            return True
    return False


def _is_prime(n):
    """Exact primality for a piece with no prime factor <= 1000.

    The caller guarantees n > 10**6 and n is not a perfect square.
    Below 5.6e13 a proven Miller-Rabin base set runs; above it,
    Baillie-PSW (strong Miller-Rabin base 2 first, so composites
    almost always die before any Lucas work).
    """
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
                    x = x * x % n
                    if x == n - 1:
                        break
                else:
                    return False
            return True
    x = pow(2, d, n)
    if x != 1 and x != n - 1:
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return _strong_lucas(n)


def _fermat_factor(m):
    """Return a factor of m if its factors lie close together."""
    a = isqrt(m) + 1
    b2 = a * a - m
    for _ in range(_FERMAT_STEPS):
        b = isqrt(b2)
        if b * b == b2:
            return a - b
        b2 += 2 * a + 1
        a += 1
    return None


def _cube_factor(m):
    """Return the cube root of m if m is a perfect cube, else None."""
    r = round(m ** (1.0 / 3.0))
    for cand in (r - 1, r, r + 1):
        if cand > 1 and cand * cand * cand == m:
            return cand
    return None


def _balanced_groups(items, max_size):
    """Split items into groups of at most max_size, sizes balanced.

    Balancing avoids a degenerate last group of one (whose rho or
    stage-2 walk would run at single-modulus speed) when the count
    is one more than a multiple of max_size.
    """
    n = len(items)
    if n == 0:
        return []
    if n <= max_size:
        return [items]
    groups = (n + max_size - 1) // max_size
    base, extra = divmod(n, groups)
    out = []
    start = 0
    for i in range(groups):
        size = base + 1 if i < extra else base
        out.append(items[start:start + size])
        start += size
    return out


def _extract(found, remaining, g):
    """Move members of `remaining` split by gcd value g into `found`.

    Returns the members g does not split (including any member g
    covers entirely, whose two sides both collided at once).
    """
    still = []
    for m in remaining:
        d = gcd(g, m)
        if 1 < d < m:
            found[m] = d
        else:
            still.append(m)
    return still


def _pm1_group(numbers, b1, b2):
    """Pollard p-1 on one batch; return {m: proper factor} solved.

    Stage 1 runs on subgroups of at most three numbers: the
    checkpoint powers are C-implemented pow() calls, cheaper
    modulo a smaller product, and solved members leave their
    subgroup early.  Surviving residues are recombined with CRT
    (batch members are pairwise coprime after the shared-factor
    pass below), and stage 2 then walks the primes in (B1, B2]
    modulo the product of the whole batch, so one Python-level
    step advances every member at once.  Members p-1 cannot split
    are absent from the result and fall through to rho.
    """
    found = {}
    # A prime factor shared by two batch members splits both of
    # them at once; extracting those first also makes the batch
    # pairwise coprime, which the CRT recombination relies on.
    remaining = []
    for m in numbers:
        keep = True
        still = []
        for other in remaining:
            d = gcd(m, other)
            if d == 1:
                still.append(other)
            elif d == other:
                # other is a proper factor of m.
                found[m] = other
                keep = False
                still.append(other)
            elif d == m:
                found[other] = m
            else:
                found[m] = d
                found[other] = d
                keep = False
        remaining = still
        if keep:
            remaining.append(m)
    if not remaining:
        return found
    ratios_by_b1, gaps_by_bounds = _get_stage_data()
    # Stage 1 on subgroups of at most three, checkpoint by
    # checkpoint with a gcd after each one.
    alive = []  # (m, stage-1 base residue mod m)
    for subgroup in _balanced_groups(remaining, 3):
        members = list(subgroup)
        modulus = prod(members)
        b = 2
        for ratio in ratios_by_b1[b1]:
            b = pow(b, ratio, modulus)
            g = gcd(b - 1, modulus)
            if g > 1:
                members = _extract(found, members, g)
                if not members:
                    break
                modulus = prod(members)
                b %= modulus
            if b == 1:
                break
        # Members with b == 1 (mod m) can never be split by p-1
        # with this base; drop them to rho instead of letting
        # them poison every stage-2 block gcd.
        for m in members:
            residue = b % m
            if residue != 1:
                alive.append((m, residue))
    if not alive:
        return found
    remaining = [m for m, _ in alive]
    # Recombine the stage-1 residues modulo the batch product.
    modulus = remaining[0]
    b = alive[0][1]
    for m, residue in alive[1:]:
        t = (residue - b) * pow(modulus, -1, m) % m
        b += modulus * t
        modulus *= m
    # Stage 2: primes ell in (b1, b2]; check b**ell == 1 (mod p)
    # for a factor p of some member, batching the gcd every 128
    # primes.  Consecutive primes differ by a small even gap, so
    # b**ell updates by one multiply with a precomputed gap power,
    # indexed directly by the encoded gap byte.  No per-step values
    # are stored: if both sides of a member collide inside one
    # block, the block is replayed from its starting value.
    first_prime, gaps, distinct = gaps_by_bounds[(b1, b2)]

    def gap_powers(base, mod):
        powers = [0] * 256
        step = base * base % mod
        current = 2
        value = step
        for code in distinct:
            gap = 2 * (code - 35)
            while current < gap:
                value = value * step % mod
                current += 2
            powers[code] = value
        return powers

    gap_pow = gap_powers(b, modulus)
    cur = pow(b, first_prime, modulus)
    # The first prime itself is checked with the first block.
    pending_first = cur - 1
    for start in range(0, len(gaps), 128):
        block = gaps[start:start + 128]
        block_start = cur
        q = pending_first
        pending_first = 1
        for code in block:
            cur = cur * gap_pow[code] % modulus
            q = q * (cur - 1) % modulus
        g = gcd(q, modulus)
        if g == 1:
            continue
        still = []
        for m in remaining:
            d = gcd(g, m)
            if 1 < d < m:
                found[m] = d
            elif d == m:
                # Both sides collided inside this block: replay it
                # prime by prime to isolate one side.
                replay = block_start
                candidates = [replay]
                for code in block:
                    replay = replay * gap_pow[code] % modulus
                    candidates.append(replay)
                hit = None
                for v in candidates:
                    dd = gcd(v - 1, m)
                    if 1 < dd < m:
                        hit = dd
                        break
                if hit is not None:
                    found[m] = hit
                else:
                    still.append(m)
            else:
                still.append(m)
        # Members with b == 1 (mod m) can never be split by stage 2
        # either; drop them to rho instead of replaying every
        # remaining block against them.
        remaining = [m for m in still if b % m != 1]
        if not remaining:
            return found
        modulus = prod(remaining)
        cur %= modulus
        b %= modulus
        # Gap powers were modulo the old modulus; the new modulus
        # divides it, so reduce instead of recomputing.
        for code in distinct:
            gap_pow[code] %= modulus
    return found


def _pollard_brent_single(n, c_start=1):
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
                lim = _RHO_BATCH if r - k > _RHO_BATCH else r - k
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += _RHO_BATCH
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


def _rho_batch(numbers):
    """Return {m: proper factor} for a list of hard composites.

    Numbers are factored in balanced batches of up to six modulo the
    product of the batch, so each Python-level rho step advances up
    to six sequences at once.  A batch gcd extracts whichever
    factors have collided; solved members leave the modulus.  Any
    member the batch cannot isolate falls back to single-modulus
    rho, so the result is always a proper factor.
    """
    out = {}
    # Largest first: similar-sized numbers share a batch, so no
    # batch waits on one much harder member than the rest.
    numbers = sorted(numbers, reverse=True)
    for remaining in _balanced_groups(numbers, _GROUP):
        if len(remaining) == 1:
            m = remaining[0]
            out[m] = _pollard_brent_single(m)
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
                lim = _RHO_BATCH if r - k > _RHO_BATCH else r - k
                for _ in range(lim):
                    y = (y * y + 1) % modulus
                    q = q * (x - y) % modulus
                g = gcd(q, modulus)
                k += _RHO_BATCH
                if g == 1:
                    continue
                still = []
                for m in remaining:
                    d = gcd(g, m)
                    if 1 < d < m:
                        out[m] = d
                    elif d == m:
                        # Both factors collided inside the accumulated
                        # product: replay the last block modulo m
                        # alone to isolate one of them.
                        yy = ys % m
                        xx = x % m
                        dd = 1
                        for _ in range(lim):
                            yy = (yy * yy + 1) % m
                            dd = gcd(xx - yy, m)
                            if dd != 1:
                                break
                        if 1 < dd < m:
                            out[m] = dd
                        else:
                            out[m] = _pollard_brent_single(m, c_start=2)
                    else:
                        still.append(m)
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
                for m in remaining:
                    out[m] = _pollard_brent_single(m, c_start=2)
                remaining = []
    return out


def _split_hard(items):
    """Split every hard composite item into two proper-factor pieces.

    Items are (index, m) pairs; the same m may appear for several
    indices and is split only once.
    """
    owners = {}
    for idx, m in items:
        owners.setdefault(m, []).append(idx)
    pieces = []

    def emit(m, d):
        for idx in owners[m]:
            pieces.append((idx, d))
            pieces.append((idx, m // d))

    remaining = []
    for m in owners:
        d = _cube_factor(m)
        if d is None:
            d = _fermat_factor(m)
        if d is not None and 1 < d < m:
            emit(m, d)
        else:
            remaining.append(m)
    # Pollard p-1 in balanced batches, bounds scaled per batch.
    remaining.sort(reverse=True)
    after_pm1 = []
    for group in _balanced_groups(remaining, _GROUP):
        bits = group[0].bit_length()
        bounds = None
        for min_bits, b1, b2 in _PM1_BOUNDS:
            if bits >= min_bits:
                bounds = (b1, b2)
                break
        if bounds is None:
            after_pm1.extend(group)
            continue
        found = _pm1_group(group, bounds[0], bounds[1])
        for m, d in found.items():
            emit(m, d)
        after_pm1.extend(m for m in group if m not in found)
    # Brent rho for whatever p-1 left.
    if after_pm1:
        for m, d in _rho_batch(after_pm1).items():
            emit(m, d)
    return pieces


def _prod_tree(values):
    """Product of a list via a balanced tree (cheaper for big ints)."""
    values = list(values)
    while len(values) > 1:
        values = [values[i] * values[i + 1] if i + 1 < len(values)
                  else values[i]
                  for i in range(0, len(values), 2)]
    return values[0] if values else 1


def _strip_deep(uniq, results):
    """Strip prime factors <= 10000 from every value in place.

    One gcd of the product of all inputs against the primorial of
    the primes <= 10000 finds every such prime that divides any
    input; only those primes are then divided out per number.
    Returns the remaining piece per index (1 if fully factored).
    """
    primes = _primes_upto(10000)
    batch_gcd = gcd(_prod_tree(uniq), _prod_tree(primes))
    relevant = []
    rest = batch_gcd
    for p in primes:
        if rest == 1:
            break
        if rest % p == 0:
            relevant.append(p)
            while rest % p == 0:
                rest //= p
    pieces = []
    for idx, n in enumerate(uniq):
        m = n
        if relevant:
            if len(relevant) <= 24:
                for p in relevant:
                    while m % p == 0:
                        results[idx].append(p)
                        m //= p
            else:
                g = gcd(m, batch_gcd)
                for p in relevant:
                    if g == 1:
                        break
                    if p * p > g:
                        while m % g == 0:
                            results[idx].append(g)
                            m //= g
                        break
                    if g % p == 0:
                        while m % p == 0:
                            results[idx].append(p)
                            m //= p
                        while g % p == 0:
                            g //= p
        pieces.append(m)
    return pieces


def factor_all(values):
    """Return a list of sorted prime-factor lists, one per input value."""
    uniq = list(dict.fromkeys(values))
    results = [[] for _ in uniq]
    # Mid-sized inputs benefit from the deeper batch strip; large
    # prime/semiprime inputs and tiny inputs are already cheapest
    # with the plain primorial strip.
    mid_count = sum(1 for v in uniq if 100000000 < v < 1 << 38)
    pieces = []
    if mid_count >= 16:
        remaining = _strip_deep(uniq, results)
        prime_limit = 100000000
        for idx, m in enumerate(remaining):
            if m > 1:
                pieces.append((idx, m))
    else:
        prime_limit = 1000000
        for idx, n in enumerate(uniq):
            m = n
            g = gcd(m, _PRIMORIAL)
            if g > 1:
                for p in _SMALL_PRIMES:
                    if g == 1:
                        break
                    if p * p > g:
                        # g itself is prime.
                        while m % g == 0:
                            results[idx].append(g)
                            m //= g
                        g = 1
                        break
                    if g % p == 0:
                        while m % p == 0:
                            results[idx].append(p)
                            m //= p
                        while g % p == 0:
                            g //= p
            if m > 1:
                pieces.append((idx, m))
    while pieces:
        # Classify each piece exactly once: prime, perfect square
        # (recurse on the root), or hard composite to split.  Every
        # piece is coprime to the strip primorial, so a piece at or
        # below prime_limit has no stripped prime factor and must
        # be prime.
        hard = []
        next_pieces = []
        for idx, m in pieces:
            if m <= prime_limit:
                results[idx].append(m)
                continue
            root = isqrt(m)
            if root * root == m:
                next_pieces.append((idx, root))
                next_pieces.append((idx, root))
            elif _is_prime(m):
                results[idx].append(m)
            else:
                hard.append((idx, m))
        if hard:
            next_pieces.extend(_split_hard(hard))
        pieces = next_pieces
    for factors in results:
        factors.sort()
    by_value = dict(zip(uniq, results))
    return [by_value[v] for v in values]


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
    names = []
    if os.path.isdir("/input"):
        names = sorted(name for name in os.listdir("/input")
                       if name.endswith(".in"))
    if names:
        os.makedirs("/output", exist_ok=True)
        for name in names:
            with open(os.path.join("/input", name), "r") as fh:
                result = solve_text(fh.read())
            out_name = name[:-3] + ".out"
            with open(os.path.join("/output", out_name), "w") as fh:
                fh.write(result)
    else:
        sys.stdout.write(solve_text(sys.stdin.read()))


if __name__ == "__main__":
    main()
