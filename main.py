import os
from math import gcd, isqrt


def _make_chunks():
    # Odd primes below 1000 packed greedily into primorial chunks whose
    # product stays below 2^62, so one C-speed gcd per chunk finds every
    # small prime factor of a number.
    sieve = bytearray(b"\x01") * 1000
    sieve[0:2] = b"\x00\x00"
    for i in range(2, 32):
        if sieve[i]:
            sieve[i * i:1000:i] = b"\x00" * len(range(i * i, 1000, i))
    chunks = []
    prod = 1
    ps = []
    for p in range(3, 1000, 2):
        if sieve[p]:
            if prod > (1 << 62) // p:
                chunks.append((prod, tuple(ps)))
                prod = 1
                ps = []
            prod *= p
            ps.append(p)
    chunks.append((prod, tuple(ps)))
    return chunks


CHUNKS = _make_chunks()
P_ALL = 1
for _prod, _ps in CHUNKS:
    P_ALL *= _prod

# Deterministic Miller-Rabin base sets by size; each tier is proven for
# every n below its bound. The fallback set decides every n < 2^64.
_TIERS = (
    (2047, (2,)),
    (1373653, (2, 3)),
    (9080191, (31, 73)),
    (25326001, (2, 3, 5)),
    (3215031751, (2, 3, 5, 7)),
    (4759123141, (2, 7, 61)),
    (2152302898747, (2, 3, 5, 7, 11)),
    (3474749660383, (2, 3, 5, 7, 11, 13, 17)),
    (3825123056546413051, (2, 3, 5, 7, 11, 13, 17, 19, 23)),
)
_BASES64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    # n is odd, > 1, and coprime to every prime below 1000 (the caller
    # strips those first), so no small-factor test is needed here.
    d = n - 1
    r = (d & -d).bit_length() - 1
    d >>= r
    bases = _BASES64
    for lim, bs in _TIERS:
        if n < lim:
            bases = bs
            break
    for a in bases:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def fermat(n, budget=64):
    # Catches products of two close primes (and squares) in a few steps.
    a = isqrt(n)
    if a * a == n:
        return a
    a += 1
    b2 = a * a - n
    for _ in range(budget):
        if b2 & 15 in (0, 1, 4, 9):
            b = isqrt(b2)
            if b * b == b2:
                return a - b
        b2 += 2 * a + 1
        a += 1
    return None


def rho(n):
    # Pollard-Brent with deterministic constants c = 1, 2, 3, ... and a
    # gcd every 256 steps. The sign of (x - y) is irrelevant to gcd, so
    # no abs branch is needed.
    _g = gcd
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        x = 0
        ys = 0
        while g == 1:
            if c == 1 and r == 4096 and n.bit_length() >= 52:
                # About 8k rho steps have failed, so the smallest
                # factor is likely above 2^22: a Pollard p-1 shot
                # (stage 1 + stage 2, ~2 ms) now buys back more rho
                # work than it costs.
                d = _pminus1(n, True)
                if d is not None and 1 < d < n:
                    return d
            x = y
            rr = r
            while rr >= 8:
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                rr -= 8
            while rr:
                y = (y * y + c) % n
                rr -= 1
            k = 0
            while k < r and g == 1:
                ys = y
                lim = 256 if r - k > 256 else r - k
                while lim >= 8:
                    y = (y * y + c) % n
                    d1 = x - y
                    y = (y * y + c) % n
                    d2 = x - y
                    y = (y * y + c) % n
                    d3 = x - y
                    y = (y * y + c) % n
                    d4 = x - y
                    y = (y * y + c) % n
                    d5 = x - y
                    y = (y * y + c) % n
                    d6 = x - y
                    y = (y * y + c) % n
                    d7 = x - y
                    y = (y * y + c) % n
                    q = q * d1 * d2 * d3 * d4 * d5 * d6 * d7 * (x - y) % n
                    lim -= 8
                while lim:
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    lim -= 1
                g = _g(q, n)
                k += 256
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = _g(x - ys, n)
        if g != n:
            return g
        c += 1


_P1 = None


def _pminus1(n, full):
    # Pollard p-1: stage 1 with B1 = 5000 (one C-speed pow), then, when
    # full, stage 2 over the primes in (5000, 50000] using prime gaps.
    # Finds a factor p when p - 1 is 5000-smooth, or 5000-smooth times
    # one prime up to 50000. The exponent and prime list are built once,
    # lazily, so easy tests never pay for them.
    global _P1
    if _P1 is None:
        lim = 50000
        sieve = bytearray(b"\x01") * (lim + 1)
        sieve[0:2] = b"\x00\x00"
        for i in range(2, 224):
            if sieve[i]:
                sieve[i * i:lim + 1:i] = b"\x00" * len(range(i * i, lim + 1, i))
        e = 1
        stage2 = []
        for p in range(2, lim + 1):
            if sieve[p]:
                if p <= 5000:
                    q = p
                    while q <= 5000 // p:
                        q *= p
                    e *= q
                else:
                    stage2.append(p)
        _P1 = (e, stage2)
    e, stage2 = _P1
    a = pow(2, e, n)
    g = gcd(a - 1, n)
    if g == n:
        a = pow(3, e, n)
        g = gcd(a - 1, n)
        if g == n:
            return None
    if g > 1:
        return g
    if not full:
        return None
    prev = stage2[0]
    aq = pow(a, prev, n)
    prod = aq - 1
    gaps = {}
    bstart = 0
    baq = aq
    bprev = prev
    last = len(stage2) - 1
    for i in range(1, len(stage2)):
        q = stage2[i]
        gap = q - prev
        prev = q
        ag = gaps.get(gap)
        if ag is None:
            ag = gaps[gap] = pow(a, gap, n)
        aq = aq * ag % n
        prod = prod * (aq - 1) % n
        if i % 128 == 0 or i == last:
            g = gcd(prod, n)
            if g == n:
                # Both factors hide in this batch: replay it one prime
                # at a time from the batch's starting value.
                gg = gcd(baq - 1, n)
                if 1 < gg < n:
                    return gg
                aq2 = baq
                pprev = bprev
                for j in range(bstart + 1, i + 1):
                    qq = stage2[j]
                    aq2 = aq2 * gaps[qq - pprev] % n
                    pprev = qq
                    gg = gcd(aq2 - 1, n)
                    if 1 < gg < n:
                        return gg
                g = 1
            if g > 1:
                return g
            prod = 1
            bstart = i
            baq = aq
            bprev = prev
    return None


def _fac(m, out):
    # Add the prime factorization of m to the dict out (prime -> count).
    # Invariant: m is odd and coprime to every prime below 1000.
    if m == 1:
        return
    s = isqrt(m)
    if s * s == m:
        tmp = {}
        _fac(s, tmp)
        for p, e in tmp.items():
            out[p] = out.get(p, 0) + 2 * e
        return
    if m < 1018081 or is_prime(m):
        # A composite coprime to the primes below 1000 needs two
        # factors of at least 1009, so below 1009^2 it must be prime.
        out[m] = out.get(m, 0) + 1
        return
    d = fermat(m)
    if d is None or not 1 < d < m:
        d = rho(m)
    _fac(d, out)
    _fac(m // d, out)


def sigma(n):
    # Sum of all positive divisors of n, 1 and n included.
    ans = 1
    if n & 1 == 0:
        e = (n & -n).bit_length() - 1
        ans = (1 << (e + 1)) - 1
        n >>= e
        if n == 1:
            return ans
    g = gcd(n, P_ALL)
    if g > 1:
        grem = g
        for prod, ps in CHUNKS:
            cg = gcd(grem, prod)
            if cg > 1:
                for p in ps:
                    if cg % p == 0:
                        term = 1
                        ssum = 1
                        while True:
                            q, rem = divmod(n, p)
                            if rem:
                                break
                            n = q
                            term *= p
                            ssum += term
                        ans *= ssum
                        if n == 1:
                            return ans
                grem //= cg
                if grem == 1:
                    break
    if n > 1:
        counts = {}
        _fac(n, counts)
        for p, e in counts.items():
            ans *= (p ** (e + 1) - 1) // (p - 1)
    return ans


def solve(data):
    toks = data.split()
    if not toks:
        return b""
    n = int(toks[0])
    cache = {}
    lines = []
    for tok in toks[1:1 + n]:
        s = cache.get(tok)
        if s is None:
            s = str(sigma(int(tok))).encode()
            cache[tok] = s
        lines.append(s)
    return b"\n".join(lines) + b"\n"


def main():
    idir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    odir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    try:
        names = os.listdir(idir)
    except OSError:
        names = []
    name = None
    for nm in names:
        if nm.endswith(".in"):
            name = nm
            break
    if name is not None:
        with open(os.path.join(idir, name), "rb") as f:
            data = f.read()
        out = solve(data)
        with open(os.path.join(odir, name[:-3] + ".out"), "wb") as f:
            f.write(out)
    else:
        import sys

        sys.stdout.buffer.write(solve(sys.stdin.buffer.read()))


main()
