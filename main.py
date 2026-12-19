import os
from math import gcd, isqrt


def _primes(limit):
    sieve = bytearray(b"\x01") * limit
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i:limit:i] = b"\x00" * len(range(i * i, limit, i))
    return [i for i in range(3, limit, 2) if sieve[i]]


# Odd primes below 10000 packed into primorial chunks (product < 2^62):
# one gcd against the full primorial finds every small factor at once.
_CHUNKS = []
_prod = 1
_ps = []
for _p in _primes(10000):
    if _prod > (1 << 62) // _p:
        _CHUNKS.append((_prod, _ps))
        _prod = 1
        _ps = []
    _prod *= _p
    _ps.append(_p)
_CHUNKS.append((_prod, _ps))
_PALL = 1
for _prod, _ps in _CHUNKS:
    _PALL *= _prod

# Deterministic Miller-Rabin: proven base sets by size, the last one
# deciding every n < 2^64.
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
_B64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def _is_prime(n):
    # n is odd, > 1, coprime to every prime below 10000.
    d = n - 1
    r = (d & -d).bit_length() - 1
    d >>= r
    bases = _B64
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


def _fermat(n, budget=48):
    # Products of two close primes (and squares) split in a few steps.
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


def _rho(n):
    # Pollard-Brent, constants c = 1, 2, 3, ..., a gcd every 256 steps,
    # the product taken mod n once per 8 steps. The sign of (x - y)
    # is irrelevant to gcd, so no abs branch is needed.
    g = gcd
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        gg = 1
        x = 0
        ys = 0
        while gg == 1:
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
            while k < r and gg == 1:
                ys = y
                m = r - k
                if m > 256:
                    m = 256
                while m >= 8:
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
                    m -= 8
                while m:
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    m -= 1
                gg = g(q, n)
                k += 256
            r <<= 1
        if gg == n:
            gg = 1
            while gg == 1:
                ys = (ys * ys + c) % n
                gg = g(x - ys, n)
        if gg != n:
            return gg
        c += 1


def _fac(m, out):
    # Add m's prime factorization to out (prime -> count). Invariant:
    # m is odd and coprime to every prime below 10000.
    if m == 1:
        return
    s = isqrt(m)
    if s * s == m:
        tmp = {}
        _fac(s, tmp)
        for p, e in tmp.items():
            out[p] = out.get(p, 0) + 2 * e
        return
    if m < 100140049 or _is_prime(m):
        # A composite coprime to the primes below 10000 needs two
        # factors of at least 10007, so below 10007^2 it is prime.
        out[m] = out.get(m, 0) + 1
        return
    d = _fermat(m)
    if d is None or not 1 < d < m:
        d = _rho(m)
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
    g = gcd(n, _PALL)
    if g > 1:
        grem = g
        for prod, ps in _CHUNKS:
            cg = gcd(grem, prod)
            if cg > 1:
                for p in ps:
                    if cg % p == 0:
                        term = 1
                        ssum = 1
                        while True:
                            qq, rem = divmod(n, p)
                            if rem:
                                break
                            n = qq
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
            ans *= (p + 1) if e == 1 else (p ** (e + 1) - 1) // (p - 1)
    return ans


def solve(data):
    toks = data.split()
    if not toks:
        return b""
    n = int(toks[0])
    cache = {}
    lines = []
    for tok in toks[1:1 + n]:
        v = int(tok)
        s = cache.get(v)
        if s is None:
            s = str(sigma(v)).encode()
            cache[v] = s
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
