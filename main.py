import os
from math import gcd, isqrt, prod


def _odd_primes(lim):
    half = lim // 2
    flags = bytearray(b"\x01") * half
    flags[0] = 0
    top = isqrt(lim)
    p = 3
    while p <= top:
        if flags[p // 2]:
            start = p * p // 2
            flags[start:half:p] = b"\x00" * len(range(start, half, p))
        p += 2
    return [2 * i + 1 for i in range(1, half) if flags[i]]


# Chunk odd primes < 10000 (chunk product < 2^62); one gcd vs the
# grand product exposes every small factor at once.
CHUNKS = []
acc = 1
grp = []
for p in _odd_primes(10000):
    if acc > (1 << 62) // p:
        CHUNKS.append((acc, grp))
        acc = 1
        grp = []
    acc *= p
    grp.append(p)
CHUNKS.append((acc, grp))
PALL = prod(cp for cp, _ in CHUNKS)

# Deterministic Miller-Rabin tiers (last decides all n < 2^64).
TIERS = (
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
BASES64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def _prime(n):
    # n odd, > 1, no prime factor below 10000.
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for bound, bases in TIERS:
        if n < bound:
            break
    else:
        bases = BASES64
    for a in bases:
        a %= n
        if a < 2:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        ok = False
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                ok = True
                break
        if not ok:
            return False
    return True


def _fermat_split(n, tries=48):
    root = isqrt(n)
    if root * root == n:
        return root
    cand = root + 1
    gap = cand * cand - n
    left = tries
    while left:
        if gap & 15 in (0, 1, 4, 9):
            other = isqrt(gap)
            if other * other == gap:
                return cand - other
        gap += cand + cand + 1
        cand += 1
        left -= 1
    return None


def _rho_split(n):
    # Pollard-Brent, addend 1, 2, 3, ...; gcd every 256 steps, product
    # reduced once per 8 factors (gcd ignores sign: no abs needed).
    gg = gcd
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        x = 0
        ys = 0
        while g == 1:
            x = y
            t = r
            while t >= 8:
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                t -= 8
            while t:
                y = (y * y + c) % n
                t -= 1
            k = 0
            while k < r and g == 1:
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
                g = gg(q, n)
                k += 256
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gg(x - ys, n)
        if g != n:
            return g
        c += 1


def _factor_counts(m):
    # Prime -> exponent for m (odd, coprime to primes < 10000),
    # explicit stack instead of recursion.
    counts = {}
    stack = [m]
    root_of = isqrt
    while stack:
        cur = stack.pop()
        if cur == 1:
            continue
        root = root_of(cur)
        if root * root == cur:
            stack.append(root)
            stack.append(root)
            continue
        if cur < 100140049 or _prime(cur):
            counts[cur] = counts.get(cur, 0) + 1
            continue
        div = _fermat_split(cur)
        if div is None or not 1 < div < cur:
            div = _rho_split(cur)
        stack.append(div)
        stack.append(cur // div)
    return counts


def sigma(n):
    total = 1
    if n & 1 == 0:
        e2 = (n & -n).bit_length() - 1
        total = (1 << (e2 + 1)) - 1
        n >>= e2
        if n == 1:
            return total
    common = gcd(n, PALL)
    if common > 1:
        rest = common
        for cp, members in CHUNKS:
            if rest == 1:
                break
            hit = gcd(rest, cp)
            if hit == 1:
                continue
            for p in members:
                if hit % p:
                    continue
                exp = 0
                while True:
                    quo, rem = divmod(n, p)
                    if rem:
                        break
                    n = quo
                    exp += 1
                total *= (p ** (exp + 1) - 1) // (p - 1)
                if n == 1:
                    return total
            rest //= hit
    if n > 1:
        for p, exp in _factor_counts(n).items():
            total *= (p + 1) if exp == 1 else (p ** (exp + 1) - 1) // (p - 1)
    return total


def solve(data):
    toks = data.split()
    if not toks:
        return b""
    memo = {}
    lines = []
    for tok in toks[1:1 + int(toks[0])]:
        v = int(tok)
        s = memo.get(v)
        if s is None:
            s = str(sigma(v)).encode()
            memo[v] = s
        lines.append(s)
    return b"\n".join(lines) + b"\n"


def main():
    idir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    odir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    try:
        names = os.listdir(idir)
    except OSError:
        names = []
    name = next((nm for nm in names if nm.endswith(".in")), None)
    if name is not None:
        with open(os.path.join(idir, name), "rb") as fh:
            payload = fh.read()
        with open(os.path.join(odir, name[:-3] + ".out"), "wb") as fh:
            fh.write(solve(payload))
    else:
        import sys

        sys.stdout.buffer.write(solve(sys.stdin.buffer.read()))


main()
