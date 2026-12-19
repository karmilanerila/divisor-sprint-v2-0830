import os
import sys
from math import gcd, isqrt

SMALL = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59,
         61, 67, 71, 73, 79, 83, 89, 97)
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    if n < 2:
        return False
    for p in SMALL:
        if n % p == 0:
            return n == p
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in BASES:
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


def brent_single(n, batch=64, qmod=2):
    """One Pollard-Brent factor of composite n (variant A / fallback)."""
    if n % 2 == 0:
        return 2
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = batch if batch < r - k else r - k
                if qmod == 1:
                    for _ in range(lim):
                        y = (y * y + c) % n
                        q = q * (x - y) % n
                elif qmod == 2:
                    for _ in range(lim // 2):
                        y = (y * y + c) % n
                        d1 = x - y
                        y = (y * y + c) % n
                        q = q * d1 * (x - y) % n
                    if lim & 1:
                        y = (y * y + c) % n
                        q = q * (x - y) % n
                else:
                    for i in range(lim):
                        y = (y * y + c) % n
                        q = q * (x - y)
                        if i % qmod == qmod - 1:
                            q %= n
                    q %= n
                g = gcd(q, n)
                k += lim
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1


def batch_rho(items, check=64, qmod=2):
    """Factor every remaining composite in items in place.

    items: list of [remaining, factors_dict].  One rho sequence runs
    modulo the product of all remaining values; a periodic gcd with
    that product exposes whichever prime factor collides first.
    Returns total rho steps taken.
    """
    steps = 0
    c = 1
    y = 2
    r_keep = 1
    while True:
        live = [it for it in items if it[0] > 1]
        if not live:
            return steps
        if len(live) == 1:
            n = live[0][0]
            d = brent_single(n, batch=check, qmod=qmod)
            _absorb(live[0], d)
            continue
        big = 1
        for it in live:
            big *= it[0]
        y %= big
        r = r_keep
        q = 1
        found = 0
        restart = False
        while not found and not restart:
            anchor = y
            # advance phase: move anchor past the tail
            for _ in range(r):
                y = (y * y + c) % big
            steps += r
            k = 0
            while k < r:
                ys = y
                lim = check if check < r - k else r - k
                if qmod == 1:
                    for _ in range(lim):
                        y = (y * y + c) % big
                        q = q * (anchor - y) % big
                elif qmod == 2:
                    for _ in range(lim // 2):
                        y = (y * y + c) % big
                        d1 = anchor - y
                        y = (y * y + c) % big
                        q = q * d1 * (anchor - y) % big
                    if lim & 1:
                        y = (y * y + c) % big
                        q = q * (anchor - y) % big
                else:
                    for i in range(lim):
                        y = (y * y + c) % big
                        q = q * (anchor - y)
                        if i % qmod == qmod - 1:
                            q %= big
                    q %= big
                steps += lim
                g = gcd(q, big)
                if g > 1:
                    if g == big:
                        # isolate the first colliding step in this block
                        yy = ys
                        g = 1
                        for _ in range(lim):
                            yy = (yy * yy + c) % big
                            g = gcd(anchor - yy, big)
                            if g > 1:
                                break
                    if g == big or g == 1:
                        restart = True
                    else:
                        found = g
                    break
                k += lim
            r <<= 1
            if r > (1 << 22):
                restart = True
        r_keep = max(1, r // 4)
        if restart:
            c += 1
            y = 2
            r_keep = 1
            continue
        # distribute the found factor over the live items
        progressed = False
        for it in live:
            if it[0] > 1:
                d = gcd(found, it[0])
                if 1 < d < it[0]:
                    _absorb(it, d)
                    progressed = True
                elif d == it[0]:
                    # both factors collided together; split by backtracking
                    # is impossible here, mark for single-rho fallback
                    d2 = brent_single(it[0], batch=check, qmod=qmod)
                    _absorb(it, d2)
                    progressed = True
        if not progressed:
            c += 1


def batch_rho2(items, check=64, qmod=2):
    """Batch-product Brent with state preserved across extractions.

    One rho sequence modulo the product of all remaining values.
    When a factor is extracted, y/anchor/r/k carry over reduced
    modulo the new product, so cycle-detection progress for the
    remaining prime factors is not lost.
    """
    steps = 0
    c = 1
    y = 2
    r = 1
    while True:
        live = [it for it in items if it[0] > 1]
        if not live:
            return steps
        big = 1
        for it in live:
            big *= it[0]
        y %= big
        q = 1
        restart = False
        while not restart:
            anchor = y
            for _ in range(r):
                y = (y * y + c) % big
            steps += r
            k = 0
            while k < r:
                ys = y
                lim = check if check < r - k else r - k
                if qmod == 1:
                    for _ in range(lim):
                        y = (y * y + c) % big
                        q = q * (anchor - y) % big
                elif qmod == 2:
                    for _ in range(lim // 2):
                        y = (y * y + c) % big
                        d1 = anchor - y
                        y = (y * y + c) % big
                        q = q * d1 * (anchor - y) % big
                    if lim & 1:
                        y = (y * y + c) % big
                        q = q * (anchor - y) % big
                else:
                    for i in range(lim):
                        y = (y * y + c) % big
                        q = q * (anchor - y)
                        if i % qmod == qmod - 1:
                            q %= big
                    q %= big
                steps += lim
                k += lim
                g = gcd(q, big)
                if g == 1:
                    continue
                if g == big:
                    yy = ys
                    g = 1
                    for _ in range(lim):
                        yy = (yy * yy + c) % big
                        g = gcd(anchor - yy, big)
                        if g > 1:
                            break
                if g == big or g == 1:
                    restart = True
                    break
                # distribute found factor; preserve Brent state
                for it in live:
                    if it[0] > 1:
                        d = gcd(g, it[0])
                        if 1 < d < it[0]:
                            _absorb(it, d)
                        elif d == it[0]:
                            _absorb(it, brent_single(it[0], check, qmod))
                live = [it for it in items if it[0] > 1]
                if not live:
                    return steps
                big = 1
                for it in live:
                    big *= it[0]
                y %= big
                anchor %= big
                q = 1
            if restart:
                break
            r <<= 1
            if r > (1 << 21):
                restart = True
        c += 1
        y = 2
        r = 1


def batch_rho3(items, check=64, qmod=2):
    """Batch-product block-anchor rho: compare while advancing.

    Anchor at block start; diffs against the anchor are accumulated
    as the sequence advances through the block.  Block size doubles
    each round, so eventually the anchor lies on the cycle modulo
    some remaining prime factor and the block spans its period.
    State is preserved across extractions as in batch_rho2.
    """
    steps = 0
    c = 1
    y = 2
    r = 1
    while True:
        live = [it for it in items if it[0] > 1]
        if not live:
            return steps
        big = 1
        for it in live:
            big *= it[0]
        y %= big
        q = 1
        restart = False
        while not restart:
            anchor = y
            k = 0
            while k < r:
                ys = y
                lim = check if check < r - k else r - k
                if qmod == 1:
                    for _ in range(lim):
                        y = (y * y + c) % big
                        q = q * (anchor - y) % big
                elif qmod == 2:
                    for _ in range(lim // 2):
                        y = (y * y + c) % big
                        d1 = anchor - y
                        y = (y * y + c) % big
                        q = q * d1 * (anchor - y) % big
                    if lim & 1:
                        y = (y * y + c) % big
                        q = q * (anchor - y) % big
                else:
                    for i in range(lim):
                        y = (y * y + c) % big
                        q = q * (anchor - y)
                        if i % qmod == qmod - 1:
                            q %= big
                    q %= big
                steps += lim
                k += lim
                g = gcd(q, big)
                if g == 1:
                    continue
                if g == big:
                    yy = ys
                    g = 1
                    for _ in range(lim):
                        yy = (yy * yy + c) % big
                        g = gcd(anchor - yy, big)
                        if g > 1:
                            break
                if g == big or g == 1:
                    restart = True
                    break
                for it in live:
                    if it[0] > 1:
                        d = gcd(g, it[0])
                        if 1 < d < it[0]:
                            _absorb(it, d)
                        elif d == it[0]:
                            _absorb(it, brent_single(it[0], check, qmod))
                live = [it for it in items if it[0] > 1]
                if not live:
                    return steps
                big = 1
                for it in live:
                    big *= it[0]
                y %= big
                anchor %= big
                q = 1
            if restart:
                break
            r <<= 1
            if r > (1 << 21):
                restart = True
        c += 1
        y = 2
        r = 1


def _absorb(item, d):
    """Record factor d of item[0]; recurse on composite parts."""
    n = item[0]
    fac = item[1]
    stack = [d, n // d]
    item[0] = 1
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        if is_prime(m):
            fac[m] = fac.get(m, 0) + 1
        else:
            r = isqrt(m)
            if r * r == m:
                stack.append(r)
                stack.append(r)
            else:
                item[0] = m if item[0] == 1 else item[0] * m


def _pm1_exponent(bound=5000):
    """lcm(1..bound) as a product of prime powers (Pollard p-1 stage 1)."""
    sieve = bytearray(b"\x01") * (bound + 1)
    e = 1
    for i in range(2, bound + 1):
        if sieve[i]:
            if i * i <= bound:
                sieve[i * i:bound + 1:i] = b"\x00" * (((bound - i * i) // i) + 1)
            pe = i
            while pe * i <= bound:
                pe *= i
            e *= pe
    return e


def factor_all(xs, chunk=5, check=256, qmod=2, mode=2):
    """Return list of factor dicts for xs."""
    results = []
    hard = []
    for x in xs:
        fac = {}
        n = x
        for p in SMALL:
            if p * p > n:
                break
            if n % p == 0:
                e = 0
                while n % p == 0:
                    n //= p
                    e += 1
                fac[p] = e
        item = [1, fac]
        results.append(item)
        if n > 1:
            if is_prime(n):
                fac[n] = fac.get(n, 0) + 1
            else:
                r = isqrt(n)
                if r * r == n:
                    # factor the root instead (it is < 2^31)
                    sub = factor_all([r], chunk, check, qmod, mode)[0]
                    for p, e in sub.items():
                        fac[p] = fac.get(p, 0) + 2 * e
                else:
                    item[0] = n
                    hard.append(item)
    # Pollard p-1 prestage: one C-implemented pow per large composite
    # splits about a quarter of hard semiprimes before rho starts.
    big_hard = [it for it in hard if it[0].bit_length() >= 48]
    if big_hard:
        expo = _pm1_exponent()
        for it in big_hard:
            n = it[0]
            g = gcd(pow(2, expo, n) - 1, n)
            if 1 < g < n:
                _absorb(it, g)
        hard = [it for it in hard if it[0] > 1]
    for i in range(0, len(hard), chunk):
        if mode == 3:
            batch_rho3(hard[i:i + chunk], check=check, qmod=qmod)
        elif mode == 2:
            batch_rho2(hard[i:i + chunk], check=check, qmod=qmod)
        else:
            for it in hard[i:i + chunk]:
                while it[0] > 1:
                    _absorb(it, brent_single(it[0], check, qmod))
    return [it[1] for it in results]


def sigma_from(fac):
    s = 1
    for p, e in fac.items():
        s *= (pow(p, e + 1) - 1) // (p - 1)
    return s


def solve_text(data):
    nums = data.split()
    if not nums:
        return b""
    n = int(nums[0])
    xs = [int(t) for t in nums[1:1 + n]]
    out = [str(sigma_from(f)) for f in factor_all(xs)]
    return ("\n".join(out) + "\n").encode()


def main():
    try:
        names = [f for f in os.listdir("/input") if f.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = sorted(names)[0]
        with open("/input/" + name, "rb") as fh:
            data = fh.read()
        os.makedirs("/output", exist_ok=True)
        with open("/output/" + name[:-3] + ".out", "wb") as fh:
            fh.write(solve_text(data))
    else:
        sys.stdout.buffer.write(solve_text(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
