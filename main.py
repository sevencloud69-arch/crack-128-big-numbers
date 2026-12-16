import glob
from math import gcd, isqrt

# Trial-divide by every prime up to 97, then deterministic Miller-Rabin
# for < 2^64 (seven known bases, 2 first so most composites fail fast)
# and Pollard's rho with Brent cycle search, gcd batched every 128 steps.
SMALL = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53,
         59, 61, 67, 71, 73, 79, 83, 89, 97)
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    # n > 97 and coprime to every prime up to 97 (trial division ran first)
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in BASES:
        a %= n
        if not a:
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


def rho(n):
    c = 1
    while True:
        y, r, q, g = 2, 1, 1, 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r:
                ys = y
                for _ in range(128 if r - k > 128 else r - k):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                if g != 1:
                    break
                k += 128
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1


def factor(n, out):
    if is_prime(n):
        out.append(n)
        return
    r = isqrt(n)
    if r * r == n:
        factor(r, out)
        factor(r, out)
        return
    d = rho(n)
    factor(d, out)
    factor(n // d, out)


def solve_one(n):
    out = []
    for p in SMALL:
        if n % p == 0:
            while n % p == 0:
                out.append(p)
                n //= p
            if n == 1:
                return out
    if n > 1:
        factor(n, out)
    out.sort()
    return out


path = glob.glob("/input/*")[0]
nums = list(map(int, open(path, "rb").read().split()))
cache = {}
lines = []
for n in nums[1:1 + nums[0]]:
    if n not in cache:
        cache[n] = " ".join(map(str, solve_one(n)))
    lines.append(cache[n])
open("/output/" + path[7:-3] + ".out", "w").write("\n".join(lines) + "\n")
