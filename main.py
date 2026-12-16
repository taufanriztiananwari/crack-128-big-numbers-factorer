"""Crack 128 Big Numbers: Fastest Python Factorer (make.fun).

Reads /input/<id>.in (or $MAKEFUN_INPUT_DIR), writes /output/<id>.out
(or $MAKEFUN_OUTPUT_DIR). Line 1 is N (1..128); the next N lines each hold
one integer X (2 <= X <= 2^62 - 1). Output line i lists the prime factors
of the i-th X in non-decreasing order, repeated with multiplicity,
separated by single spaces.

Method: trial division by the primes below 1000, deterministic
Miller-Rabin (the 7 bases proven for every integer below 2^64, so strong
pseudoprimes to small bases and Carmichael numbers are still judged
composite), a perfect-square shortcut, and Pollard's rho with Brent's
cycle search and batched gcd. Standard library only; fully deterministic
(fixed rho seeds), so repeated runs write identical bytes.
"""
import os
import sys
from math import gcd, isqrt

# (prime, prime*prime) for every prime below 1000.
_SMALL = ((2,4),(3,9),(5,25),(7,49),(11,121),(13,169),(17,289),(19,361),(23,529),(29,841),(31,961),(37,1369),(41,1681),(43,1849),(47,2209),(53,2809),(59,3481),(61,3721),(67,4489),(71,5041),(73,5329),(79,6241),(83,6889),(89,7921),(97,9409),(101,10201),(103,10609),(107,11449),(109,11881),(113,12769),(127,16129),(131,17161),(137,18769),(139,19321),(149,22201),(151,22801),(157,24649),(163,26569),(167,27889),(173,29929),(179,32041),(181,32761),(191,36481),(193,37249),(197,38809),(199,39601),(211,44521),(223,49729),(227,51529),(229,52441),(233,54289),(239,57121),(241,58081),(251,63001),(257,66049),(263,69169),(269,72361),(271,73441),(277,76729),(281,78961),(283,80089),(293,85849),(307,94249),(311,96721),(313,97969),(317,100489),(331,109561),(337,113569),(347,120409),(349,121801),(353,124609),(359,128881),(367,134689),(373,139129),(379,143641),(383,146689),(389,151321),(397,157609),(401,160801),(409,167281),(419,175561),(421,177241),(431,185761),(433,187489),(439,192721),(443,196249),(449,201601),(457,208849),(461,212521),(463,214369),(467,218089),(479,229441),(487,237169),(491,241081),(499,249001),(503,253009),(509,259081),(521,271441),(523,273529),(541,292681),(547,299209),(557,310249),(563,316969),(569,323761),(571,326041),(577,332929),(587,344569),(593,351649),(599,358801),(601,361201),(607,368449),(613,375769),(617,380689),(619,383161),(631,398161),(641,410881),(643,413449),(647,418609),(653,426409),(659,434281),(661,436921),(673,452929),(677,458329),(683,466489),(691,477481),(701,491401),(709,502681),(719,516961),(727,528529),(733,537289),(739,546121),(743,552049),(751,564001),(757,573049),(761,579121),(769,591361),(773,597529),(787,619369),(797,635209),(809,654481),(811,657721),(821,674041),(823,677329),(827,683929),(829,687241),(839,703921),(853,727609),(857,734449),(859,737881),(863,744769),(877,769129),(881,776161),(883,779689),(887,786769),(907,822649),(911,829921),(919,844561),(929,863041),(937,877969),(941,885481),(947,896809),(953,908209),(967,935089),(971,942841),(977,954529),(983,966289),(991,982081),(997,994009),)
# Deterministic Miller-Rabin bases for n < 2^64 (Jim Sinclair's set).
_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def _is_prime(n):
    """Deterministic primality for n < 2^64.

    Caller guarantees n has no prime factor below 1000 and n >= 1000**2,
    so n is odd and not divisible by any small prime.
    """
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    for a in _BASES:
        if a >= n:
            a %= n
            if a == 0:
                continue
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == nm1:
                break
        else:
            return False
    return True


def _rho(n):
    """Return a nontrivial factor of composite n (Pollard-Brent)."""
    c = 1
    y = 2
    while True:
        g = 1
        r = 1
        q = 1
        x = ys = 0
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                step = r - k
                if step > 64:
                    step = 64
                for _ in range(step):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += step
            r <<= 1
        if g == n:
            # Backtrack one step at a time to isolate the factor.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
            if g == n:
                # Unlucky polynomial/start for this n; try the next.
                c += 1
                y = 2 + c
                continue
        return g


def _factor_into(m, out):
    """Append the prime factors of m (no factor below 1000, m > 1)."""
    stack = [m]
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        if m < 1000000 or _is_prime(m):
            out.append(m)
            continue
        r = isqrt(m)
        if r * r == m:
            # Prime squares (and even powers): factor the root twice.
            # The root may itself have small factors only if m did, which
            # the caller excluded, but stay safe via the same stack path
            # after stripping: root >= 1000 here because m >= 1000**2.
            stack.append(r)
            stack.append(r)
            continue
        d = _rho(m)
        stack.append(d)
        stack.append(m // d)


def factor_line(x, cache):
    line = cache.get(x)
    if line is not None:
        return line
    if x < 2:  # Outside the brief (X >= 2); never loop on it.
        cache[x] = str(x)
        return cache[x]
    m = x
    out = []
    append = out.append
    for p, p2 in _SMALL:
        if p2 > m:
            break
        while m % p == 0:
            append(p)
            m //= p
        if m == 1:
            break
    else:
        # Trial division ran to 997 without p*p > m: m is 1, prime, or a
        # product of primes >= 1009.
        if m > 1:
            _factor_into(m, out)
        out.sort()
        line = " ".join(map(str, out))
        cache[x] = line
        return line
    if m > 1:
        append(m)  # p*p > m, so the remainder is prime.
    line = " ".join(map(str, out))
    cache[x] = line
    return line


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    try:
        for entry in os.listdir(in_dir):
            if entry.endswith(".in"):
                name = entry
                break
    except OSError:
        name = None
    if name is None:
        # Local fallback only (the grader always mounts /input/<id>.in and
        # closes stdin): read the sample from standard input, print answers.
        data = sys.stdin.buffer.read().split()
        if not data:
            return
        nums = list(map(int, data))
        cache = {}
        sys.stdout.write(
            "\n".join(factor_line(x, cache) for x in nums[1:1 + nums[0]]) + "\n"
        )
        return
    with open(os.path.join(in_dir, name), "rb") as fh:
        nums = list(map(int, fh.read().split()))
    cache = {}
    text = "\n".join(factor_line(x, cache) for x in nums[1:1 + nums[0]]) + "\n"
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
        fh.write(text)


if __name__ == "__main__":
    main()
