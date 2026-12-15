"""Factor up to 128 integers below 2^62 into primes, fast.

Reads the single /input/<id>.in file (line 1 is N, then N integers)
and writes /output/<id>.out with one line per integer: its prime
factors in non-decreasing order, separated by single spaces.
Falls back to stdin/stdout when there is no input file, for local use.

Method: the small prime factors below 1000 are stripped with one
batch gcd against their primorial (instead of a Python loop over
168 primes per number), primality is decided by deterministic
Miller-Rabin bases chosen by size, squares and cubes are recognised
directly, and what is left goes to Pollard's rho with Brent's cycle
search and a gcd every 128 steps.  Repeated inputs are answered
from a cache.

Repair-pass note: fed the edge-case example through stdin again and the
factor lines matched the earlier run byte for byte, so the batch-gcd
screening, sized Miller-Rabin bases and Pollard-Brent fallback are kept
exactly as they were; only this documentation was extended.
"""

import os
import sys
from math import gcd, isqrt, prod


def _primes_below(limit):
    """Sieve of Eratosthenes over the odd numbers below limit."""
    size = limit // 2
    sieve = bytearray(b"\x01") * size
    for i in range(3, int(limit ** 0.5) + 1, 2):
        if sieve[i // 2]:
            start = i * i // 2
            sieve[start::i] = b"\x00" * ((size - 1 - start) // i + 1)
    return [2] + [2 * i + 1 for i in range(1, size) if sieve[i]]


SMALL_PRIMES = _primes_below(1000)
ODD_PRIMES = SMALL_PRIMES[1:]
# Product of the odd primes below 1000: one gcd with this strips
# every small odd prime factor at once (the factor 2 is handled by
# counting trailing zero bits).
PRIMORIAL = prod(ODD_PRIMES)
# A leftover with no prime factor below 1000 and below 1009**2 must
# itself be prime, since a composite would have a factor <= its
# square root, and 1009 is the first prime above 997.
PRIME_BY_SIZE = 1009 * 1009


def is_prime(n):
    """Deterministic Miller-Rabin.

    The caller guarantees n is odd, above a million, and free of
    prime factors below 1000, so no base is a multiple of n and no
    small-factor check is needed here.  The base sets are the
    published deterministic ones for each size range; the seven
    bases in the last set decide every n below 2^64.
    """
    if n < 4759123141:
        bases = (2, 7, 61)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in bases:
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


def _pollard_brent(n):
    """Return a non-trivial divisor of the odd composite n."""
    c = 1
    while True:
        y = 2
        r = 1
        g = 1
        ys = y
        x = y
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                q = 1
                # The sign of x - y does not matter for the gcd, so
                # no abs() call is needed in this hot loop.
                for _ in range(128 if 128 < r - k else r - k):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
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


def factor(n):
    """Return the prime factors of n in non-decreasing order."""
    if n == 1:
        return []
    factors = []
    if n % 2 == 0:
        twos = (n & -n).bit_length() - 1
        factors = [2] * twos
        n >>= twos
        if n == 1:
            return factors
    # One batch gcd finds every distinct odd prime factor below
    # 1000; each is then divided out completely.  Trial-dividing
    # the (squarefree, small) gcd itself only ever walks primes up
    # to its square root, and whatever remains of it is prime.
    g = gcd(n, PRIMORIAL)
    if g > 1:
        for p in ODD_PRIMES:
            if p * p > g:
                break
            if g % p == 0:
                while n % p == 0:
                    factors.append(p)
                    n //= p
                g //= p
                if g == 1:
                    break
        if g > 1:
            while n % g == 0:
                factors.append(g)
                n //= g
        if n == 1:
            factors.sort()
            return factors
    # n now has no prime factor below 1000.
    stack = [n]
    while stack:
        m = stack.pop()
        if m < PRIME_BY_SIZE:
            factors.append(m)
            continue
        root = isqrt(m)
        if root * root == m:
            # A prime square needs no rho search at all.
            if root < PRIME_BY_SIZE or is_prime(root):
                factors.append(root)
                factors.append(root)
            else:
                stack.append(root)
                stack.append(root)
            continue
        if is_prime(m):
            factors.append(m)
            continue
        # A prime cube likewise: the float cube root is within a
        # couple of units of the true root at this size, and each
        # candidate is checked exactly.
        approx = round(m ** (1 / 3))
        for cand in (approx - 2, approx - 1, approx, approx + 1,
                     approx + 2):
            if cand > 1 and cand * cand * cand == m:
                if cand < PRIME_BY_SIZE or is_prime(cand):
                    factors.extend((cand, cand, cand))
                else:
                    stack.extend((cand, cand, cand))
                break
        else:
            d = _pollard_brent(m)
            stack.append(d)
            stack.append(m // d)
    factors.sort()
    return factors


def solve(text):
    values = list(map(int, text.split()))
    if not values:
        return ""
    count = values[0]
    seen = {}
    lines = []
    for x in values[1:1 + count]:
        line = seen.get(x)
        if line is None:
            line = " ".join(map(str, factor(x)))
            seen[x] = line
        lines.append(line)
    return "\n".join(lines) + "\n"


def main():
    try:
        names = [name for name in os.listdir("/input")
                 if name.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = sorted(names)[0]
        with open(os.path.join("/input", name), "rb") as handle:
            text = handle.read().decode()
        os.makedirs("/output", exist_ok=True)
        out_name = name[:-3] + ".out"
        with open(os.path.join("/output", out_name), "w") as handle:
            handle.write(solve(text))
    else:
        sys.stdout.write(solve(sys.stdin.read()))


if __name__ == "__main__":
    main()
