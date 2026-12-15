"""Factor up to 128 integers below 2^62 into primes, fast.

Reads the single /input/<id>.in file (line 1 is N, then N integers)
and writes /output/<id>.out with one line per integer: its prime
factors in non-decreasing order, separated by single spaces.
Falls back to stdin/stdout when there is no input file, for local use.

Method: trial division by the primes below 1000, a deterministic
Miller-Rabin test for numbers below 2^64, and Pollard's rho with
Brent's cycle search and a gcd every 128 steps for the rest.
"""

import math
import os
import sys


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

# Testing these seven bases decides primality for every n < 2^64.
_MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    if n < 2:
        return False
    for p in SMALL_PRIMES:
        if p * p > n:
            return True
        if n % p == 0:
            return n == p
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in _MR_BASES:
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


def _pollard_brent(n):
    """Return a non-trivial divisor of the odd composite n."""
    if n % 2 == 0:
        return 2
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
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
                for _ in range(min(128, r - k)):
                    y = (y * y + c) % n
                    q = q * abs(x - y) % n
                g = math.gcd(q, n)
                k += 128
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = math.gcd(abs(x - ys), n)
        if g != n:
            return g
        c += 1


def factor(n):
    """Return the prime factors of n in non-decreasing order."""
    factors = []
    for p in SMALL_PRIMES:
        if p * p > n:
            break
        while n % p == 0:
            factors.append(p)
            n //= p
        if n == 1:
            break
    stack = [n] if n > 1 else []
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        if is_prime(m):
            factors.append(m)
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
    lines = [" ".join(map(str, factor(x))) for x in values[1:1 + count]]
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
