#!/usr/bin/env python3
"""Sum of all positive divisors for up to 128 integers below 2**62.

Input format: first integer N, then N integers X (2 <= X <= 2**62 - 1).
Output: N lines, line i is sigma(X_i), the sum of all positive divisors.

Method, fastest first:
  1. trial division by the primes up to 1000 (strips small factors);
  2. deterministic Miller-Rabin for 64-bit integers (primes finish here);
  3. Pollard's rho with Brent's cycle detection and batched gcd for the
     remaining composite cofactors;
  4. sigma from the prime factorisation, sigma being multiplicative.

In the grader the case file is the only file in MAKEFUN_INPUT_DIR
(default /input) and the answer goes to the matching .out file in
MAKEFUN_OUTPUT_DIR (default /output).  With no input file present the
program reads stdin and writes stdout, which is how it is tested locally.
"""

import os
import random
import sys
from math import gcd, isqrt

# Primes up to 1000, by a tiny sieve at import time (microseconds).
def _sieve(limit=1000):
    flags = bytearray(b"\x01") * (limit + 1)
    flags[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if flags[i]:
            flags[i * i :: i] = b"\x00" * len(flags[i * i :: i])
    return [i for i in range(limit + 1) if flags[i]]


_SMALL_PRIMES = _sieve()

# Deterministic Miller-Rabin bases for every integer below 2**64.
_MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)

# Fixed seed: the factorisation path (and therefore the run time profile)
# is the same on every run; the answers never depend on it.
_RNG = random.Random(0x5EED)


def is_prime(n):
    """Deterministic primality test for n < 2**64."""
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in _MR_BASES:
        if a % n == 0:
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
    """Return a nontrivial factor of the odd composite n."""
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    randrange = _RNG.randrange
    while True:
        y = randrange(n)
        c = randrange(1, n)
        g = r = q = 1
        ys = y
        x = y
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
                q = 1
                k += 128
            r <<= 1
        if g == n:
            # The batch caught both factors at once; walk it again one
            # step at a time to separate them.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
            if g == n:
                continue  # unlucky polynomial; draw another
        return g


# Cofactor factorisations seen so far, shared across the whole case:
# repeated numbers and numbers sharing a hard cofactor factor only once.
_FACTOR_CACHE = {}


def _factor_into(n, factors):
    """Add the prime factorisation of n > 1 into the dict `factors`."""
    cached = _FACTOR_CACHE.get(n)
    if cached is not None:
        for p, e in cached.items():
            factors[p] = factors.get(p, 0) + e
        return
    own = {}
    stack = [n]
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        if is_prime(m):
            own[m] = own.get(m, 0) + 1
            continue
        root = isqrt(m)
        if root * root == m:
            stack.append(root)
            stack.append(root)
            continue
        d = _pollard_brent(m)
        stack.append(d)
        stack.append(m // d)
    _FACTOR_CACHE[n] = own
    for p, e in own.items():
        factors[p] = factors.get(p, 0) + e


def divisor_sum(n):
    """sigma(n): sum of all positive divisors of n (n >= 1)."""
    if n <= 1:
        return n  # sigma(1) = 1; 0 is outside the task's range
    factors = {}
    m = n
    for p in _SMALL_PRIMES:
        if p * p > m:
            break
        if m % p == 0:
            e = 0
            while m % p == 0:
                m //= p
                e += 1
            factors[p] = e
            if m == 1:
                break
    if m > 1:
        _factor_into(m, factors)
    result = 1
    for p, e in factors.items():
        # 1 + p + ... + p**e, exact integer arithmetic throughout.
        result *= (pow(p, e + 1) - 1) // (p - 1)
    return result


def solve_text(text):
    """Parse one case's text and return the answer text."""
    values = list(map(int, text.split()))
    if not values:
        return ""
    count, numbers = values[0], values[1:]
    if len(numbers) < count:
        # Tolerate a file that holds bare numbers with no leading count.
        numbers = values
    else:
        numbers = numbers[:count]
    cache = {}
    lines = []
    for x in numbers:
        answer = cache.get(x)
        if answer is None:
            answer = divisor_sum(x)
            cache[x] = answer
        lines.append(str(answer))
    return "\n".join(lines) + "\n"


def main(argv):
    if len(argv) >= 3:
        with open(argv[1], "r", encoding="utf-8") as fh:
            answer = solve_text(fh.read())
        with open(argv[2], "w", encoding="utf-8") as fh:
            fh.write(answer)
        return 0

    input_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    output_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    try:
        names = sorted(name for name in os.listdir(input_dir)
                       if name.endswith(".in"))
    except OSError:
        names = []
    if names:
        os.makedirs(output_dir, exist_ok=True)
        for name in names:
            with open(os.path.join(input_dir, name), "r",
                      encoding="utf-8") as fh:
                answer = solve_text(fh.read())
            out_name = name[:-3] + ".out"
            with open(os.path.join(output_dir, out_name), "w",
                      encoding="utf-8") as fh:
                fh.write(answer)
        return 0

    sys.stdout.write(solve_text(sys.stdin.read()))
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
