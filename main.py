"""Sum of divisors for up to 128 integers below 2^62.

Each value is factored, then sigma is built from the prime exponents:
for p**e in the factorization, multiply by (p**(e+1) - 1) // (p - 1).
Factoring strips small primes first, proves primality with a
deterministic Miller-Rabin base set for < 2^64, and splits the rest
with Brent's variant of Pollard's rho.
"""

import os
from math import gcd, isqrt

# Deterministic strong-test bases, valid for every n < 2^64, so the
# pseudoprimes and Carmichael numbers in the tests cannot slip past.
WITNESSES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def small_primes(limit=1000):
    """All primes up to limit, by a plain sieve of Eratosthenes."""
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * len(sieve[i * i :: i])
    return [i for i in range(limit + 1) if sieve[i]]


TRIAL = small_primes()


def is_prime(n):
    """Exact primality for n < 2^64 via deterministic Miller-Rabin."""
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    odd, twos = n - 1, 0
    while odd % 2 == 0:
        odd //= 2
        twos += 1
    for base in WITNESSES:
        a = base % n
        if a == 0:
            continue
        x = pow(a, odd, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(twos - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def rho_split(n):
    """A nontrivial divisor of composite n, by Brent's Pollard rho.

    Differences are multiplied together and one gcd is taken per block
    of 128 steps; if a block overshoots to gcd == n the block is
    replayed step by step, and if that still fails the polynomial
    constant moves on (some inputs defeat x^2 + 1 from 2).
    """
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    const = 1
    while True:
        y, span, prod, g = 2, 1, 1, 1
        while g == 1:
            anchor = y
            for _ in range(span):
                y = (y * y + const) % n
            done = 0
            while done < span and g == 1:
                saved = y
                for _ in range(min(128, span - done)):
                    y = (y * y + const) % n
                    prod = prod * (anchor - y) % n
                g = gcd(prod, n)
                done += 128
            span *= 2
        if g == n:
            g = 1
            while g == 1:
                saved = (saved * saved + const) % n
                g = gcd(anchor - saved, n)
        if g != n:
            return g
        const += 1


def collect(n, bag):
    """Append the prime factors of n (with multiplicity) to bag."""
    if n == 1:
        return
    if is_prime(n):
        bag.append(n)
        return
    root = isqrt(n)
    if root * root == n:
        collect(root, bag)
        collect(root, bag)
        return
    d = rho_split(n)
    collect(d, bag)
    collect(n // d, bag)


def sigma(value):
    """Sum of every positive divisor of value, 1 and value included."""
    rest = value
    exponents = {}
    for p in TRIAL:
        if p * p > rest:
            break
        while rest % p == 0:
            exponents[p] = exponents.get(p, 0) + 1
            rest //= p
        if rest == 1:
            break
    if rest > 1:
        bag = []
        collect(rest, bag)
        for p in bag:
            exponents[p] = exponents.get(p, 0) + 1
    total = 1
    for p, e in exponents.items():
        total *= (pow(p, e + 1) - 1) // (p - 1)
    return total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = next(f for f in os.listdir(in_dir) if f.endswith(".in"))
    with open(os.path.join(in_dir, name), "rb") as fh:
        numbers = list(map(int, fh.read().split()))
    # Repeated values in one case are answered from a memo: factoring
    # the same hard semiprime twice would waste the whole time cap.
    memo = {}
    answers = []
    for x in numbers[1 : 1 + numbers[0]]:
        if x not in memo:
            memo[x] = str(sigma(x))
        answers.append(memo[x])
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
        fh.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
