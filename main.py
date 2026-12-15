"""Fastest pure-Python factorer for batches of up to 128 integers below 2^62.

Pipeline, cheapest C-accelerated test first:
  1. One gcd against the primorial of all primes up to B strips every small
     prime factor of a number at once (factoring that gcd then names them).
  2. Deterministic Miller-Rabin (the 7-base set valid below 2^64) proves
     primality of what is left; built-in pow does the modular exponentiation.
  3. Perfect squares/cubes are split with isqrt / a float cube root, so a
     squared billion-scale prime never reaches the rho walk.
  4. Remaining hard composites are factored by Brent's Pollard rho run in
     batches of three over the product of their moduli: one big-int step
     advances three walks at once, the difference product is gcd-checked
     every 64 steps, and a solved modulus drops out (state reduced modulo
     the shrunken product) so the batch never pays for finished numbers.
Everything is deterministic: fixed polynomial constants, no randomness, no
network, standard library only.
"""

import os
import sys
from math import gcd, isqrt, prod

# Deterministic strong-test bases for every integer below 2^64.
MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(m):
    """Deterministic Miller-Rabin for m < 2^64 (m is odd, no tiny factor)."""
    if m < 2:
        return False
    d = m - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in MR_BASES:
        a %= m
        if a == 0:
            continue
        x = pow(a, d, m)
        if x == 1 or x == m - 1:
            continue
        for _ in range(s - 1):
            x = x * x % m
            if x == m - 1:
                break
        else:
            return False
    return True


def sieve_primes(limit):
    """All primes up to limit via a bytearray slice sieve."""
    flags = bytearray(b"\x01") * (limit + 1)
    flags[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if flags[i]:
            flags[i * i :: i] = b"\x00" * len(flags[i * i :: i])
    return [i for i, v in enumerate(flags) if v]


def product_tree(values):
    """Product of many ints by pairwise multiplication (balanced sizes)."""
    level = list(values)
    while len(level) > 1:
        nxt = [a * b for a, b in zip(level[::2], level[1::2])]
        if len(level) % 2:
            nxt.append(level[-1])
        level = nxt
    return level[0] if level else 1


class SmallFactorStripper:
    """Strip prime factors <= bound with one primorial gcd per number."""

    def __init__(self, bound):
        self.bound = bound
        self.primes = sieve_primes(bound)
        self.primorial = product_tree(self.primes)

    def strip(self, n, factors):
        """Append every prime factor of n up to bound; return the cofactor.

        The gcd g is the product of the distinct small prime factors, so
        factoring g itself (trial primes only up to sqrt of what remains,
        the leftover being prime) names them without scanning every prime
        against n.
        """
        g = gcd(n, self.primorial)
        if g == 1:
            return n
        for p in self.primes:
            if p * p > g:
                break
            if g % p == 0:
                while n % p == 0:
                    n //= p
                    factors.append(p)
                g //= p
                if g == 1:
                    return n
        if g > 1:
            while n % g == 0:
                n //= g
                factors.append(g)
        return n


def cube_root(m):
    """Exact integer cube root of m, or None when m is not a perfect cube."""
    r = round(m ** (1.0 / 3.0))
    for cand in (r - 2, r - 1, r, r + 1, r + 2):
        if cand > 1 and cand * cand * cand == m:
            return cand
    return None


def rho_one(m, c):
    """One nontrivial factor of composite m via Brent's Pollard rho."""
    y = 2
    r = 1
    q = 1
    while r <= 1 << 24:
        x = y
        for _ in range(r):
            y = (y * y + c) % m
        k = 0
        while k < r:
            ys = y
            block = min(128, r - k)
            for _ in range(block):
                y = (y * y + c) % m
                q = q * (x - y) % m
            g = gcd(q, m)
            if g == m:
                # Both factors landed in one block: replay it step by step.
                for _ in range(block):
                    ys = (ys * ys + c) % m
                    g = gcd(x - ys, m)
                    if g > 1:
                        break
            if g > 1:
                return g if g < m else None
            k += block
        r <<= 1
    return None


def rho_batch(moduli):
    """Factor up to 3 hard composites with one shared rho walk.

    The walk runs modulo N = product of the moduli, so each big-int step
    advances every walk at once. Returns {index: factor}; an index missing
    from the result is retried by the caller with a plain single rho.
    """
    active = dict(enumerate(moduli))
    found = {}
    big_n = prod(moduli)
    c = 12345
    y = 2
    r = 1
    q = 1
    while active and r <= 1 << 24:
        x = y
        for _ in range(r):
            y = (y * y + c) % big_n
        k = 0
        while k < r and active:
            ys = y
            block = min(64, r - k)
            for _ in range(block):
                y = (y * y + c) % big_n
                q = q * (x - y) % big_n
            g = gcd(q, big_n)
            if g > 1:
                solved = []
                stuck = []
                for idx, m in active.items():
                    d = gcd(g, m)
                    if 1 < d < m:
                        solved.append((idx, d))
                    elif d == m:
                        stuck.append(idx)
                # A modulus whose both factors hit in this block is
                # replayed step by step against its own residue.
                for idx in stuck:
                    m = active[idx]
                    xi = x % m
                    yi = ys % m
                    d = 1
                    for _ in range(block):
                        yi = (yi * yi + c) % m
                        d = gcd(xi - yi, m)
                        if d > 1:
                            break
                    if 1 < d < m:
                        solved.append((idx, d))
                    else:
                        del active[idx]  # caller retries it singly
                for idx, d in solved:
                    found[idx] = d
                    del active[idx]
                if not active:
                    break
                # Shrink the modulus; residues of the survivors are kept.
                big_n = prod(active.values())
                y %= big_n
                x %= big_n
                q = 1
            k += block
        r <<= 1
    return found


def resolve(m, factors, queue, bound):
    """Classify a cofactor: prime, perfect power, or queue it as hard."""
    if m == 1:
        return
    if m < bound * bound or is_prime(m):
        factors.append(m)
        return
    root = isqrt(m)
    if root * root == m:
        resolve(root, factors, queue, bound)
        resolve(root, factors, queue, bound)
        return
    root = cube_root(m)
    if root is not None:
        resolve(root, factors, queue, bound)
        resolve(root, factors, queue, bound)
        resolve(root, factors, queue, bound)
        return
    queue.append((m, factors))


def factor_batch(numbers):
    """Prime factor list (non-decreasing) for every number in the batch."""
    count = len(numbers)
    bound = 1000 if count <= 8 else 3000 if count <= 32 else 10000
    stripper = SmallFactorStripper(bound)
    results = {}
    queue = []
    pending = {}
    for n in numbers:
        if n in results or n in pending:
            continue
        factors = []
        pending[n] = factors
        if n < 2:
            continue
        cofactor = stripper.strip(n, factors)
        resolve(cofactor, factors, queue, bound)
    attempt = 0
    while queue:
        group, queue = queue[:3], queue[3:]
        moduli = [m for m, _ in group]
        found = rho_batch(moduli) if len(moduli) > 1 else {}
        for idx, (m, factors) in enumerate(group):
            d = found.get(idx)
            while d is None:
                attempt += 1
                d = rho_one(m, 12345 + 7919 * attempt)
            resolve(d, factors, queue, bound)
            resolve(m // d, factors, queue, bound)
    for n, factors in pending.items():
        factors.sort()
        results[n] = factors
    return [results[n] for n in numbers]


def main():
    in_dir = "/input"
    names = []
    if os.path.isdir(in_dir):
        names = sorted(f for f in os.listdir(in_dir) if f.endswith(".in"))
    if names:
        with open(os.path.join(in_dir, names[0]), "rb") as fh:
            data = fh.read()
    else:
        data = sys.stdin.buffer.read()
    values = [int(tok) for tok in data.split()]
    if not values:
        return
    numbers = values[1 : 1 + values[0]]
    text = "\n".join(
        " ".join(map(str, factors)) for factors in factor_batch(numbers)
    )
    if names:
        os.makedirs("/output", exist_ok=True)
        out_name = names[0][:-3] + ".out"
        with open(os.path.join("/output", out_name), "w") as fh:
            fh.write(text + "\n")
    else:
        sys.stdout.write(text + "\n")


if __name__ == "__main__":
    main()
