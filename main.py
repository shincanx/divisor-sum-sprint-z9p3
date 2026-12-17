"""Divisor Sum Sprint: exact sigma(X) for up to 128 integers below 2^62.

Pipeline per number: strip prime factors <= 1000 with one primorial gcd,
perfect-square shortcut, deterministic Miller-Rabin for < 2^64, then
Brent Pollard rho (q-product batched 4 steps per modular reduction).
Rho pauses at phase thresholds r = 1024 / 4096 / 16384 to try Williams
p+1 (Lucas sequences, P = 3 / 4 / 5): stage 1 B1 = 2000 by prime-power
ladder, BSGS stage 2 over primes up to 100000. Medium factors are found
by rho before the later pauses, hard semiprimes usually fall to p+1.
Standard library only; reads $MAKEFUN_INPUT_DIR/<id>.in and writes
$MAKEFUN_OUTPUT_DIR/<id>.out.
"""
import os
from math import gcd, isqrt, prod
from itertools import compress, repeat

# (rho phase r at which to pause, Williams P parameter)
SCHEDULE = [(1024, 3), (4096, 4), (16384, 5)]
# Deterministic Miller-Rabin bases for n < 2^64.
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def sieve_primes(limit):
    bs = bytearray(b"\x01") * (limit + 1)
    bs[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if bs[i]:
            bs[i * i::i] = b"\x00" * len(bs[i * i::i])
    return list(compress(range(limit + 1), bs))


SMALL_PRIMES = sieve_primes(2000)
PRIMORIAL = prod(p for p in SMALL_PRIMES if p <= 1000)

_pairs = None


def stage2_pairs():
    """(i, j) with prime q = 512*i + j for 2000 < q <= 100000, built lazily."""
    global _pairs
    if _pairs is None:
        primes = sieve_primes(100000)
        big = [q for q in primes if q > 2000]
        _pairs = list(map(divmod, big, repeat(512)))
    return _pairs


def is_prime(n):
    # n has no prime factor <= 1000 at this point.
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in BASES:
        if a >= n:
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


def lucas_v(k, P, n):
    """V_k(P, 1) mod n by binary ladder (Lucas sequence, Q = 1)."""
    if k == 1:
        return P % n
    a = P % n
    b = (P * P - 2) % n
    for bit in bin(k)[3:]:
        if bit == "0":
            b = (a * b - P) % n
            a = (a * a - 2) % n
        else:
            a = (a * b - P) % n
            b = (b * b - 2) % n
    return a


def williams(n, P0):
    """Williams p+1 factor attempt; returns a nontrivial factor or None."""
    A = P0
    for p in SMALL_PRIMES:
        q = p
        while q * p <= 2000:
            q *= p
        A = lucas_v(q, A, n)
        g = gcd(A - 2, n)
        if g > 1:
            return g if g < n else None
    pairs = stage2_pairs()
    baby = [2, A]
    for _ in range(2, 512):
        baby.append((A * baby[-1] - baby[-2]) % n)
    vd = lucas_v(512, A, n)
    giants = [2, vd]
    for _ in range(2, 100000 // 512 + 2):
        giants.append((vd * giants[-1] - giants[-2]) % n)
    qprod = 1
    for s in range(0, len(pairs), 1024):
        terms = [giants[i] - baby[j] for i, j in pairs[s:s + 1024]]
        for t in range(0, len(terms), 16):
            qprod = qprod * (prod(terms[t:t + 16]) % n) % n
            g = gcd(qprod, n)
            if g > 1:
                if g < n:
                    return g
                for term in terms:
                    g = gcd(term, n)
                    if 1 < g < n:
                        return g
                qprod = 1
    return None


def brent_factor(n, use_williams):
    """Brent Pollard rho with Williams p+1 pauses; returns a factor of n."""
    # Polynomial/start derived from n: avoids walks tuned against x^2+1 from 2.
    c = 11 + (n % 89)
    y = 2 + ((n >> 40) % 997)
    while True:
        g = 1
        r = 1
        q = 1
        schedule = list(SCHEDULE) if use_williams else []
        while g == 1:
            x = y
            adv = r // 2 if r > 1 else 1
            aa = adv
            while aa >= 8:
                y = (y * y + c) % n; y = (y * y + c) % n
                y = (y * y + c) % n; y = (y * y + c) % n
                y = (y * y + c) % n; y = (y * y + c) % n
                y = (y * y + c) % n; y = (y * y + c) % n
                aa -= 8
            for _ in range(aa):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                step = 128 if r - k > 128 else r - k
                for _ in range(step // 4):
                    y = (y * y + c) % n; q = q * (x - y)
                    y = (y * y + c) % n; q = q * (x - y)
                    y = (y * y + c) % n; q = q * (x - y)
                    y = (y * y + c) % n; q = q * (x - y) % n
                for _ in range(step % 4):
                    y = (y * y + c) % n; q = q * (x - y) % n
                g = gcd(q, n)
                k += 128
            if g == 1 and schedule and r >= schedule[0][0]:
                f = williams(n, schedule.pop(0)[1])
                if f:
                    return f
            r <<= 1
        if g < n:
            return g
        # g == n: backtrack through the last block step by step.
        while True:
            ys = (ys * ys + c) % n
            g = gcd(x - ys, n)
            if g > 1:
                break
        if 1 < g < n:
            return g
        # Degenerate walk (both factors collided together): new polynomial.
        c += 2
        y += 1
        use_williams = False


def factorize(n, out):
    """Add the prime factorization of n into dict out (prime -> exponent)."""
    if n == 1:
        return
    g = gcd(n, PRIMORIAL)
    if g > 1:
        for p in SMALL_PRIMES:
            if p > 1000 or p * p > g:
                break
            if g % p == 0:
                e = 0
                while n % p == 0:
                    n //= p
                    e += 1
                out[p] = out.get(p, 0) + e
                while g % p == 0:
                    g //= p
        if n == 1:
            return
    r = isqrt(n)
    if r * r == n:
        sub = {}
        factorize(r, sub)
        for p, e in sub.items():
            out[p] = out.get(p, 0) + 2 * e
        return
    if is_prime(n):
        out[n] = out.get(n, 0) + 1
        return
    f = brent_factor(n, n.bit_length() >= 45)
    factorize(f, out)
    factorize(n // f, out)


def sigma(n):
    """Sum of all positive divisors of n, exact."""
    if n == 1:
        return 1
    fac = {}
    factorize(n, fac)
    total = 1
    for p, e in fac.items():
        term = 1
        pw = 1
        for _ in range(e):
            pw *= p
            term += pw
        total *= term
    return total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    name = [f for f in os.listdir(in_dir) if f.endswith(".in")][0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read().split()
    nums = list(map(int, data[1:1 + int(data[0])]))
    cache = {}
    lines = []
    for x in nums:
        v = cache.get(x)
        if v is None:
            v = sigma(x)
            cache[x] = v
        lines.append(str(v))
    out_dir = os.environ.get('MAKEFUN_OUTPUT_DIR', '/output')
    with open(os.path.join(out_dir, os.path.basename(name)[:-3] + '.out'), 'w') as fh:
        fh.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
