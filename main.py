# Divisor-sum (sigma) for up to 128 integers below 2^62, fastest Python.
# Coordinator pass run206: fuzz 2355 cases 0 bad, hard128 bench 0.156s;
# Pollard-Brent packed in groups of 10 was the tuned optimum.
#
# sigma is multiplicative, so the work is exact factorisation:
#   sigma(prod p^e) = prod (p^(e+1) - 1) / (p - 1).
#
# Factorisation pipeline, tuned for a mix of a few hard semiprimes and
# many primes / smooth / prime-power inputs:
#   1. Strip prime factors <= 251 by trial division, then primes
#      257..1009 with one gcd against their product (C speed),
#      extracting only primes that actually divide the input.
#   2. Perfect squares split via math.isqrt, perfect cubes directly.
#      Primality is deterministic Miller-Rabin with size-adaptive
#      bases (the known 7-base set below 2^64), so strong
#      pseudoprimes and Carmichael numbers are judged exactly.
#   3. Remaining composites go to Pollard's rho (Brent cycle search,
#      gcd batched every 128 steps) run on groups of ten numbers at
#      once: the state Y lives modulo N = product of the group
#      moduli, and Y -> Y*Y + C acts componentwise, so one
#      Python-level iteration advances every member's rho sequence.
#      A batched gcd hit identifies which members split; they leave
#      the group and the packed modulus shrinks, so easy members
#      stop costing anything while hard ones continue.
# Duplicates are factored once.  Everything is deterministic.
import os
import sys
from math import gcd, isqrt


def _primes_upto(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i::i] = b"\x00" * ((limit - i * i) // i + 1)
    return [i for i in range(limit + 1) if sieve[i]]


_PRIMES = _primes_upto(1009)
# Tuples: iterated in the hot strip loop, never mutated.
SMALL = tuple(p for p in _PRIMES if 2 < p <= 251)
CHUNK_PRIMES = tuple(p for p in _PRIMES if p > 251)
CHUNK_P = 1
for _p in CHUNK_PRIMES:
    CHUNK_P *= _p
MAGIC = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    # Deterministic Miller-Rabin for n < 2^64.  Caller guarantees n is
    # odd and coprime to all primes <= 251 (or a factor of such an n).
    if n < 4294967296:
        bases = (2, 7, 61)              # deterministic below 2^32
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    elif n < 3474749660383:
        bases = (2, 3, 5, 7, 11, 13)
    else:
        bases = MAGIC                   # deterministic below 2^64
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    for a in bases:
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


def strip_small(x, out):
    # Append prime factors <= 1009 of x to out; return the leftover
    # (1, a prime, or a composite coprime to all primes <= 1009).
    if x % 2 == 0:
        tz = (x & -x).bit_length() - 1
        out.extend([2] * tz)
        x >>= tz
        if x == 1:
            return 1
    for p in SMALL:
        if p * p > x:
            break
        if x % p == 0:
            x //= p
            out.append(p)
            while x % p == 0:
                x //= p
                out.append(p)
            if x == 1:
                return 1
    if x > 251 * 251:
        g = gcd(x, CHUNK_P)
        if g > 1:
            gg = g
            for p in CHUNK_PRIMES:
                if p * p > gg:
                    break
                if gg % p == 0:
                    while gg % p == 0:
                        gg //= p
                    while x % p == 0:
                        x //= p
                        out.append(p)
                    if x == 1:
                        return 1
            if gg > 1:
                # gg is one prime in 257..1009: every prime factor of
                # gg is >= 257, and a composite gg would have been
                # fully split by the loop above.
                while x % gg == 0:
                    x //= gg
                    out.append(gg)
                if x == 1:
                    return 1
    return x


def batch_rho(jobs, results, retry):
    # Pollard-Brent on jobs [owner, n, c] sharing polynomial constant
    # c, packed modulo N = prod(n).  Split jobs append
    # (owner, factor, cofactor) to results; a rho failure appends the
    # job to retry with c + 1.
    N = 1
    for job in jobs:
        N *= job[1]
    C = jobs[0][2]
    Y = 2
    X = 2
    r = 1
    active = list(range(len(jobs)))
    while active:
        X = Y
        for _ in range(r):              # advance phase, no gcd product
            Y = (Y * Y + C) % N
        k = 0
        while k < r and active:         # comparison phase against X
            t = 128 if r - k > 128 else r - k
            Yb = Y                      # batch start, for backtracking
            Q = 1
            for _ in range(t):
                Y = (Y * Y + C) % N
                Q = Q * (X - Y) % N
            k += t
            if gcd(Q, N) == 1:
                continue
            still = []
            for idx in active:
                owner, n, c = jobs[idx]
                gi = gcd(Q, n)
                if gi == 1:
                    still.append(idx)
                elif gi == n:
                    # Q hit both factors (or a cycle): replay this
                    # component alone, one gcd per step.
                    xi = X % n
                    yi = Yb % n
                    found = 0
                    for _ in range(t):
                        yi = (yi * yi + c) % n
                        gg = gcd(xi - yi, n)
                        if gg == n:
                            found = -1
                            break
                        if gg > 1:
                            found = gg
                            break
                    if found > 1:
                        results.append((owner, found, n // found))
                    else:
                        retry.append([owner, n, c + 1])
                else:
                    results.append((owner, gi, n // gi))
            active = still
            if active:                  # shrink the packed modulus
                N = 1
                for idx in active:
                    N *= jobs[idx][1]
                Y %= N
                X %= N
        r <<= 1
        if r > (1 << 23):
            for idx in active:
                owner, n, c = jobs[idx]
                retry.append([owner, n, c + 1])
            return


def factor_all(xs):
    # xs: unique ints; returns a sorted prime-factor list per input.
    outs = [[] for _ in xs]
    jobs = []
    prime_cache = {}
    stack = []

    def classify(owner, m):
        # m > 1, coprime to primes <= 1009 (or a factor of such an m).
        if m == 1:
            return
        s = isqrt(m)
        if s * s == m:
            stack.append((owner, s))
            stack.append((owner, s))
            return
        pr = prime_cache.get(m)
        if pr is None:
            pr = is_prime(m)
            prime_cache[m] = pr
        if pr:
            outs[owner].append(m)
            return
        cr = round(m ** (1.0 / 3.0))
        for cand in (cr - 1, cr, cr + 1):
            if cand > 1 and cand * cand * cand == m:
                stack.append((owner, cand))
                stack.append((owner, cand))
                stack.append((owner, cand))
                return
        jobs.append([owner, m, 1])

    for i, x in enumerate(xs):
        m = strip_small(x, outs[i])
        if m > 1:
            if m < 251 * 251:
                outs[i].append(m)       # trial division exhausted
            else:
                stack.append((i, m))
        while stack:
            owner, m = stack.pop()
            classify(owner, m)
    while jobs:
        jobs.sort(key=lambda j: (j[2], -j[1]))
        cur, jobs = jobs, []
        retry = []
        results = []
        i = 0
        while i < len(cur):
            j = i
            while j < len(cur) and cur[j][2] == cur[i][2] and j - i < 10:
                j += 1
            batch_rho(cur[i:j], results, retry)
            i = j
        jobs.extend(retry)
        for owner, d, co in results:
            stack.append((owner, d))
            stack.append((owner, co))
            while stack:
                o, m = stack.pop()
                classify(o, m)
    for o in outs:
        o.sort()
    return outs


def sigma_of(factors):
    # Multiplicative sigma from a sorted prime-factor list.
    total = 1
    i = 0
    n = len(factors)
    while i < n:
        p = factors[i]
        term = 1
        power = 1
        while i < n and factors[i] == p:
            power *= p
            term += power
            i += 1
        total *= term
    return total


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    xs = nums[1:1 + nums[0]]
    uniq = list(dict.fromkeys(xs))
    lut = {x: sigma_of(f) for x, f in zip(uniq, factor_all(uniq))}
    return "\n".join(str(lut[x]) for x in xs) + "\n"


def main():
    inp = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    try:
        names = os.listdir(inp)
    except OSError:
        names = []
    if names:
        name = names[0]
        with open(os.path.join(inp, name), "rb") as f:
            data = f.read()
        outp = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
        os.makedirs(outp, exist_ok=True)
        out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
        with open(os.path.join(outp, out_name), "w") as f:
            f.write(solve(data))
    else:
        sys.stdout.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
