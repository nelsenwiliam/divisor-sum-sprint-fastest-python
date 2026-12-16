import os
from math import gcd, isqrt, prod

PRIMES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61,
          67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137,
          139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199,
          211, 223, 227, 229, 233, 239, 241, 251, 257, 263, 269, 271, 277,
          281, 283, 293, 307, 311, 313, 317, 331, 337, 347, 349, 353, 359,
          367, 373, 379, 383, 389, 397, 401, 409, 419, 421, 431, 433, 439,
          443, 449, 457, 461, 463, 467, 479, 487, 491, 499, 503, 509, 521,
          523, 541, 547, 557, 563, 569, 571, 577, 587, 593, 599, 601, 607,
          613, 617, 619, 631, 641, 643, 647, 653, 659, 661, 673, 677, 683,
          691, 701, 709, 719, 727, 733, 739, 743, 751, 757, 761, 769, 773,
          787, 797, 809, 811, 821, 823, 827, 829, 839, 853, 857, 859, 863,
          877, 881, 883, 887, 907, 911, 919, 929, 937, 941, 947, 953, 967,
          971, 977, 983, 991, 997)
PRIMORIAL = prod(PRIMES)

# Deterministic Miller-Rabin base sets:
#   n < 4_759_123_141        -> (2, 7, 61)
#   n < 2_152_302_898_747    -> (2, 3, 5, 7, 11)
#   n < 2**64                -> the seven bases below
BASES_BIG = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)

# lcm(1..5000), the Pollard p-1 stage-1 exponent: pow() evaluates
# 2**E mod n in C, and gcd(2**E - 1, n) splits n whenever one prime
# factor p of n has p - 1 dividing E (5000-smooth), which holds for
# roughly a third of hard semiprimes -- far cheaper than the rho walk
# it replaces. Embedded as a constant so no sieve runs at startup.
P1_EXP = int(
    "5c849d3f7b1301f3e296b1bb6a844d60f114eee385099da9af2d61e32d75c44a920d599cdc08aad7a1481607f536e2ab1014"
    "f359f5199795da3274e43417f5b4c1984d9103f3d09a67cc314cfab8a1e75638abf100798891aa51e5fe72ee6ed5edb88c34"
    "2a4bf95c71664c03b3fcdca6f420f08e17d1faa77c86a0ee4f07e04beb764ccf291e4bc12f750fc16f2c3b61697548e3747c"
    "415ed48288eea44518360daa8728baaf1d83137e2f65aa395cd85d8297e10cfdaea779b900717f420277b23874b6beb69d5d"
    "505ff66674237b5f9915d9cc3af0f2b442adad1cd3eb6a9e6168b505308634ce72f7b45fc2ca72735ac6a4ef800a267df69f"
    "0b3c4320cfc4587114f2f5883d63727ab6710cd0316c16ceef4f95a13647c64f0415ef49c285b6186334ba8e93ea60006e3a"
    "cf340a7ad63fdc0dfb47a8e85ccfb5995e96cdc74337e71196d3fd2b684a97db6a9ea4c400259b3c8a4e8e2fd673487755e7"
    "1671f861a806c610a9bce94aa01cbc474823d0466bf54dd3d65a98015e56365c90358c3900dde06b61f6d4a44d3b50805f2b"
    "e8b43baa4106388415e2da65ff9efab77c44e0ef6abec7cefcba297e46128c0247c0497c6152b8ac300293693d1e9a10b049"
    "1362eb4e4b88a031aff1c7d20d31e600186d99760d4d918fd754a93db2a465bbb52a3f9dd4c3d3a73e4279845ac34e11e454"
    "72abb868c80f14191a9ab4cde8b828ecb53659e300db665887fa40675d5ec26907bd56b9261efaf43b31a19e279eb57b03a9"
    "e8f4b328f1ca697554b0d38dc8c7125265e28ffbdff7c5f12653dc30a1ab8da7933590a19b916a4a5d7617cb200aad1785d3"
    "38b15de6dc4c58a776545ced8162da674760dcdda408c08b8d0a2a54ffff2c2da6701165763849d39ea4b9c38d119fe87689"
    "6e04646977dc45921f8606f69ae957b6e431b04953b93c802c1937cb514e3cd3670e7ba4fa2ed700edf413359846cb59bee2"
    "37b1abbbf8fd6b190a840f3b9ee1d3f1ccf8a2facfe9e1e0774e02425a85d39b85b42ad6d5100e9fd8da3f3f79973e1e5a2c"
    "542a863f23f15428da17d92cf4bb5826e7859f7e4780c7c221b645ed522428c914ad5c94888d856b8dc6c0bc95aa8cf07cff"
    "16a0720458bec5d40ec93d2af8b480f02e9c30e7a2eca80f54d46d863bbcf64e2097391f8950528a43cbf93520a5ae9a0a9a"
    "a6bf0640b1db147f5414f13e30120f6a18a5fc7ccfeded6e95301d31e500ef5ad5cf66f4fb70548ccac5537a7b2474ea38bf"
    "000", 16)


def is_prime(n):
    """Exact for n < 2**64. Caller guarantees n > 1000 and coprime to
    every prime below 1000 (or n is a Pollard split part, likewise)."""
    if n < 4759123141:
        bases = (2, 7, 61)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    else:
        bases = BASES_BIG
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    for a in bases:
        if a % n == 0:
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


def pollard(n):
    """Return a nontrivial factor of composite n (no factor below 1000).
    Brent cycle search, gcd batched every 64 steps, the difference
    product reduced mod n only every 8 steps. Starts away from the
    x^2+1-from-2 walk; retries with the next constant if a walk closes
    without splitting n."""
    c = 5
    p1_done = False
    while True:
        y = 3
        r = 1
        q = 1
        g = 1
        x = 0
        ys = 0
        while g == 1:
            x = y
            rr = r
            while rr >= 8:
                y = (y * y + c) % n; y = (y * y + c) % n
                y = (y * y + c) % n; y = (y * y + c) % n
                y = (y * y + c) % n; y = (y * y + c) % n
                y = (y * y + c) % n; y = (y * y + c) % n
                rr -= 8
            while rr:
                y = (y * y + c) % n
                rr -= 1
            k = 0
            while k < r and g == 1:
                ys = y
                lim = 64 if 64 < r - k else r - k
                while lim >= 8:
                    y = (y * y + c) % n; q *= x - y
                    y = (y * y + c) % n; q *= x - y
                    y = (y * y + c) % n; q *= x - y
                    y = (y * y + c) % n; q *= x - y
                    y = (y * y + c) % n; q *= x - y
                    y = (y * y + c) % n; q *= x - y
                    y = (y * y + c) % n; q *= x - y
                    y = (y * y + c) % n; q = q * (x - y) % n
                    lim -= 8
                while lim:
                    y = (y * y + c) % n
                    q *= x - y
                    lim -= 1
                q %= n
                g = gcd(q, n)
                k += 64
            r *= 2
            if r == 2048 and not p1_done and n > 17592186044416:
                # The walk has not split n in its first ~4094 steps, so
                # the smallest factor is probably large: try one
                # Pollard p-1 stage (C-speed pow) before walking on.
                # Brent state is kept, so a miss costs only the pow.
                p1_done = True
                g = gcd(pow(2, P1_EXP, n) - 1, n)
                if 1 < g < n:
                    return g
                g = 1
        if g != n:
            return g
        # Backtrack one step at a time through the last batch.
        while True:
            ys = (ys * ys + c) % n
            g = gcd(x - ys, n)
            if g > 1:
                break
        if g != n:
            return g
        c += 1


def factor_rest(n, out):
    """Append (prime, exponent) pairs for n >= 1 with no prime factor
    below 1000 to out (merging equal primes)."""
    if n == 1:
        return
    if n < 1000000:
        # Composite would have a factor <= sqrt(n) < 1000: n is prime.
        _add(out, n, 1)
        return
    r = isqrt(n)
    if r * r == n:
        sub = []
        factor_rest(r, sub)
        for p, e in sub:
            _add(out, p, 2 * e)
        return
    if is_prime(n):
        _add(out, n, 1)
        return
    if n > 1099511627776:  # 2**40: a few Fermat steps catch close primes
        a = r + 1
        for _ in range(16):
            b2 = a * a - n
            b = isqrt(b2)
            if b * b == b2:
                factor_rest(a - b, out)
                factor_rest(a + b, out)
                return
            a += 1
    d = pollard(n)
    factor_rest(d, out)
    factor_rest(n // d, out)


def _add(out, p, e):
    for i in range(len(out)):
        if out[i][0] == p:
            out[i] = (p, out[i][1] + e)
            return
    out.append((p, e))


def sigma(x):
    n = x
    result = 1
    g = gcd(n, PRIMORIAL)
    if g > 1:
        # g is the squarefree product of the primes below 1000 dividing
        # n. Trial-divide g only while p*p <= g: a leftover g > 1 is
        # then prime itself.
        for p in PRIMES:
            if p * p > g:
                break
            if g % p == 0:
                e = 0
                while n % p == 0:
                    n //= p
                    e += 1
                result *= (p ** (e + 1) - 1) // (p - 1)
                g //= p
                if g == 1:
                    break
        if g > 1:
            p = g
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            result *= (p ** (e + 1) - 1) // (p - 1)
    if n > 1:
        facs = []
        factor_rest(n, facs)
        for p, e in facs:
            if e == 1:
                result *= p + 1
            else:
                result *= (p ** (e + 1) - 1) // (p - 1)
    return result


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as f:
        data = f.read().split()
    nums = list(map(int, data[1:]))
    cache = {}
    answers = []
    for x in nums:
        v = cache.get(x)
        if v is None:
            v = sigma(x)
            cache[x] = v
        answers.append(str(v))
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join(out_dir, out_name), "w") as f:
        f.write("\n".join(answers))
        f.write("\n")


if __name__ == "__main__":
    main()
