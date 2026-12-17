import os
from math import gcd

# Primes below 1000, for trial division.
SMALL_PRIMES = (
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61,
    67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137,
    139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211,
    223, 227, 229, 233, 239, 241, 251, 257, 263, 269, 271, 277, 281, 283,
    293, 307, 311, 313, 317, 331, 337, 347, 349, 353, 359, 367, 373, 379,
    383, 389, 397, 401, 409, 419, 421, 431, 433, 439, 443, 449, 457, 461,
    463, 467, 479, 487, 491, 499, 503, 509, 521, 523, 541, 547, 557, 563,
    569, 571, 577, 587, 593, 599, 601, 607, 613, 617, 619, 631, 641, 643,
    647, 653, 659, 661, 673, 677, 683, 691, 701, 709, 719, 727, 733, 739,
    743, 751, 757, 761, 769, 773, 787, 797, 809, 811, 821, 823, 827, 829,
    839, 853, 857, 859, 863, 877, 881, 883, 887, 907, 911, 919, 929, 937,
    941, 947, 953, 967, 971, 977, 983, 991, 997,
)
PRIMORIAL = 1
for _p in SMALL_PRIMES:
    PRIMORIAL *= _p

# Deterministic Miller-Rabin bases for every n < 2**64.
MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)

# A cofactor left after trial division has all prime factors >= 1009, so
# below 1009**2 it must be prime.
PRIME_BELOW = 1009 * 1009

# Solo Brent rounds (r = 1, 2, ..., SOLO_R) run before a composite
# cofactor is considered hard enough to pack with others.
SOLO_R = 256
BATCH = 128  # rho steps between gcd checks


def is_prime(n):
    """Deterministic primality for odd n >= PRIME_BELOW, n < 2**64.

    Small n use the first prime bases, valid below the smallest strong
    pseudoprime to those bases (25326001, 3215031751, 2152302898747 and
    3474749660383 for 3, 4, 5 and 6 bases); larger n use the seven bases
    known to decide every n < 2**64.
    """
    if n < 25326001:
        bases = (2, 3, 5)
    elif n < 3215031751:
        bases = (2, 3, 5, 7)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    elif n < 3474749660383:
        bases = (2, 3, 5, 7, 11, 13)
    else:
        bases = MR_BASES
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    for a in bases:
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


def _advance(y, c, mod, steps):
    """steps iterations of y = y*y + c (mod mod), unrolled by 8."""
    for _ in range(steps >> 3):
        y = (y * y + c) % mod
        y = (y * y + c) % mod
        y = (y * y + c) % mod
        y = (y * y + c) % mod
        y = (y * y + c) % mod
        y = (y * y + c) % mod
        y = (y * y + c) % mod
        y = (y * y + c) % mod
    for _ in range(steps & 7):
        y = (y * y + c) % mod
    return y


def _advance_q(y, x, c, mod, q, steps):
    """steps iterations, accumulating q *= x - y; q reduced every 8 steps.

    Deferring the reduction of q (it grows by ~62 bits per lane-step)
    is cheaper than a modular multiplication per step.
    """
    for _ in range(steps >> 3):
        y = (y * y + c) % mod
        q *= x - y
        y = (y * y + c) % mod
        q *= x - y
        y = (y * y + c) % mod
        q *= x - y
        y = (y * y + c) % mod
        q *= x - y
        y = (y * y + c) % mod
        q *= x - y
        y = (y * y + c) % mod
        q *= x - y
        y = (y * y + c) % mod
        q *= x - y
        y = (y * y + c) % mod
        q *= x - y
        q %= mod
    for _ in range(steps & 7):
        y = (y * y + c) % mod
        q *= x - y
    return y, q % mod


def _backtrack(n, x, ys, c, steps):
    """Replay one batch step by step; return the factor it contains.

    Returns n itself if the batch only contains a full-cycle hit, in
    which case the caller retries with a different polynomial.
    """
    for _ in range(steps):
        ys = (ys * ys + c) % n
        g = gcd(x - ys, n)
        if g > 1:
            return g
    return n


def pollard_brent(n, c, y):
    """Return a nontrivial factor of composite n (Brent's rho, batch gcd).

    Deterministic start and polynomial derived from n by the caller, so
    repeated runs write identical bytes; c is bumped if a walk fails.
    """
    while True:
        g = 1
        r = 1
        q = 1
        x = ys = 0
        lim = 0
        while g == 1:
            x = y
            y = _advance(y, c, n, r)
            k = 0
            while k < r and g == 1:
                ys = y
                lim = BATCH if BATCH < r - k else r - k
                y, q = _advance_q(y, x, c, n, q, lim)
                g = gcd(q, n)
                k += lim
            r <<= 1
        if g == n:
            g = _backtrack(n, x, ys, c, lim)
            if g == n:
                c += 1
                y = (y + 987654321) % n
                continue
        return g


def solo_budget(n):
    """Run Brent rounds r = 1..SOLO_R on composite n alone.

    Easy factors are found here at solo cost.  If none is found, return
    (None, y, c, next_r): the walk state, so the packed phase can pick
    the same walk up at the next round instead of restarting it.
    """
    c = 1 + (n % 97)
    y = (n // 2 + 12345) % n
    while True:
        q = 1
        r = 1
        failed = False
        while r <= SOLO_R:
            x = y
            y = _advance(y, c, n, r)
            k = 0
            g = 1
            while k < r and g == 1:
                ys = y
                lim = BATCH if BATCH < r - k else r - k
                y, q = _advance_q(y, x, c, n, q, lim)
                g = gcd(q, n)
                k += lim
            if g > 1:
                if g == n:
                    g = _backtrack(n, x, ys, c, lim)
                    if g == n:
                        failed = True
                        break
                return g, y, c, r
            r <<= 1
        if not failed:
            return None, y, c, SOLO_R * 2
        c += 1
        y = (y + 987654321) % n


def group_brent(lanes, r):
    """Factor 1-3 pairwise-coprime composites, walks packed by CRT.

    lanes holds (n, y, c) walk states and r the Brent round to resume
    at.  With N the product of the lane moduli, a packed value Y with
    Y mod n_i equal to lane i's walk value advances every lane in one
    big-integer iteration Y = Y*Y + C (mod N), and the batched product
    q of anchor differences satisfies gcd(q, n_i) > 1 exactly when
    lane i's walk has collided modulo a factor of n_i.  Python-level
    loop cost is shared across lanes while the arithmetic stays in C;
    three lanes measured fastest (four cross a big-integer size
    threshold and lose the gain).  When a lane finishes, the remaining
    lanes are repacked with their anchor, walk, q and round position
    preserved, so no Brent progress is lost.
    """
    ns = [lane[0] for lane in lanes]
    cs = [lane[2] for lane in lanes]
    results = [None] * len(ns)
    active = list(range(len(ns)))

    def build(active, xs, ys, qs):
        mod = 1
        for i in active:
            mod *= ns[i]
        y = x = q = c = 0
        for i in active:
            mi = mod // ns[i]
            ei = mi * pow(mi, -1, ns[i])  # 1 mod n_i, 0 mod the others
            y += ys[i] * ei
            x += xs[i] * ei
            q += qs[i] * ei
            c += cs[i] * ei
        return mod, y % mod, x % mod, q % mod, c % mod

    start = {i: lanes[i][1] for i in active}
    mod, y, x, q, c = build(active, start, start, {i: 1 for i in active})
    while active:
        x = y
        y = _advance(y, c, mod, r)
        k = 0
        while k < r:
            ybatch = y
            lim = BATCH if BATCH < r - k else r - k
            y, q = _advance_q(y, x, c, mod, q, lim)
            k += lim
            if gcd(q, mod) > 1:
                remaining = []
                for i in active:
                    n = ns[i]
                    gi = gcd(q, n)
                    if gi == 1:
                        remaining.append(i)
                    elif gi < n:
                        results[i] = gi
                    else:
                        # Full-cycle hit in this lane: replay its batch.
                        d = _backtrack(n, x % n, ybatch % n, cs[i], lim)
                        if d == n:
                            d = pollard_brent(
                                n, cs[i] + 1, (y % n + 987654321) % n)
                        results[i] = d
                active = remaining
                if not active:
                    break
                mod, y, x, q, c = build(
                    active,
                    {i: x % ns[i] for i in active},
                    {i: y % ns[i] for i in active},
                    {i: q % ns[i] for i in active},
                )
        r <<= 1
    return results


def solve(nums):
    """Return the sorted prime-factor list for each x in nums."""
    # Deduplicate: the same X may appear more than once.
    uniq = {}
    order = []
    for x in nums:
        if x not in uniq:
            uniq[x] = len(order)
            order.append(x)
    factors = [[] for _ in order]
    queue = []  # (composite cofactor, index into order)
    prime_cache = {}
    factor_cache = {}

    def add_cofactor(v, idx):
        # v's prime factors are all >= 1009 (trial division is done).
        if v == 1:
            return
        if v < PRIME_BELOW:
            factors[idx].append(v)
            return
        prime = prime_cache.get(v)
        if prime is None:
            prime = is_prime(v)
            prime_cache[v] = prime
        if prime:
            factors[idx].append(v)
        else:
            queue.append((v, idx))

    for idx, x in enumerate(order):
        n = x
        if n >= 1000000:
            # One gcd against the primorial replaces 168 trial
            # divisions; the gcd's own prime factors are the small
            # factors of n, extracted by dividing the (usually tiny)
            # gcd, then dividing n by each with multiplicity.
            g = gcd(n, PRIMORIAL)
            if g > 1:
                gg = g
                for p in SMALL_PRIMES:
                    if p * p > gg:
                        break
                    if gg % p == 0:
                        while gg % p == 0:
                            gg //= p
                        while n % p == 0:
                            factors[idx].append(p)
                            n //= p
                if gg > 1:  # a last prime factor of g, above sqrt(gg)
                    while n % gg == 0:
                        factors[idx].append(gg)
                        n //= gg
            add_cofactor(n, idx)
            continue
        for p in SMALL_PRIMES:
            if p * p > n:
                break
            while n % p == 0:
                factors[idx].append(p)
                n //= p
            if n == 1:
                break
        else:
            add_cofactor(n, idx)
            continue
        if n > 1:
            # Loop broke on p*p > n: the remainder is prime.
            factors[idx].append(n)

    while queue:
        # Largest first, so lanes grouped together tend to need a
        # similar number of rho steps.
        queue.sort(key=lambda item: item[0], reverse=True)
        items, queue = queue, []
        survivors = []
        cached = []
        for v, idx in items:
            if v in factor_cache:
                cached.append((v, idx))
            else:
                d, y, c, next_r = solo_budget(v)
                if d is not None:
                    factor_cache[v] = d
                    add_cofactor(d, idx)
                    add_cofactor(v // d, idx)
                else:
                    survivors.append((v, idx, y, c, next_r))
        for v, idx in cached:
            d = factor_cache[v]
            add_cofactor(d, idx)
            add_cofactor(v // d, idx)
        while survivors:
            group = [survivors.pop(0)]
            rest = []
            for s in survivors:
                if len(group) < 3 and all(gcd(s[0], g[0]) == 1
                                          for g in group):
                    group.append(s)
                else:
                    rest.append(s)
            survivors = rest
            splits = group_brent(
                [(v, y, c) for v, idx, y, c, next_r in group],
                group[0][4],
            )
            for (v, idx, y, c, next_r), d in zip(group, splits):
                factor_cache[v] = d
                add_cofactor(d, idx)
                add_cofactor(v // d, idx)

    for f in factors:
        f.sort()
    return [factors[uniq[x]] for x in nums]


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    with open(os.path.join(in_dir, name), "rb") as fh:
        nums = list(map(int, fh.read().split()))
    lines = [" ".join(map(str, f)) for f in solve(nums[1:1 + nums[0]])]
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
        fh.write("\n".join(lines))
        fh.write("\n")


if __name__ == "__main__":
    main()
