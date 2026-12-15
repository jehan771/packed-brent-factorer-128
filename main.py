import os
import sys
from math import gcd, isqrt

# Primes up to 1000 and their product (primorial), used for one-gcd
# stripping of small factors: gcd(n, _PRIMORIAL) reveals every prime
# factor of n up to 1000 at once.
_SMALL = (
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37,
    41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89,
    97, 101, 103, 107, 109, 113, 127, 131, 137, 139, 149, 151,
    157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211, 223,
    227, 229, 233, 239, 241, 251, 257, 263, 269, 271, 277, 281,
    283, 293, 307, 311, 313, 317, 331, 337, 347, 349, 353, 359,
    367, 373, 379, 383, 389, 397, 401, 409, 419, 421, 431, 433,
    439, 443, 449, 457, 461, 463, 467, 479, 487, 491, 499, 503,
    509, 521, 523, 541, 547, 557, 563, 569, 571, 577, 587, 593,
    599, 601, 607, 613, 617, 619, 631, 641, 643, 647, 653, 659,
    661, 673, 677, 683, 691, 701, 709, 719, 727, 733, 739, 743,
    751, 757, 761, 769, 773, 787, 797, 809, 811, 821, 823, 827,
    829, 839, 853, 857, 859, 863, 877, 881, 883, 887, 907, 911,
    919, 929, 937, 941, 947, 953, 967, 971, 977, 983, 991, 997,
)
_PRIMORIAL = 0xbe0f0c31d0243c3e18b15e7eb8fd4a97f3ae4a5a61753efe596658ed204dbc89152cce4f6d45ff31e75e47af0d9ee0769cc2359ed51b3d07670fa3841bfb1ab25c81a32286bc76a00d1099cda6579441ac501c02fc26f0af5f8cc3be08a0bf94463ca1907448cce8674a9e295c0ae0e69e87c82733ac3152cbb92ef1bcbd031323b19855bf71377f659746fb77fab5061f6f26bf8cac3eb81bfac313af73f48414820594f2bbfa1772ed42696


def _is_prime(n):
    """Deterministic Miller-Rabin for n < 2^64, tiered by size.

    Tier thresholds are the proven strong-pseudoprime bounds:
      n < 2047                -> base 2
      n < 1373653             -> bases 2, 3
      n < 9080191             -> bases 31, 73
      n < 25326001            -> bases 2, 3, 5
      n < 4759123141          -> bases 2, 7, 61
      n < 2152302898747       -> bases 2, 3, 5, 7, 11
      n < 2^64                -> 7-base set below
    Caller guarantees n is odd and has no prime factor <= 1000.
    """
    if n < 4759123141:
        if n < 25326001:
            if n < 9080191:
                if n < 1373653:
                    bases = (2,) if n < 2047 else (2, 3)
                else:
                    bases = (31, 73)
            else:
                bases = (2, 3, 5)
        else:
            bases = (2, 7, 61)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in bases:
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


def _brent(n, c=1):
    """Return a nontrivial factor of composite n via Pollard-Brent.

    Deterministic: polynomial x^2 + c, incrementing c on retry.
    Batch gcd every 128 steps; q accumulates the product of differences
    modulo n, reduced every 4 steps (chunked) with the inner loop
    unrolled by 4.
    """
    while True:
        y = 2
        r = 1
        g = 1
        ys = 2
        x = 2
        while g == 1:
            x = y
            # Advance phase: r steps, no difference product.
            steps = r
            while steps >= 4:
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                steps -= 4
            while steps:
                y = (y * y + c) % n
                steps -= 1
            # Compare phase: r steps in batches of up to 128.
            k = 0
            while k < r and g == 1:
                ys = y
                m = r - k
                if m > 128:
                    m = 128
                q = 1
                steps = m
                while steps >= 4:
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    q %= n
                    steps -= 4
                while steps:
                    y = (y * y + c) % n
                    q *= x - y
                    steps -= 1
                g = gcd(q, n)
                k += m
            r <<= 1
            if r > 1 << 21:
                break
        if g == n:
            # Backtrack the last batch step by step.
            g = 1
            y = ys
            while g == 1:
                y = (y * y + c) % n
                g = gcd(x - y, n)
        if 1 < g < n:
            return g
        c += 1


# Packed-Brent tuning constants (measured, see README).
_PACK_BITS = 640   # target bit length of the packed modulus product
_PACK_MAX = 8      # max composites per pack
_PACK_BATCH = 64   # steps between gcd checks in packed mode


def _packed_group(items, splits):
    """Split each composite in items [(root, n), ...] (len >= 2).

    Runs one Pollard-Brent walk modulo M = product of the n in the
    group. The walk modulo M projects onto the walk modulo each n, so
    a batch gcd against M reveals which members gained a factor;
    gcd(q, n) then extracts it (valid since n divides M). Members are
    removed as they split and M shrinks to the remaining product.
    Appends (root, n, d) with 1 < d < n to splits.
    """
    remaining = list(items)
    M = 1
    for _, n in remaining:
        M *= n
    c = 1
    y = 2
    r = 1
    while remaining:
        x = y
        steps = r
        while steps >= 8:
            y = (y * y + c) % M
            y = (y * y + c) % M
            y = (y * y + c) % M
            y = (y * y + c) % M
            y = (y * y + c) % M
            y = (y * y + c) % M
            y = (y * y + c) % M
            y = (y * y + c) % M
            steps -= 8
        while steps >= 4:
            y = (y * y + c) % M
            y = (y * y + c) % M
            y = (y * y + c) % M
            y = (y * y + c) % M
            steps -= 4
        while steps:
            y = (y * y + c) % M
            steps -= 1
        k = 0
        while k < r and remaining:
            ys = y
            m = r - k
            if m > _PACK_BATCH:
                m = _PACK_BATCH
            q = 1
            steps = m
            while steps >= 4:
                y = (y * y + c) % M
                q *= x - y
                y = (y * y + c) % M
                q *= x - y
                q %= M
                y = (y * y + c) % M
                q *= x - y
                y = (y * y + c) % M
                q *= x - y
                q %= M
                steps -= 4
            while steps >= 2:
                y = (y * y + c) % M
                q *= x - y
                y = (y * y + c) % M
                q *= x - y
                q %= M
                steps -= 2
            if steps:
                y = (y * y + c) % M
                q = q * (x - y) % M
            k += m
            if gcd(q, M) == 1:
                continue
            # Some member(s) split in this batch: extract per member.
            still = []
            for root, n in remaining:
                d = gcd(q, n)
                if d == 1:
                    still.append((root, n))
                    continue
                if d == n:
                    # Both factors collided in this batch (or q shares
                    # the whole n): replay the batch for this n alone.
                    d = 1
                    yy = ys % n
                    xx = x % n
                    for _ in range(m):
                        yy = (yy * yy + c) % n
                        dd = gcd(xx - yy, n)
                        if 1 < dd < n:
                            d = dd
                            break
                    if d == 1:
                        d = _brent(n, 2)
                splits.append((root, n, d))
            remaining = still
            if remaining:
                M = 1
                for _, n in remaining:
                    M *= n
                y %= M
                x %= M
                # If one member remains, M is that n and the walk simply
                # continues as individual Brent with its state intact.
        r <<= 1
        if r > 1 << 21:
            # Should not happen for n < 2^62; fall back individually.
            for root, n in remaining:
                splits.append((root, n, _brent(n, 2)))
            return


def _packed_split(composites):
    """Split every (root, n) composite; return [(root, n, d), ...]."""
    splits = []
    if len(composites) == 1:
        root, n = composites[0]
        splits.append((root, n, _brent(n)))
        return splits
    # Group by size so each packed modulus stays near _PACK_BITS bits.
    composites.sort(key=lambda t: t[1].bit_length())
    group = []
    bits = 0
    for item in composites:
        b = item[1].bit_length()
        if group and (bits + b > _PACK_BITS or len(group) >= _PACK_MAX):
            if len(group) == 1:
                root, n = group[0]
                splits.append((root, n, _brent(n)))
            else:
                _packed_group(group, splits)
            group = []
            bits = 0
        group.append(item)
        bits += b
    if len(group) == 1:
        root, n = group[0]
        splits.append((root, n, _brent(n)))
    elif group:
        _packed_group(group, splits)
    return splits


def _factor_all(xs):
    """Return {x: [prime factors unsorted]} for distinct xs.

    Rounds: classify every pending part (strip small factors, square
    check, Miller-Rabin, cube check); composites left over are split
    together with packed Pollard-Brent, and their parts form the next
    round. Parts of an already stripped number have no factor <= 1000,
    so they skip the stripping step.
    """
    factors = {x: [] for x in xs}
    queue = [(x, x, True) for x in xs]
    while queue:
        stack = queue
        queue = []
        composites = []
        while stack:
            root, n, strip = stack.pop()
            out = factors[root]
            if strip:
                g = gcd(n, _PRIMORIAL)
                if g > 1:
                    # g is squarefree; once p*p > g the remainder of g
                    # is 1 or a single prime factor.
                    for p in _SMALL:
                        if p * p > g:
                            break
                        if g % p == 0:
                            while n % p == 0:
                                out.append(p)
                                n //= p
                            g //= p
                            if g == 1:
                                break
                    if g > 1:
                        while n % g == 0:
                            out.append(g)
                            n //= g
                    if n == 1:
                        continue
            # Perfect square check (prime powers) before Miller-Rabin.
            r = isqrt(n)
            if r * r == n:
                stack.append((root, r, False))
                stack.append((root, r, False))
                continue
            if _is_prime(n):
                out.append(n)
                continue
            # Perfect cube check: rho on p^3 needs ~sqrt(p) steps, a
            # cube-root estimate is far cheaper. The float estimate is
            # within one unit for n < 2^62; verify exactly.
            r = int(round(n ** (1.0 / 3.0)))
            if r > 1 and (r * r * r == n or (r - 1) ** 3 == n
                          or (r + 1) ** 3 == n):
                if r * r * r != n:
                    r = r - 1 if (r - 1) ** 3 == n else r + 1
                stack.append((root, r, False))
                stack.append((root, r, False))
                stack.append((root, r, False))
                continue
            # Pollard p-1, stage 1 with B = 30: one built-in pow finds
            # any factor p with p - 1 dividing lcm(1..30), which is
            # common for the medium factors in these batches and far
            # cheaper than rho steps for them.
            d = gcd(pow(2, 2329089562800, n) - 1, n)
            if 1 < d < n:
                stack.append((root, d, False))
                stack.append((root, n // d, False))
                continue
            composites.append((root, n))
        if composites:
            for root, n, d in _packed_split(composites):
                queue.append((root, d, False))
                queue.append((root, n // d, False))
    return factors


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    xs = nums[1:1 + nums[0]]
    factors = _factor_all(list(dict.fromkeys(xs)))
    lines = []
    for x in xs:
        out = factors[x]
        out.sort()
        lines.append(" ".join(map(str, out)))
    return ("\n".join(lines) + "\n").encode()


def main():
    names = []
    try:
        names = os.listdir("/input")
    except OSError:
        names = []
    if names:
        name = names[0]
        with open("/input/" + name, "rb") as f:
            data = f.read()
        result = solve(data)
        out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
        with open("/output/" + out_name, "wb") as f:
            f.write(result)
    else:
        sys.stdout.buffer.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
