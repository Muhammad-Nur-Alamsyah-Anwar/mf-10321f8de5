import math
import os


def _primes_below(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, math.isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * ((limit - i * i) // i + 1)
    return [i for i in range(limit + 1) if sieve[i]]


SMALL_PRIMES = _primes_below(1000)
SMALL_PRIME_PRODUCT = math.prod(SMALL_PRIMES)
MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
SMALL_TRIAL = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)


def _is_prime_witness(a, d, s, n):
    if a % n == 0:
        return True
    x = pow(a, d, n)
    if x == 1 or x == n - 1:
        return True
    for _ in range(s - 1):
        x = x * x % n
        if x == n - 1:
            return True
    return False


def is_prime(n):
    if n < 2:
        return False
    for p in SMALL_TRIAL:
        if n % p == 0:
            return n == p
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    return all(_is_prime_witness(a, d, s, n) for a in MR_BASES)


def pollard_brent(n):
    c = 1
    gcd = math.gcd
    while True:
        y = 2
        r = 1
        g = 1
        m = 256
        x = ys = 0
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            q = 1
            while k < r and g == 1:
                ys = y
                lim = m if m < r - k else r - k
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1


def _split_composite(n, out):
    stack = [n]
    while stack:
        v = stack.pop()
        if v == 1:
            continue
        r = math.isqrt(v)
        if r * r == v:
            stack.append(r)
            stack.append(r)
            continue
        if is_prime(v):
            out.append(v)
            continue
        d = pollard_brent(v)
        stack.append(d)
        stack.append(v // d)


def _strip_small_factors(x, out):
    if math.gcd(x, SMALL_PRIME_PRODUCT) == 1:
        return x
    for p in SMALL_PRIMES:
        if x % p == 0:
            while x % p == 0:
                out.append(p)
                x //= p
        elif p * p > x:
            break
        if x == 1:
            break
    return x


def prime_factors(x):
    factors = []
    rest = _strip_small_factors(x, factors)
    if rest > 1:
        if is_prime(rest):
            factors.append(rest)
        else:
            _split_composite(rest, factors)
    factors.sort()
    return factors


def format_factors(factors):
    return " ".join(map(str, factors))


def main():
    input_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    output_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = sorted(os.listdir(input_dir))[0]
    case_id = name[:-3] if name.endswith(".in") else os.path.splitext(name)[0]
    with open(os.path.join(input_dir, name), "rb") as f:
        data = f.read().split()
    count = int(data[0])
    values = [int(token) for token in data[1 : count + 1]]
    formatted = {}
    lines = []
    for x in values:
        line = formatted.get(x)
        if line is None:
            line = format_factors(prime_factors(x))
            formatted[x] = line
        lines.append(line)
    os.makedirs(output_dir, exist_ok=True)
    with open(os.path.join(output_dir, case_id + ".out"), "w") as f:
        f.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
