"""Exact finite tests of the simultaneous moment construction in this paper.

The two local fields are Q_2(sqrt(2)), ramified of degree two, and Q_3(sqrt(2)), unramified of degree two. Integer pairs encode a + b sqrt(2). The real measure is based on the arcsine law on [-10,10]. No floating point."""
from fractions import Fraction
from math import comb

ZERO = (0, 0)
ONE = (1, 0)
RAD = (0, 1)


def add(x, y):
    return x[0] + y[0], x[1] + y[1]


def neg(x):
    return -x[0], -x[1]


def mul(x, y):
    return x[0]*y[0] + 2*x[1]*y[1], x[0]*y[1] + x[1]*y[0]


def dot(a, b):
    assert len(a) == len(b)
    result = ZERO
    for x, y in zip(a, b):
        result = add(result, mul(x, y))
    return result


def vp(n, p):
    if n == 0:
        return float("inf")
    result = 0
    while n % p == 0:
        n //= p
        result += 1
    return result


def local_v(x, p):
    return min(vp(x[0], p),
               vp(x[1], p) + (Fraction(1, 2) if p == 2 else 0))


def factorial_v(n, p):
    q, e = ((2, 2) if p == 2 else (9, 1))
    w = 0
    while n:
        n //= q
        w += n
    return Fraction(w, e)


def node(n, p):
    q, uniformizer = ((2, RAD) if p == 2 else (9, (3, 0)))
    value, power = ZERO, ONE
    while n:
        n, digit = divmod(n, q)
        value = add(value, mul(power, (digit % p, digit // p)))
        power = mul(power, uniformizer)
    return value


def multiply_linear(poly, root):
    return [add(a, mul(neg(root), b))
            for a, b in zip([ZERO] + poly, poly + [ZERO])]


def real_moment(n, eps, a):
    # eps_0 is the mass. For j>0 the density coefficient is eps_j/a^j.
    return sum(comb(n, (n-j)//2)*a**(n-j)*eps[j]
               for j in range(n % 2, min(n+1, len(eps)), 2))


def check(nmax=96):
    primes, a, start = (2, 3), 5, 6
    poly = {p: [ONE] for p in primes}
    lifts = {p: [] for p in primes}
    order_cost = {p: 0 for p in primes}
    eps, moments = [], []
    p_checks = 0
    for n in range(nmax + 1):
        residue, modulus, target = 0, 1, {}
        for p in primes:
            w = factorial_v(n, p)
            assert sum(local_v(add(node(n, p), neg(node(i, p))), p)
                       for i in range(n)) == w
            target[p] = neg(dot(poly[p][:-1], lifts[p]))
            if n >= start:
                power = p ** (-(-w.numerator // w.denominator))
                residue += modulus * (((target[p][0] - residue)
                                       * pow(modulus, -1, power)) % power)
                modulus *= power
        if n == 0:
            m = 1
            eps.append(1)
        else:
            u = real_moment(n, eps, a)
            lo = residue + ((u-residue)//modulus)*modulus
            hi = lo + modulus
            assert lo <= u <= hi
            # Alternate endpoints to test both branches of the construction.
            m = (hi if n % 2 else lo) if n >= start else u
            eps.append(m-u)
            if n >= start:
                assert modulus <= Fraction(7, 2)**n
        moments.append((m, 0))
        assert real_moment(n, eps, a) == m
        for p in primes:
            w = factorial_v(n, p)
            lifts[p].append((m, target[p][1] if n >= start else 0))
            val = local_v(dot(poly[p], lifts[p]), p)
            if n >= start:
                assert val >= w
            else:
                order_cost[p] = max(order_cost[p], w-val)
            # T(a+b sqrt(2)) = a = (z + conjugate(z))/2.
            assert local_v(dot(poly[p], moments), p) >= (
                w - order_cost[p] - vp(2, p))
            p_checks += 1
            poly[p] = multiply_linear(poly[p], node(n, p))
    assert sum(Fraction(abs(eps[n]), a**n) for n in range(1, nmax+1)) < 1
    assert Fraction(7, 10)**start/(1-Fraction(7, 10)) < 1
    print("Real moment identities", nmax+1)
    print("Local Newton valuations, lifts and trace bounds", p_checks)
    print("Initial local losses", order_cost)


if __name__ == "__main__":
    check()
