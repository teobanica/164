"""Integral inverse-image recursion and p-adic factorial tests."""
from math import factorial


def times_linear(coeffs, root):
    result = [0] + coeffs
    for j, value in enumerate(coeffs):
        result[j] -= root * value
    return result


def transfer(p, count):
    L = (p + 1) * (100 * p + 1)
    nodes = [L * i for i in range(p)]
    poly = [1]
    for a in nodes:
        poly = times_linear(poly, a)
    assert poly[-1] == 1 and len({a % p for a in nodes}) == p
    basis = [[1]]
    for n in range(1, p):
        total = sum(a**n for a in nodes)
        assert total % (p + 1) == 0
        basis.append([total // (p + 1)])
    for n in range(p, count + 1):
        row = [0] * (n // p + 1)
        for j, c in enumerate(poly[:-1]):
            if c:
                for k, b in enumerate(basis[n-p+j]):
                    row[k] -= c * b
        for k, b in enumerate(basis[n-p]):
            row[k+1] += p * b
        basis.append(row)
    moments = [1]
    for n in range(1, count + 1):
        row = basis[n]
        assert len(row) <= n and len(row) <= 1 + n // p
        moments.append(sum(b * moments[j] for j, b in enumerate(row)))
    return moments


def evaluate(poly, moments):
    return sum(c * moments[j] for j, c in enumerate(poly))


for p in (2, 3, 5, 7, 11):
    nmax = 128
    moments = transfer(p, nmax)
    falling = [1]
    scale = 1
    for n in range(1, nmax + 1):
        falling = times_linear(falling, n-1)
        k = n
        while k % p == 0:
            scale *= p
            k //= p
        assert factorial(n) % scale == 0 and factorial(n) % (scale*p)
        assert evaluate(falling, moments) % scale == 0
    print("prime", p, "through", nmax, "first four", *moments[:4])
