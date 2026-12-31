"""Dyadic binomial moments of the arcsine and semicircle laws on [-4,4].

Use a single row of signed Stirling numbers of the first kind modulo 2^2048.
A zero residue gives a lower bound, sufficient for comparisons with the minima.
"""
from math import comb

top = 11
limit = 1 << top
mask = (1 << limit) - 1
arcsine = [comb(2*j, j) << (2*j) for j in range(limit//2 + 1)]
semicircle = [a//(j+1) for j, a in enumerate(arcsine)]
bounds = [[0], [0]]
row = [1]
for n in range(1, limit+1):
    row.append(0)
    for i in range(n, 0, -1):
        row[i] = (row[i-1] - (n-1)*row[i]) & mask
    row[0] = 0
    even = row[::2]
    for values, moments in zip(bounds, (arcsine, semicircle)):
        a = sum(x*y for x, y in zip(even, moments)) & mask
        v = (a & -a).bit_length()-1 if a else limit
        values.append(v - (n - n.bit_count()))

for name, values, start, offset in zip(('Arcsine', 'Semicircle'), bounds, (3, 6), (2, 1)):
    print(name)
    print('k   v2(b[2^k])   minimum   minimizers')
    for k in range(3, top+1):
        m = 1 << k
        if k >= start:
            assert values[m] == 3 - m//2
        if k == top:
            print(k, values[m], 'incomplete block')
            break
        low = min(values[m:2*m])
        where = [n for n in range(m, 2*m) if values[n] == low]
        assert low == k + offset - m
        assert where == [2*m-4, 2*m-2]
        print(k, values[m], low, *where)
