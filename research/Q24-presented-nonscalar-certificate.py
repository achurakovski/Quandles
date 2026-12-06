"""Exact verification of a nonassociative multiplication table and a rank obstruction."""
from itertools import product


def rep(x, y):
    return min((x % 7, y % 7), (-x % 7, -y % 7))


def star(x, y):
    d = x[0]*y[1] - x[1]*y[0]
    return rep(x[0] + d*y[0], x[1] + d*y[1])


def triangle(v):
    x, y = v
    return {rep(x, y), rep(-y, x+y), rep(-x-y, x)}


Q = sorted({rep(i, j) for i, j in product(range(7), repeat=2) if i or j})
N = len(Q)
assert N == 24
table = [[Q.index(star(x, y)) for y in Q] for x in Q]


def orbit_sum(v, k):
    orbit = triangle(tuple(k*t for t in v))
    return [int(x in orbit) for x in Q]


def ring_product(a, b):
    out = [0]*N
    for i, j in product(range(N), repeat=2):
        out[table[i][j]] += a[i]*b[j]
    return out


S1, S2, S3 = (orbit_sum((1, 0), k) for k in (1, 2, 3))
T1, T3 = (orbit_sum((1, 3), k) for k in (1, 3))
e = [a-b for a, b in zip(T1, T3)]
w = [2*c-a-b for a, b, c in zip(S1, S2, S3)]
u = [a+b for a, b in zip(e, w)]
assert any(u) and sum(u) == 0
assert ring_product(e, e) == e
assert ring_product(w, e) == w
assert ring_product(e, w) == [b-3*a for a, b in zip(e, w)]
assert ring_product(w, w) == [3*a-b for a, b in zip(e, w)]
assert ring_product(u, u) == u


def determinant_mod_p(rows, p):
    rows = [[v % p for v in r] for r in rows]
    d = 1
    for i in range(len(rows)):
        j = next((j for j in range(i, len(rows)) if rows[j][i]), None)
        if j is None:
            return 0
        if i != j:
            rows[j], rows[i] = rows[i], rows[j]
            d = -d
        pivot = rows[i][i]
        d = d*pivot % p
        for j in range(i+1, len(rows)):
            c = rows[j][i] * pow(pivot, -1, p) % p
            rows[j] = [(a-c*b) % p for a, b in zip(rows[j], rows[i])]
    return d % p


basis = [[int(i == j) for i in range(N)] for j in range(N)]
columns = []
for v in basis:
    left = ring_product(u, v)
    defect = [a-b for a, b in zip(ring_product(v, u), v)]
    columns.append(left + defect)
gram = [[sum(x*y for x, y in zip(a, b)) for b in columns] for a in columns]
assert determinant_mod_p(gram, 11) == 6
print("Verified multiplication table on e,w and Gram determinant 6 modulo 11.")
