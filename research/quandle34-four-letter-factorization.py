"""Exact checks for the four-letter presentation and its factored idempotent."""
from itertools import permutations, product


def cycle(word):
    p = list(range(5))
    points = [int(i) - 1 for i in word]
    for i, j in zip(points, points[1:] + points[:1]):
        p[i] = j
    return tuple(p)


def compose(p, q):
    return tuple(p[i] for i in q)


def conjugate(x, y):
    return compose(compose(y, x), tuple(y.index(i) for i in range(5)))


a, b = cycle("35"), cycle("12354")
c = conjugate(b, a)
d = conjugate(conjugate(b, c), c)
g = compose(c, d)
assert c == cycle("12534") and d == cycle("14253")
assert g == compose(cycle("23"), cycle("45"))
ab = conjugate(a, b)
assert conjugate(c, a) == b
assert conjugate(a, ab) == conjugate(ab, a)
assert conjugate(a, conjugate(ab, b)) == a
assert conjugate(conjugate(conjugate(b, c), b), c) == b

labels = ("45", "35", "34", "23", "15", "13", "12345", "12354", "12435",
          "12453", "12534", "12543", "14235", "14253", "14325", "14352",
          "14523", "14532")
points = []
for name in labels:
    x = cycle(name)
    points.append(x)
    if conjugate(x, g) != x:
        points.append(conjugate(x, g))
n = len(points)
index = {x: i for i, x in enumerate(points)}
assert len(index) == n == 34
assert set(points) == {conjugate(x, y) for x in (a, b) for y in permutations(range(5))}
table = [[index[conjugate(x, y)] for y in points] for x in points]


def multiply(f, k):
    out = [0]*n
    for i, x in enumerate(f):
        for j, y in enumerate(k):
            out[table[i][j]] += x*y
    return out


def action(f, permutation):
    out = [0]*n
    for i, x in enumerate(points):
        out[index[conjugate(x, permutation)]] = f[i]
    return out


F = [0]*n
for x in (a, b, c, conjugate(c, d), conjugate(d, a), conjugate(b, c), conjugate(b, c)):
    F[index[x]] += 1
diff = [0]*n
diff[index[conjugate(c, g)]] = 1
diff[index[c]] -= 1
u = multiply([x-y for x, y in zip(F, action(F, g))], diff)
assert sum(u) == 0 and sum(x != 0 for x in u) == 22 and multiply(u, u) == u
assert [u[index[cycle(s)]] for s in labels] == [
    0, 0, -1, 0, 1, 0, 1, 1, 2, 0, -2, -1, 1, -2, 0, 1, -1, 0]
assert action(u, g) == u


def nullspace_mod(matrix, prime):
    rows = [[x % prime for x in row] for row in matrix]
    pivots = []
    for j in range(len(rows[0])):
        k = len(pivots)
        t = next((i for i in range(k, len(rows)) if rows[i][j]), None)
        if t is None:
            continue
        rows[k], rows[t] = rows[t], rows[k]
        inv = pow(rows[k][j], -1, prime)
        rows[k] = [x*inv % prime for x in rows[k]]
        for i in range(len(rows)):
            if i != k and rows[i][j]:
                scale = rows[i][j]
                rows[i] = [(x-scale*y) % prime for x, y in zip(rows[i], rows[k])]
        pivots.append(j)
    basis = []
    for j in range(len(rows[0])):
        if j not in pivots:
            v = [0]*len(rows[0])
            v[j] = 1
            for i, p in enumerate(pivots):
                v[p] = -rows[i][j] % prime
            basis.append(v)
    return basis


linear = [[-int(i == j) for j in range(n)] for i in range(n)]
for i, j in product(range(n), repeat=2):
    linear[table[i][j]][j] += u[i]
    linear[table[i][j]][i] += u[j]
B = nullspace_mod(linear, 11)
assert len(B) == 2
x, y = B
square_columns = (multiply(x, x),
                  [p+q for p, q in zip(multiply(x, y), multiply(y, x))],
                  multiply(y, y))
minor = [[col[i] % 11 for col in square_columns] for i in (0, 1, 3)]
assert minor == [[0, 4, 3], [0, 10, 3], [9, 4, 7]]
assert not nullspace_mod(minor, 11)

rho = cycle("123")
v = action(u, rho)
assert all(x+y+z == 0 for x, y, z in zip(u, v, action(v, rho)))
uv, vu = multiply(u, v), multiply(v, u)
assert all(p+q == -2*(x+y) for p, q, x, y in zip(uv, vu, u, v))
assert [[f[index[cycle(s)]] for f in (u, v, uv)] for s in ("35", "34", "25")] == [
    [0, -1, 8], [-1, 0, -6], [-1, 1, 7]]
print("Verified 4 relators, 34 square coefficients, absence of lines and the Eisenstein square.")
