"""Exact F_13 certificate: no affine line of integral idempotents through the wreath-product witness."""
from itertools import combinations_with_replacement, permutations

P = 13


def compose(x, y):
    return tuple(x[i] for i in y)


def cycle(*words):
    result = list(range(5))
    for word in words:
        s = [int(a) - 1 for a in word]
        for i, j in zip(s, s[1:] + s[:1]):
            result[i] = j
    return tuple(result)


def row_reduce(rows):
    a = [[x % P for x in row] for row in rows]
    pivots = []
    for j in range(len(a[0])):
        r = len(pivots)
        k = next((k for k in range(r, len(a)) if a[k][j]), None)
        if k is None:
            continue
        a[r], a[k] = a[k], a[r]
        s = pow(a[r][j], -1, P)
        a[r] = [(x * s) % P for x in a[r]]
        for k, row in enumerate(a):
            if k != r and row[j]:
                q = row[j]
                a[k] = [(x-q*y) % P for x, y in zip(row, a[r])]
        pivots.append(j)
    return a[:len(pivots)], pivots


def nullspace(rows):
    basis_rows, pivots = row_reduce(rows)
    free = [i for i in range(len(rows[0])) if i not in pivots]
    result = []
    for i in free:
        v = [int(i == j) for j in range(len(rows[0]))]
        for k, j in enumerate(pivots):
            v[j] = -basis_rows[k][i] % P
        result.append(v)
    return result


group = [
    p for p in permutations(range(5))
    if sum(x > y for j, x in enumerate(p) for y in p[j+1:]) % 2 == 0
]
ids = {g: i for i, g in enumerate(group)}
unit = ids[tuple(range(5))]
mult = [[ids[compose(x, y)] for y in group] for x in group]
inv = [row.index(unit) for row in mult]
conj = [[mult[mult[y][x]][inv[y]] for y in range(60)] for x in range(60)]


def key(*words):
    return ids[cycle(*words)]


base = sorted(set(conj[key("12345")] + conj[key("12", "34")]))
index = {x: i for i, x in enumerate(base)}
size = len(base)
assert size == 27

# i < 27 represents (x,1), 27 <= i < 54 represents (1,x).
# The remaining 60 points are (g,g^{-1})tau, indexed by g in A5.
def qprod(i, j):
    layer_i, layer_j = min(2, i//size), min(2, j//size)
    x = i-2*size if layer_i == 2 else base[i % size]
    y = j-2*size if layer_j == 2 else base[j % size]
    if layer_i < 2 and layer_j < 2:
        return i if layer_i != layer_j else layer_i*size + index[conj[x][y]]
    if layer_i < 2:
        rotor = inv[y] if layer_i == 0 else y
        return (1-layer_i)*size + index[conj[x][rotor]]
    if layer_j < 2:
        g = mult[y][x] if layer_j == 0 else mult[x][inv[y]]
    else:
        g = mult[mult[y][inv[x]]][y]
    return 2*size + g


n = 2*size+len(group)
table = [[qprod(i, j) for j in range(n)] for i in range(n)]
def product(x, y):
    s = [0]*n
    for i, a in enumerate(x):
        if a:
            for j, b in enumerate(y):
                s[table[i][j]] += a*b
    return s


a, b, c = map(index.__getitem__, (key("13425"),key("14235"),key("12", "35")))
d = table[c][b]
tau = 2*size+unit
basis = [[int(i == j) for i in range(n)] for j in (a, b, c, d)]
A, B, C, D = basis
term = product([x+y for x,y in zip(A,D)], [x-y-z for x,y,z in zip(B,A,C)])
z = [x+y+w for x,y,w in zip(B,D,term)]


def act_on_sum(coefficients, letters):
    current = coefficients[:]
    for letter in letters:
        new = [0]*n
        for i, value in enumerate(current):
            new[table[i][letter]] += value
        current = new
    return current


e = [x+y for x,y in zip(z, act_on_sum(z, (a,b,c)))]
# A two-generator expression for the same e, using only x*y and y*x as auxiliary terms.
x, y = index[key("12345")], index[key("23", "45")]
p, q = table[x][y], table[y][x]
xp, yp, pp, qp = ([int(i == j) for i in range(n)] for j in (x, y, p, q))
k = product([a-b+c for a,b,c in zip(xp,pp,yp)], [a-b for a,b in zip(pp,qp)])
half = [a-b+c for a,b,c in zip(qp,yp,k)]
assert [v+w for v,w in zip(half,act_on_sum(half,(p,p,q,y)))] == e
u = [x+y for x,y in zip(e, act_on_sum(e, (tau,)))]
assert sum(e) == sum(u) == 0 and sum(x != 0 for x in u) == 30
assert product(e, e) == e and product(u, u) == u

jac = [[-int(i == j) for j in range(n)] for i in range(n)]
for i in range(n):
    for j in range(n):
        k = table[i][j]
        jac[k][i] += u[j]
        jac[k][j] += u[i]
directions = nullspace(jac)
dim = len(directions)
assert dim == 8

pairs = list(combinations_with_replacement(range(dim), 2))
columns = []
for i,j in pairs:
    p = product(directions[i], directions[j])
    if i != j:
        q = product(directions[j], directions[i])
        p = [x+y for x,y in zip(p,q)]
    columns.append(p)
quadrics, _ = row_reduce(list(zip(*columns)))
assert len(quadrics) == 31

cubics = list(combinations_with_replacement(range(dim), 3))
positions = {m: i for i, m in enumerate(cubics)}
rows = []
for quad in quadrics:
    for k in range(dim):
        row = [0]*len(cubics)
        for coefficient, (i,j) in zip(quad, pairs):
            monomial = tuple(sorted((i,j,k)))
            row[positions[monomial]] += coefficient
        rows.append(row)
assert len(row_reduce(rows)[1]) == len(cubics) == 120
print("u^2=u, augmentation 0, support 30; mod 13: tangent dimension 8, quadratic rank 31, cubic rank 120.")
