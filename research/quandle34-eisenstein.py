"""A one-product certificate, Coxeter relators and Eisenstein multiplication for Q34."""
from itertools import permutations


def cycle(*strings):
    ans = list(range(1, 6))
    for string in strings:
        s = list(map(int, string))
        for i, j in zip(s, s[1:] + s[:1]):
            ans[i-1] = j
    return tuple(ans)


def mul(g, h):
    return tuple(g[j-1] for j in h)


def inverse(g):
    return tuple(g.index(i)+1 for i in range(1, 6))


def conj(x, y):
    return mul(mul(y, x), inverse(y))


def generate(gens):
    unit = tuple(range(1, 6))
    elements, queue = {unit}, [unit]
    for x in queue:
        for g in gens:
            y = mul(g, x)
            if y not in elements:
                elements.add(y)
                queue.append(y)
    return elements


a, b = cycle("24"), cycle("13245")
d = b
for y in (a, b, b, a, b, a):
    d = conj(d, y)
c = conj(conj(b, d), a)
assert c == cycle("13542") and d == cycle("14523")
group = set(permutations(range(1, 6)))
assert generate((a, b)) == group

frontier = {a, b}
for radius in range(6):
    assert d not in frontier
    frontier |= {conj(x, y) for x in frontier for y in (a, b, inverse(b))}
assert d in frontier

rotations = [a]
for _ in range(4):
    rotations.append(conj(rotations[-1], b))
a0, a1, a2, a3, a4 = rotations
W = mul(mul(mul(a1, a2), a3), a4)
assert conj(conj(b, a), a) == b
assert conj(a, a1) == conj(a1, a)
assert conj(a, a2) == a
assert conj(a, W) == a1 and conj(b, W) == b
assert W == b and len(generate((a, a2, mul(mul(inverse(b), inverse(a)), a1)))) == 12

rho = mul(b, c)
h = mul(mul(d, d), mul(b, b))
assert rho == cycle("123") and h == cycle("23", "45")
assert mul(mul(h, rho), h) == inverse(rho)

# Order the basis by the orbits of the involution h.
rep = ("45", "35", "34", "23", "15", "13", "12345", "12354", "12435",
       "12453", "12534", "12543", "14235", "14253", "14325", "14352",
       "14523", "14532")
orbits = []
for s in rep:
    x = cycle(s)
    y = conj(x, h)
    orbits.append((x,) if x == y else (x, y))
Q = [x for orbit in orbits for x in orbit]
idx = {x: i for i,x in enumerate(Q)}
size = len(Q)
assert len(idx) == size == 34
assert set(Q) == {conj(x, g) for x in (a, b) for g in group}
tab = [[idx[conj(x, y)] for y in Q] for x in Q]


def product(v, w):
    out = [0]*size
    for i, vi in enumerate(v):
        for j, wj in enumerate(w):
            out[tab[i][j]] += vi*wj
    return out


def action(v, g):
    return [v[idx[conj(x, inverse(g))]] for x in Q]


def add(v,w):
    return [a+b for a,b in zip(v,w)]


def subtract(v,w):
    return [a-b for a,b in zip(v,w)]


A, B, C, D = ([int(y == x) for y in Q] for x in (a,b,c,d))
P = subtract(A,B)
E = product(add(P,C), subtract(P,D))
z = subtract(E,action(E,rho))
u = add(z,action(z,h))
expected = (0,0,-1,0,1,0,1,1,2,0,-2,-1,1,-2,0,1,-1,0)
assert u == [v for v, orbit in zip(expected,orbits) for _ in orbit]
assert sum(u) == 0 and sum(bool(i) for i in u) == 22
transpositions = set(x for orbit in orbits[:6] for x in orbit)
first = [v if x in transpositions else 0 for x,v in zip(Q,u)]
second = subtract(u, first)
products_by_class = (
    (product(first,first), [2,0,1,0,0,-2] + [0]*12),
    (product(first,second), [-2,0,-2,0,1,2] + [0]*12),
    (product(second,first), [0]*6 + [0,-1,1,-1,-2,0,0,-2,1,2,1,1]),
    (product(second,second), [0]*6 + [1,2,1,1,0,-1,1,0,-1,-1,-2,-1]),
)
for actual, values in products_by_class:
    assert actual == [v for v, orbit in zip(values,orbits) for _ in orbit]
assert product(u,u) == u
for i,x in enumerate(Q):
    assert u[i] == sum(v*u[idx[conj(x,inverse(y))]] for y,v in zip(Q,u))

v = action(u,rho)
w = action(v,rho)
assert all(a+b+c == 0 for a,b,c in zip(u,v,w))
assert u != v and w != u and v != w
assert product(v,v) == v and product(w,w) == w
uv = product(u,v)
vu = product(v,u)
assert all(x+y == -2*(a+b) for x,y,a,b in zip(uv,vu,u,v))
assert [(u[idx[x]],v[idx[x]],uv[idx[x]]) for x in (cycle("12345"),cycle("13245"))] == [(1,0,-3),(1,0,-15)]
assert {g for g in group if action(u,g) == u} == {tuple(range(1,6)), h}
print("Five Coxeter relators, one ring product, all 34 idempotent coefficients and the Eisenstein plane verified.")
