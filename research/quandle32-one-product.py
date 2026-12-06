"""Certificate in S5 for the two-generator presentation and one-product formula on Q32."""
from itertools import permutations


def compose(p, q):
    return tuple(p[i] for i in q)


def inverse(p):
    return tuple(p.index(i) for i in range(len(p)))


def conj(x, y):
    return compose(compose(y, x), inverse(y))


def cycle(word):
    v = list(range(5))
    t = [int(s)-1 for s in word]
    for i, j in zip(t, t[1:] + t[:1]):
        v[i] = j
    return tuple(v)


def power(g, n):
    value = tuple(range(5))
    for _ in range(n):
        value = compose(g, value)
    return value


def even(p):
    return sum(x > y for i, x in enumerate(p) for y in p[i+1:]) % 2 == 0


one = tuple(range(5))
group = [p for p in permutations(one) if even(p)]
b, d = cycle("145"), cycle("13425")
a = conj(conj(b, d), d)
c = conj(a, inverse(b))
assert a == cycle("345") and c == cycle("143")
assert power(b, 3) == power(d, 5) == power(compose(b, inverse(d)), 2) == one
generated = {one}
while True:
    larger = generated | {compose(g, h) for g in (b, d) for h in generated}
    if larger == generated:
        break
    generated = larger
assert generated == set(group)

h = compose(compose(compose(a, c), d), a)
assert h == compose(cycle("23"), cycle("45"))

reps3 = ("345", "235", "354", "145", "153", "134", "253", "135", "152", "123")
reps5 = ("12345", "12453", "12534", "14235", "14352", "14523")
orbits = [(cycle(r), conj(cycle(r), h)) for r in reps3 + reps5]
xlist = [x for orbit in orbits for x in orbit]
idx = {x: i for i, x in enumerate(xlist)}
assert len(idx) == len(xlist) == 32
assert set(xlist) == {conj(x, g) for x in (b, d) for g in group}

table = [[idx[conj(x, y)] for y in xlist] for x in xlist]


def product(v, w):
    z = [0]*len(v)
    for i, vi in enumerate(v):
        for j, wj in enumerate(w):
            z[table[i][j]] += vi*wj
    return z


p = [int(x == c)-int(x == a) for x in xlist]
t = [int(x == b)-int(x == d) for x in xlist]
spt = [v+w for v, w in zip(p, t)]
e = [v-w for v, w in zip(p, product(t, spt))]
u = [e[i] + e[idx[conj(x, h)]] for i, x in enumerate(xlist)]

v3 = [s if i < 20 else 0 for i, s in enumerate(u)]
v5 = [s if i >= 20 else 0 for i, s in enumerate(u)]

cases = (
    (v3, (-1,0,-1,-1,1,0,0,0,1,1), (0,)*6),
    (v5, (0,)*10, (1,0,-1,0,1,-1)),
    (product(v3, v3), (-2,1,-2,0,1,0,1,0,1,0), (0,)*6),
    (product(v3, v5), (1,-1,1,-1,0,0,-1,0,0,1), (0,)*6),
    (product(v5, v3), (0,)*10, (1,0,-1,0,1,-1)),
    (product(v5, v5), (0,)*10, (0,)*6),
)
for actual, first, second in cases:
    expected = [s for s in first + second for _ in range(2)]
    assert actual == expected
assert product(u, u) == u
assert sum(u) == 0 and sum(s != 0 for s in u) == 20
print("Q32: four defining relations, one-product expression, and all 32 square coefficients verified.")
