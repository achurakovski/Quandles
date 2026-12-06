"""Integer certificate for a four-relator quandle on two letters."""
from collections import Counter


def cycle(*points):
    p = list(range(1, 6))
    for i, j in zip(points, points[1:] + points[:1]):
        p[i - 1] = j
    return tuple(p)


def compose(p, q):
    return tuple(p[i - 1] for i in q)


def inverse(p):
    return tuple(p.index(i) + 1 for i in range(1, 6))


def act(x, y):
    return compose(compose(y, x), inverse(y))


a = cycle(1, 5, 3)
b = cycle(1, 2, 3, 4, 5)
d = act(a, b)
c = act(d, b)
letters = dict(a=a, b=b, c=c, d=d)


def word(w):
    x = letters[w[0]]
    for y in w[1:]:
        x = act(x, letters[y])
    return x


assert word("baaa") == b and word("abbbbb") == a
assert word("abab") == a and word("baba") == b


def paired_sum(terms):
    z = Counter()
    for label, coefficient in terms:
        x = word(label)
        z[x] += coefficient
        z[act(act(x, b), a)] += coefficient
    return z


def product(z, w):
    value = Counter()
    for x, m in z.items():
        for y, n in w.items():
            value[act(x, y)] += m * n
    return value


u = paired_sum([("a", 1), ("b", 1), ("c", 1), ("d", -1),
                ("ad", 1), ("ac", -1), ("aca", -1), ("bac", 1),
                ("bdc", -1), ("bd", -1)])
assert set(u.values()) == {-1, 1} and len(u) == 20 and u.total() == 0
assert product(u, u) == u

representatives = ["b", "bc", "bd", "bac", "bcb", "bdc",
                   "d", "a", "c", "cb", "ad", "dc", "ac", "aca", "acb", "caac"]
xs = [word(w) for w in representatives]
points = set(xs) | {act(act(x, b), a) for x in xs}
assert len(points) == 32
assert all(act(x, y) in points for x in points for y in points)
three_part = Counter({x: m for x, m in u.items() if compose(compose(x, x), x) == cycle()})
five_part = Counter({x: m for x, m in u.items() if x not in three_part})
ux, uy = product(u, three_part), product(u, five_part)
assert [ux[x] for x in xs] == [1, 0, -1, 1, 0, -1, 0, -1, -1, 5, 2, -2, 0, -6, 5, -2]
assert [uy[x] for x in xs] == [0] * 6 + [-1, 2, 2, -5, -1, 2, -1, 5, -5, 2]

# This particular witness belongs to an integral line of idempotents.
v = paired_sum([("b", 2), ("bdc", -2), ("a", 1), ("c", 1),
                ("dc", -1), ("caac", -1)])
assert any(v.values()) and product(v, v) == Counter()
assert product(u, v) == Counter() and product(v, u) == v
print("Verified 32 distinct labels, the four defining relations, all 32 square coefficients, and the affine line.")
