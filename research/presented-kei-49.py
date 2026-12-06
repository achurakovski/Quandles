"""Verify the 49-element involutory quandle and its integral idempotent."""
from itertools import product


def projective(a, b, c):
    triple = tuple(x % 7 for x in (a, b, c))
    scale = pow(next(x for x in triple if x), -1, 7)
    return tuple(x * scale % 7 for x in triple)


def operation(x, y):
    a, b, c = x
    d, e, f = y
    trace = 2 * a * d + b * f + c * e
    norm = d * d + e * f
    return projective(trace * d - norm * a,
                      trace * e - norm * b,
                      trace * f - norm * c)


def row(x):
    a, b, c = x
    if a == 0:
        return 0 if c in (1, 2, 4) else 1
    if b == c == 0:
        return 2
    if b * c == 0:
        return 3
    return 3 + b * c % 7


points = sorted({projective(a, b, c) for a, b, c in product(range(7), repeat=3)
                 if (a * a + b * c) % 7})
assert len(points) == 49
points_set = set(points)
assert all(operation(x, x) == x for x in points)
assert all(operation(x, y) in points_set and operation(operation(x, y), y) == x
           for x, y in product(points, repeat=2))
assert all(operation(operation(x, y), z) == operation(operation(x, z), operation(y, z))
           for x, y, z in product(points, repeat=3))

seeds = [(1, 0, 0), (1, 1, 0), (0, 1, 6)]
reachable = set(seeds)
while True:
    more = {operation(x, y) for x in reachable for y in seeds} - reachable
    if not more:
        break
    reachable.update(more)
assert reachable == points_set
for x in points:
    a, b, c = x
    assert [operation(x, y) for y in seeds] == [
        projective(a, -b, -c), projective(a+c, 2*a+c-b, -c), projective(a, c, b)]

alpha = (4, 0, 6, -1, -2, 0, 1, 0, 0)
beta = (0, 2, 0, 0, 0, 0, 0, -2, 1)
A = {x: alpha[row(x)] for x in points}
B = {x: beta[row(x)] for x in points}
u = {x: -5*A[x] + 6*B[x] for x in points}


def ring_product(left, right):
    out = dict.fromkeys(points, 0)
    for x, y in product(points, repeat=2):
        out[operation(x, y)] += left[x] * right[y]
    return out


for left in (A, B):
    for right, scalar in ((A, 13), (B, 11)):
        assert ring_product(left, right) == {x: scalar*left[x] for x in points}
assert sum(A.values()) == sum(B.values()) == sum(u.values()) == 0
assert u[(1, 0, 0)] == -30
assert ring_product(u, u) == u
print("49 points, 147 presentation relations, all quandle axioms,")
print("A*A=13A, A*B=11A, B*A=13B, B*B=11B, u*u=u and augmentation 0.")
