"""Verify integral idempotents in the quandle of pairs of points of P^1(F_13)."""
from itertools import combinations

P = 13
INF = 13
points = range(14)
pairs = list(combinations(points, 2))
representatives = [(5, 8), (3, 11), (2, 4), (5, 6), (4, INF),
                   (1, 6), (7, 12), (9, INF), (9, 11), (1, 3)]
coefficients = (-2, 0, 1, 1, 1, -1, 2, -1, 0, -3)
direction = (0, 0, -1, 0, 1, 0, -1, 0, 1, 0)
character = (3, -4, 6, 4, -1, 0, -1, 0, 6, 0)


def mobius(matrix, x):
    a, b, c, d = matrix
    num, den = (a, c) if x == INF else (a*x + b, c*x + d)
    return INF if den % P == 0 else num * pow(den, -1, P) % P


def transform(matrix, pair):
    return tuple(sorted(mobius(matrix, x) for x in pair))


def reflection(pair):
    r, s = pair
    if s == INF:
        return (-1, 2*r, 0, 1)
    return (r+s, -2*r*s, 2, -r-s)


def orbit(pair):
    generators = ((0, -1, 1, 0), (0, 3, 4, 1))
    found = {pair}
    todo = [pair]
    while todo:
        source = todo.pop()
        for g in generators:
            target = transform(g, source)
            if target not in found:
                found.add(target)
                todo.append(target)
    return found


orbits = [orbit(pair) for pair in representatives]
sizes = tuple(map(len, orbits))
assert sizes == (3, 12, 12, 12, 6, 12, 6, 12, 12, 4)
assert sum(sizes) == len(pairs) and set.union(*orbits) == set(pairs)
for weights, expected_scalar in ((coefficients, 1), (direction, 0)):
    weight = {x: a for o, a in zip(orbits, weights) for x in o}
    assert sum(weight.values()) == 0 and any(weight.values())
    for pair in pairs:
        # Reflection is its own inverse, so this gives the coefficient at pair.
        for o, value in zip(orbits, character):
            assert sum(weight[transform(reflection(y), pair)] for y in o) == value * weight[pair]
    assert sum(c*a for c, a in zip(character, weights)) == expected_scalar

print("Verified 91 pairs, 10 orbits, and both common eigenvectors.")
