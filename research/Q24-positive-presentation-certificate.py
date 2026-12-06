"""Felsch enumeration bounding the size of a positive presentation of Q24.

Use right cosets of <A> in V = <s,t | s^2,t^3,A^7,[E,A]>, with
A=t^-1 s, B=s t^-1, C=B^2 A B^-2 and E=(BC)A(BC)^-1.
Each new name denotes an endpoint of a known coset times a generator.
Identifications follow solely by scanning defining relators or by uniqueness
of the endpoint of an edge. Thus the final closed table gives an upper bound.
"""


def inverse(word):
    return tuple(-x for x in reversed(word))


def concatenate(*words):
    result = []
    for word in words:
        for x in word:
            if result and result[-1] == -x:
                result.pop()
            else:
                result.append(x)
    return tuple(result)


def conjugate(x, y):
    return concatenate(y, x, inverse(y))


s, t = (1,), (2,)
A = concatenate(inverse(t), s)
B = concatenate(s, inverse(t))
C = conjugate(conjugate(A, B), B)
E = conjugate(conjugate(A, C), B)


def columns(word):
    return tuple(2*(abs(x)-1) + (x < 0) for x in word)


relations = []
for w in (s*2, t*3, A*7, concatenate(conjugate(A, E), inverse(A))):
    while len(w) > 1 and w[0] == -w[-1]:
        w = w[1:-1]
    relations.append(columns(w))

subgroup_word = columns(A)
edges = [[None]*4]
parents = [0]
changes = 0


def representative(i):
    while parents[i] != i:
        parents[i] = parents[parents[i]]
        i = parents[i]
    return i


def identify(i, j):
    global changes
    pending = [(i, j)]
    while pending:
        i, j = map(representative, pending.pop())
        if i == j:
            continue
        low, high = sorted((i, j))
        parents[high] = low
        changes += 1
        for column, target in enumerate(edges[high]):
            if target is None:
                continue
            old_target = edges[low][column]
            if old_target is None:
                edges[low][column] = target
            else:
                pending.append((old_target, target))


def follow(i, column):
    target = edges[representative(i)][column]
    return None if target is None else representative(target)


def join(i, column, j):
    global changes
    for start, letter, end in ((i, column, j), (j, column ^ 1, i)):
        old_target = follow(start, letter)
        if old_target is None:
            edges[representative(start)][letter] = representative(end)
            changes += 1
        else:
            identify(old_target, end)


def scan(start, word):
    left, right = 0, len(word)
    i = j = start
    while left < right:
        target = follow(i, word[left])
        if target is None:
            break
        i, left = target, left+1
    while left < right:
        target = follow(j, word[right-1] ^ 1)
        if target is None:
            break
        j, right = target, right-1
    if left == right:
        identify(i, j)
    elif left+1 == right:
        join(i, word[left], j)


while True:
    before = changes
    scan(0, subgroup_word)
    for i in range(len(edges)):
        if representative(i) == i:
            for w in relations:
                scan(i, w)
    if changes != before:
        continue
    frontier = next(((i, col) for i in range(len(edges)) if representative(i) == i
                     for col in range(4) if follow(i, col) is None), None)
    if frontier is None:
        break
    n = len(edges)
    assert n < 42
    edges.append([None]*4)
    parents.append(n)
    join(*frontier, n)

names = [i for i in range(len(edges)) if representative(i) == i]
assert len(edges) == 42 and len(names) == 24


def trace(i, w):
    for col in w:
        i = follow(i, col)
    return i


assert trace(0, subgroup_word) == 0
assert all(trace(i, w) == i for i in names for w in relations)
assert all(follow(follow(i, c), c ^ 1) == i for i in names for c in range(4))


def rep(i, j):
    return min((i % 7, j % 7), (-i % 7, -j % 7))


def star(x, y):
    d = x[0]*y[1]-x[1]*y[0]
    return rep(x[0]+d*y[0], x[1]+d*y[1])


a, b = (1, 0), (0, 1)
ab, ba = star(a, b), star(b, a)
c = star(ab, b)
d = star(c, b)
assert star(ab, a) == b and star(ba, b) == a
assert star(d, b) == star(ab, ba)
assert star(ba, star(a, c)) == ba
orbit = {a}
pending = [a]
while pending:
    x = pending.pop()
    for y in (a, b):
        z = star(x, y)
        if z not in orbit:
            orbit.add(z)
            pending.append(z)
assert len(orbit) == 24
print("42 coset names, 24 surviving cosets, 24 distinct generated vectors.")

# Form the five-term element and its cyclic sum over Z.
points = sorted(orbit)
npoints = len(points)
index = {x: i for i, x in enumerate(points)}
table = [[index[star(x, y)] for y in points] for x in points]
def ring_product(left, right):
    result = [0] * npoints
    for i, lx in enumerate(left):
        for j, ry in enumerate(right):
            result[table[i][j]] += lx * ry
    return result


u = [0] * npoints
for term, coeff in ((d,1), (a,-1), (star(a,c),2), (star(ab,c),-1), (star(c,d),-1)):
    for _ in range(3):
        u[index[term]] += coeff
        term = star(star(term,b),a)
assert u[index[a]] == -1 and sum(u) == 0 and ring_product(u,u) == u
assert sum(v != 0 for v in u) == 15

# A line through u requires (L_u+R_u-I)z=0 and z squared equal to zero.
from fractions import Fraction
columns = []
for i in range(npoints):
    unit = [int(i == j) for j in range(npoints)]
    columns.append([x+y-b for x,y,b in zip(ring_product(u,unit),ring_product(unit,u),unit)])
matrix = [[Fraction(x) for x in row] for row in zip(*columns)]
pivots = []
for j in range(npoints):
    i = len(pivots)
    k = next((k for k in range(i,npoints) if matrix[k][j]),None)
    if k is None:
        continue
    matrix[i],matrix[k] = matrix[k],matrix[i]
    pivot = matrix[i][j]
    matrix[i] = [x/pivot for x in matrix[i]]
    for k in range(npoints):
        if k != i:
            scale = matrix[k][j]
            matrix[k] = [x-scale*y for x,y in zip(matrix[k],matrix[i])]
    pivots.append(j)
assert len(pivots) == 23
free, = set(range(npoints)) - set(pivots)
z = [0]*npoints
z[free] = 44
for i,j in enumerate(pivots):
    z[j] = -44 * matrix[i][free]
assert all(x.denominator == 1 for x in z)
assert ring_product(z,z)[index[(0,2)]] == 84
print("Verified u*u=u over Z, support 15, augmentation zero, and no idempotent line through u.")
