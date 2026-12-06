"""Exact certificates for the 34-element conjugation quandle Q = transpositions and 5-cycles in S5."""
from itertools import permutations


def multiply(x, y):
    return tuple(x[j] for j in y)


def inverse(x):
    return tuple(x.index(j) for j in range(len(x)))


def conjugate(x, y):
    """The quandle operation is x*y = yxy^{-1}."""
    return multiply(multiply(y, x), inverse(y))


def from_cycles(*cycles):
    result = list(range(5))
    for cycle in cycles:
        points = [int(i) - 1 for i in cycle]
        for i, j in zip(points, points[1:] + points[:1]):
            result[i] = j
    return tuple(result)


def determinant_mod_prime(matrix, prime):
    matrix = [[x % prime for x in row] for row in matrix]
    det = 1
    size = len(matrix)
    for j in range(size):
        pivot = next((k for k in range(j, size) if matrix[k][j]), None)
        if pivot is None:
            return 0
        if pivot != j:
            matrix[j], matrix[pivot] = matrix[pivot], matrix[j]
            det = -det
        entry = matrix[j][j]
        det = det * entry % prime
        for i in range(j + 1, size):
            factor = matrix[i][j] * pow(entry, -1, prime) % prime
            for k in range(j, size):
                matrix[i][k] = (matrix[i][k] - factor * matrix[j][k]) % prime
    return det % prime


h = from_cycles("23", "45")
representatives = (
    "45", "35", "34", "23", "15", "13",
    "12345", "12354", "12435", "12453", "12534", "12543",
    "14235", "14253", "14325", "14352", "14523", "14532",
)
orbit_coefficients = (0, 0, -1, 0, 1, 0, 1, 1, 2, 0, -2, -1, 1, -2, 0, 1, -1, 0)

orbits = []
for label in representatives:
    x = from_cycles(label)
    image = conjugate(x, h)
    orbits.append((x,) if image == x else (x, image))
points = [x for orbit in orbits for x in orbit]
n = len(points)
index = {x: i for i, x in enumerate(points)}
assert n == len(index) == 34

# Compare the enumerated set with both complete conjugacy classes in S5.
group = list(permutations(range(5)))
expected = {conjugate(from_cycles(c), g) for c in ("15", "12345") for g in group}
assert set(points) == expected

table = [[index[conjugate(x, y)] for y in points] for x in points]
u = [a for orbit, a in zip(orbits, orbit_coefficients) for x in orbit]


def product(left, right):
    out = [0] * n
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            out[table[i][j]] += a * b
    return out


assert sum(u) == 0 and sum(x != 0 for x in u) == 22
square = product(u, u)
for i in range(n):
    assert square[i] == u[i], (points[i], square[i], u[i])

# Confirm the same 34 coefficients by conjugating the output point backwards.
for z in points:
    actual = sum(u[index[conjugate(z, inverse(y))]] * u[index[y]] for y in points)
    assert actual == u[index[z]]

# Record the four cross products on the orbits of h.
transpositions = {p for orbit in orbits[:6] for p in orbit}
A = [a if x in transpositions else 0 for x, a in zip(points, u)]
B = [a - b for a, b in zip(u, A)]
cross_checks = (
    (product(A, A), [2, 0, 1, 0, 0, -2] + [0] * 12),
    (product(A, B), [-2, 0, -2, 0, 1, 2] + [0] * 12),
    (product(B, A), [0] * 6 + [0, -1, 1, -1, -2, 0, 0, -2, 1, 2, 1, 1]),
    (product(B, B), [0] * 6 + [1, 2, 1, 1, 0, -1, 1, 0, -1, -1, -2, -1]),
)
for actual, target in cross_checks:
    assert actual == [a for orbit, a in zip(orbits, target) for x in orbit]

# L is left multiplication by u, and R is right multiplication by u minus identity.
L = [[0] * n for i in range(n)]
R = [[-int(i == j) for j in range(n)] for i in range(n)]
for i in range(n):
    for j in range(n):
        k = table[i][j]
        L[k][j] += u[i]
        R[k][i] += u[j]
columns = list(zip(*(L + R)))
gram = [[sum(a * b for a, b in zip(col1, col2)) for col2 in columns] for col1 in columns]
residues = {p: determinant_mod_prime(gram, p) for p in (2, 3, 5, 7, 11)}
assert all(residues[p] == 0 for p in (2, 3, 5, 7))
assert residues[11] == 1
print("34 square coefficients verified in two ways.")
print("det(L^t L + R^t R) modulo small primes:", residues)


def kernel_mod_prime(matrix, prime):
    reduced = [[x % prime for x in row] for row in matrix]
    dimension = len(reduced[0])
    pivots = []
    for j in range(dimension):
        r = len(pivots)
        pivot = next((i for i in range(r, len(reduced)) if reduced[i][j]), None)
        if pivot is None:
            continue
        reduced[r], reduced[pivot] = reduced[pivot], reduced[r]
        factor = pow(reduced[r][j], -1, prime)
        reduced[r] = [x * factor % prime for x in reduced[r]]
        for i in range(len(reduced)):
            if i == r:
                continue
            factor = reduced[i][j]
            reduced[i] = [(a - factor * b) % prime for a, b in zip(reduced[i], reduced[r])]
        pivots.append(j)
    basis = []
    for j in range(dimension):
        if j in pivots:
            continue
        w = [int(i == j) for i in range(dimension)]
        for k, pivot in enumerate(pivots):
            w[pivot] = -reduced[k][j] % prime
        basis.append(w)
    return basis


# A line of idempotents u+tw requires (L+R)w=0 and w*w=0.
prime = 11
linear_part = [[L[i][j] + R[i][j] for j in range(n)] for i in range(n)]
basis = kernel_mod_prime(linear_part, prime)
assert len(basis) == 2
a, b = basis
aa, ab, ba, bb = product(a, a), product(a, b), product(b, a), product(b, b)
minor = [[aa[i] % prime, (ab[i] + ba[i]) % prime, bb[i] % prime] for i in (0, 1, 3)]
assert minor == [[0, 4, 3], [0, 10, 3], [9, 4, 7]]
assert determinant_mod_prime(minor, prime) == 3
print("Linearized kernel dimension modulo 11 is 2; quadratic minor:", minor)

# Evaluate the relations and the integral witness as words in the two letters.
letters = {"a": from_cycles("15"), "b": from_cycles("12345")}


def word(x, suffix):
    for symbol in suffix:
        x = conjugate(x, letters[symbol])
    return x


for name, prefix in (("c", "a"), ("d", "c"), ("f", "d"), ("g", "f")):
    letters[name] = word(letters[prefix], "b")
letters["k"] = conjugate(letters["c"], word(letters["b"], "a"))
x, y = letters["a"], letters["b"]
assert word(y, "aa") == y and word(x, "bbbbb") == x
assert word(x, "c") == word(letters["c"], "a")
assert word(x, "d") == word(x, "f") == x
assert word(y, "fdca") == y
assert multiply(letters["g"], letters["d"]) == h
delta = [0] * n
delta[index[x]] += 1
delta[index[letters["f"]]] -= 1
for suffix, coeff in (("", 1), ("g", 1), ("f", 2), ("ag", 1), ("ka", 1),
                      ("kf", -2), ("k", -1), ("kad", -2), ("dc", -1)):
    delta[index[word(y, suffix)]] += coeff
assert all(delta[i] + delta[index[word(x, "dg")]] == u[i] for i, x in enumerate(points))


def integer_determinant(rows):
    """Fraction-free elimination with exact divisions."""
    rows = [row[:] for row in rows]
    sign, previous = 1, 1
    for col in range(len(rows)-1):
        pivot_row = next((k for k in range(col, len(rows)) if rows[k][col]), None)
        if pivot_row is None:
            return 0
        if pivot_row != col:
            rows[pivot_row], rows[col] = rows[col], rows[pivot_row]
            sign = -sign
        pivot = rows[col][col]
        for i in range(col+1, len(rows)):
            for j in range(col+1, len(rows)):
                numerator = pivot*rows[i][j] - rows[i][col]*rows[col][j]
                assert numerator % previous == 0
                rows[i][j] = numerator // previous
        previous = pivot
    return sign*rows[-1][-1]


# All the following ranks and products can be verified over Z without finite fields.
indices = [i for i in range(34) if i not in (31, 33)]
rank_minor = [[linear_part[i][j] for j in indices] for i in indices]
assert integer_determinant(rank_minor) == -5170032000
kernel_rows = (
    (4, -10, 11, -14, -1, 5, 2, -10, 21, -3, -21, 10, -10, -26, 3, 29, 3, 2),
    (-4, 16, -61, 42, 39, -13, 23, 50, 24, 1, -19, -32, 32, -27, -1, -17, -20, -14),
)
v, w = [[c for orbit, c in zip(orbits, row) for _ in orbit] for row in kernel_rows]
for vector in (v, w):
    assert all(sum(a*b for a,b in zip(row, vector)) == 0 for row in linear_part)
vv, vw, wv, ww = product(v,v), product(v,w), product(w,v), product(w,w)
minor = [[vv[i], vw[i]+wv[i], ww[i]] for i in (0, 8, 30)]
assert minor == [[36, 230, -74], [-30, -2, -12], [226, 74, -192]]
assert integer_determinant(minor) == -1771936
print("Verified the two-letter formula, all six relations, and both integer minors.")
