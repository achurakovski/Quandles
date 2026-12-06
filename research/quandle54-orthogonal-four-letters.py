"""Integral table, presentation relations and joint fixed space for the 54-point example."""
from itertools import permutations


def cycle(*cycles):
    p = list(range(5))
    for s in cycles:
        for a, b in zip(s, s[1:] + s[:1]):
            p[int(a)-1] = int(b)-1
    return tuple(p)


def compose(a, b):
    return tuple(a[i] for i in b)


def conjugate(x, y):
    return tuple(y[x[y.index(i)]] for i in range(5))


def multiply(table, a, b):
    z = [0]*len(a)
    for i, vi in enumerate(a):
        if vi:
            for j, vj in enumerate(b):
                z[table[i][j]] += vi*vj
    return z


def shift(v, T, y):
    result = [0]*len(v)
    for i, c in enumerate(v):
        result[T[i][y]] = c
    return result


def echelon(rows, p):
    rows = [[x % p for x in row] for row in rows]
    cols = []
    for j in range(len(rows[0])):
        i = len(cols)
        k = next((k for k in range(i, len(rows)) if rows[k][j]), None)
        if k is None:
            continue
        rows[i], rows[k] = rows[k], rows[i]
        scale = pow(rows[i][j], -1, p)
        rows[i] = [x*scale % p for x in rows[i]]
        for k, row in enumerate(rows):
            if k != i and row[j]:
                scale = row[j]
                rows[k] = [(x-scale*y) % p for x, y in zip(row, rows[i])]
        cols.append(j)
    return rows[:len(cols)], cols


G = [g for g in permutations(range(5))
     if sum(x>y for i,x in enumerate(g) for y in g[i+1:]) % 2 == 0]
a, b = cycle("12345"), cycle("23","45")
points = sorted({conjugate(x,g) for x in (a,b) for g in G})
assert len(points) == 27
T = [[points.index(conjugate(x,y)) for y in points] for x in points]
x, y = points.index(a), points.index(b)


def word(base, letters):
    for j in letters:
        base = T[base][j]
    return base


assert word(y, [x]*5) == y and word(x, [y]*2) == x
assert all(word(z, [y,x]*3) == z for z in range(27))
other = T[T[y][T[y][x]]][x]
assert points[other] == cycle("24","35") and T[y][other] == y
eye = [[int(i==j) for i in range(27)] for j in range(27)]
p, q = T[x][y], T[y][x]
u1, u2 = [[i-j+k for i,j,k in zip(eye[x],eye[p],eye[y])],
          [i-j for i,j in zip(eye[p],eye[q])]]
v = [i-j+k for i,j,k in zip(eye[q],eye[y],multiply(T,u1,u2))]
hv = v
for term in (p,p,q,y):
    hv = shift(hv,T,term)
h = T[y][T[q][x]]
assert points[h] == cycle("13","45")
assert hv == shift(v,T,h)
e = [i+j for i,j in zip(v,hv)]
assert sum(e)==0 and sum(bool(i) for i in e)==15 and multiply(T,e,e)==e
generated = {i for i, v in enumerate(e) if v}
while True:
    larger = generated | {T[i][j] for i in generated for j in generated}
    if larger == generated:
        break
    generated = larger
assert len(generated)==27
table = [[i if i//27 != j//27 else 27*(i//27)+T[i%27][j%27] for j in range(54)] for i in range(54)]
e1, e2 = e+[0]*27, [0]*27+e
u = e+e
assert multiply(table,u,u)==u and not any(multiply(table,e1,e2)) and not any(multiply(table,e2,e1))


def left_right(T, w):
    n = len(w)
    left = [[0]*n for _ in range(n)]
    right = [[0]*n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            left[T[i][j]][j] += w[i]
            right[T[i][j]][i] += w[j]
    return left, right


L,R = left_right(table,u)
rows = [[c-int(i==j) for j,c in enumerate(row)] for mat in (L,R) for i,row in enumerate(mat)]
assert len(echelon(rows,11)[1])==52
L,R = left_right(T,e)
J = [[L[i][j]+R[i][j]-int(i==j) for j in range(27)] for i in range(27)]
rows, piv = echelon(J,13)
ker = []
for j in range(27):
    if j in piv:
        continue
    v = [int(i==j) for i in range(27)]
    for i,col in enumerate(piv):
        v[col] = -rows[i][j] % 13
    ker.append(v)
assert len(ker)==2
v,w=ker
vv=multiply(T,v,v)
vw=[a+b for a,b in zip(multiply(T,v,w), multiply(T,w,v))]
ww=multiply(T,w,w)
minor=[[a%13 for a in row] for row in list(zip(vv,vw,ww))[:3]]
assert minor==[[4,1,4],[12,8,4],[9,0,4]] and len(echelon(minor,13)[1])==3
print("Verified the four-letter formula, 30 support elements generating 54, rank 52 modulo 11,")
print("and the absence of square-zero tangent directions in the 27-point summand modulo 13; tangent dimension",len(ker))
