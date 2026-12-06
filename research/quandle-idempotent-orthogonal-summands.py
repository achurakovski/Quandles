"""Compare the joint 1-eigenspaces of left and right multiplication, over Q."""
from pathlib import Path
from runpy import run_path


def rank_mod_11(rows):
    rows = [[x % 11 for x in row] for row in rows]
    rank = 0
    for j in range(len(rows[0])):
        k = next((i for i in range(rank, len(rows)) if rows[i][j]), None)
        if k is None:
            continue
        rows[k], rows[rank] = rows[rank], rows[k]
        row = rows[rank]
        inverse = pow(row[j], -1, 11)
        for i in range(rank + 1, len(rows)):
            if rows[i][j]:
                factor = rows[i][j] * inverse % 11
                rows[i] = [(a - factor*b) % 11 for a, b in zip(rows[i], row)]
        rank += 1
    return rank


base = Path(__file__).resolve().parent
for name, expected in (
    ("Q24-positive-presentation-certificate.py", 23),
    ("presented-quandle-34.py", 33),
    ("quandle114-wreath-strict.py", 112),
):
    model = run_path(str(base / name))
    table, u = model["table"], model["u"]
    n = len(u)
    left = [[-int(i == j) for j in range(n)] for i in range(n)]
    right = [r[:] for r in left]
    for i, row in enumerate(table):
        for j, k in enumerate(row):
            left[k][j] += u[i]
            right[k][i] += u[j]
    rows = left + right
    assert rank_mod_11(rows) == expected
    if n == 114:
        e = model["e"]
        other = [x - y for x, y in zip(u, e)]
        multiply = model["product"]
        assert any(e) and any(other) and not any(x*y for x,y in zip(e, other))
        assert multiply(e, e) == e and multiply(other, other) == other
        assert not any(multiply(e, other)) and not any(multiply(other, e))
        independent = [e, other]
    else:
        independent = [u]
    assert all(not any(sum(a*b for a,b in zip(row, w)) for row in rows)
               for w in independent)
    assert n - expected == len(independent)
    print(f"Q{n}: rank {expected} modulo 11; joint fixed space over Q of dimension {n - expected}.")
