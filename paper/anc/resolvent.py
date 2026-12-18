"""Exact test of the tracial-measure argument for unbounded observables.
Run python -I -B resolvent.py. Standard library only.

D is a symmetric integer tridiagonal. A = D+(c I+L vv^T)/n for a
sign vector v, c = 0 or ±1 and a nontrivial integer L. The bad
spectral subspace for threshold 1/n has normalized trace exactly 1/n.
A and D need not commute. Work with integer numerators throughout.
"""
from pathlib import Path
from math import gcd
from fractions import Fraction
from time import monotonic
import json


def full_inverse(n, d, b, v, c, scale):
    # Engine 1. Form B=nA, eliminate on the real matrix B^2+n^2 I.
    # Fraction-free Gauss-Jordan leaves det times the inverse on the
    # right. The resolvent is n(B+i nI) times this inverse.
    B = [[scale*x*y for y in v] for x in v]
    for j in range(n):
        B[j][j] += n*d[j]+c
        if j:
            B[j-1][j] += n*b[j-1]
            B[j][j-1] += n*b[j-1]
    mat = []
    for i in range(n):
        row = [sum(x*y for x, y in zip(B[i], other)) for other in B]
        row[i] += n*n
        mat.append(row + [int(i == j) for j in range(n)])
    old = 1
    for k in range(n):
        pivot = mat[k][k]
        assert pivot > 0
        pivotrow = mat[k]
        for i, row in enumerate(mat):
            if i == k:
                continue
            coeff = row[k]
            for j in range(k+1, 2*n):
                value = row[j]*pivot-coeff*pivotrow[j]
                q, rem = divmod(value, old)
                assert rem == 0
                row[j] = q
        old = pivot
    re, im = [], []
    for i in range(n):
        for j in range(n):
            re.append(n*sum(B[i][k]*mat[k][n+j] for k in range(n)))
            im.append(n*n*mat[i][n+j])
    return old, re, im


def times(x, y):
    a, b = x
    c, d = y
    return (a*c-b*d, a*d+b*c)


def minus(x, y):
    return (x[0]-y[0], x[1]-y[1])


def mult(z, t):
    return z[0]*t, z[1]*t


def prefix(diag, sub):
    # Principal-minor recurrence for a complex tridiagonal matrix.
    out = [(1, 0), diag[0]]
    for i in range(1, len(diag)):
        out.append(minus(times(diag[i], out[-1]), mult(out[-2], sub[i-1]**2)))
    return out


def tri_data(n, d, b, c):
    diag = [(x*n+c, -n) for x in d]
    sub = [n*x for x in b]
    u = prefix(diag, sub)
    w = prefix(diag[::-1], sub[::-1])[::-1]
    cof = [[None]*n for _ in range(n)]
    for i in range(n):
        off = 1
        for j in range(i, n):
            x = mult(times(u[i], w[j+1]), off)
            cof[i][j] = cof[j][i] = x
            if j < n-1:
                off *= -sub[j]
    return u[n], cof


def rank_update(n, base, v, scale):
    # Engine 2. Tridiagonal cofactors plus the complex rank-one formula.
    # M = cof/det. The inverse of T+L vv^T is
    # (cof*(det+L v^T cof v)-L*(cof v)*(cof v)^T)/(det*(det+L v^T cof v)).
    det, cof = base
    q = [(sum(a*x for (a, _), x in zip(row, v)),
          sum(b*x for (_, b), x in zip(row, v))) for row in cof]
    scalar = (sum(x*a for x, (a, _) in zip(v, q)), sum(x*b for x, (_, b) in zip(v, q)))
    h = minus(det, mult(scalar, -scale))
    z = times(det, h)
    conj = (z[0], -z[1])
    denom = z[0]**2+z[1]**2
    re, im = [], []
    for i in range(n):
        for j in range(n):
            a, b = times(minus(times(cof[i][j], h), mult(times(q[i], q[j]), scale)), conj)
            re.append(n*a)
            im.append(n*b)
    return denom, re, im


def same(A, B):
    a, r, i = A
    b, s, j = B
    assert a > 0 and b > 0
    g = gcd(a, b)
    a, b = a//g, b//g
    assert all(x*b == y*a for x, y in zip(r, s))
    assert all(x*b == y*a for x, y in zip(i, j))


def audit(n):
    diagonal = [(j*7+2) % 5-2 for j in range(n)]
    off = [1 if j % 3 else -2 for j in range(n-1)]
    base = {c: tri_data(n, diagonal, off, c) for c in (-1, 0, 1)}
    v0 = [1]*n
    a, r, s = original = full_inverse(n, diagonal, off, v0, 0, 0)
    same(original, rank_update(n, base[0], v0, 0))
    peak = Fraction(0)
    cannot_drop_tail = noncommuting = 0
    for mask in range(1 << (n-1)):
        v = [1]+[1-2*((mask >> j) & 1) for j in range(n-1)]
        dv = [diagonal[i]*v[i] + (off[i-1]*v[i-1] if i else 0)
              + (off[i]*v[i+1] if i+1 < n else 0) for i in range(n)]
        noncommuting += len({x*y for x, y in zip(dv, v)}) > 1
        c = mask % 3 - 1
        L = (2, -7, 65537, -(2**70+3))[mask % 4]
        b, p, q = result = full_inverse(n, diagonal, off, v, c, L)
        other = rank_update(n, base[c], v, L)
        same(result, other)
        sq = Fraction(sum((x*a-y*b)**2 for x, y in zip(p+q, r+s)), n*(a*b)**2)
        # Kernel/complement bounds add in squared tracial norm.
        assert sq*n*n <= 1+4*n
        cannot_drop_tail += sq*n*n > 1
        peak = max(peak, sq)
    assert noncommuting and cannot_drop_tail
    return {"dimension": n, "rank_one_cases": 1 << (n-1), "noncommuting": noncommuting,
            "violates_bound_if_bad_subspace_ignored": cannot_drop_tail,
            "largest_squared_error": str(peak), "agreement": True}


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    result = {"engines": ["fraction-free real elimination on B^2+n^2 I",
                          "complex tridiagonal cofactors and rank-one inverse"],
              "scope": "One large outlier, all sign directions modulo overall sign",
              "complete": False, "sizes": []}
    t = monotonic()
    for n in (4, 8, 16):
        row = audit(n)
        row["elapsed_s"] = round(monotonic()-t, 3)
        result["complete"] = n == 16
        result["sizes"].append(row)
        Path("resolvent.run.json").write_text(json.dumps(result, indent=2)+"\n", encoding="utf-8")
        print(n, row["rank_one_cases"], row["elapsed_s"], flush=True)
