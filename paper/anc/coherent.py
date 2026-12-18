"""Check coherent edge projections by elimination and explicit alignment.
Run python -I -B coherent.py. Integer arithmetic, matrix-unit basis.
"""
from pathlib import Path
from math import gcd
from itertools import product
import json


def matrices(frame, exchange, a, b, d):
    # Integral multiples d of the coherent reflection and phase test.
    assert a*a+b*b == d*d
    v = [[0]*8 for _ in range(8)]
    z = [[0]*8 for _ in range(8)]
    for j in range(4):
        x, y = divmod(j, 2)
        if frame in (2, 3):
            x ^= 1
        phase = -1 if frame in (1, 3) and x else 1
        k = 2*y+x if exchange else 2*x+y
        v[j][j], v[k+4][k+4] = a, -a
        v[j][k+4] = v[k+4][j] = phase*b
        z[j][j], z[j+4][j+4] = d, -d
    for i, j in product(range(8), repeat=2):
        assert sum(v[i][k]*v[k][j] for k in range(8)) == d*d*int(i == j)
    return z, v


def primitive(row):
    g = gcd(*row)
    return tuple(x//g for x in row) if g else tuple(row)


def echelon(matrices):
    # Engine 1. Build the two commutators on all matrix entries,
    # eliminate over Q using primitive integer rows.
    pivots = {}
    for g in matrices:
        for i, j in product(range(8), repeat=2):
            row = [0]*64
            for k in range(8):
                row[8*k+j] += g[i][k]
                row[8*i+k] -= g[k][j]
            for p in sorted(pivots):
                if row[p]:
                    y = pivots[p]
                    row = primitive([y[p]*r-row[p]*s for r, s in zip(row, y)])
            p = next((k for k, x in enumerate(row) if x), None)
            if p is not None:
                pivots[p] = primitive(row)
    return pivots


def aligned_basis(frame, exchange):
    # Engine 2. The other block is a signed permutation of the first.
    # No deformed gate entries enter this calculation. Table acts on
    # signed one-based labels of the four data basis states.
    perm = ((1, 2, 3, 4), (1, 2, -3, -4), (3, 4, 1, 2), (-3, -4, 1, 2))[frame]
    if exchange:
        perm = tuple((1 if x > 0 else -1)*(1, 3, 2, 4)[abs(x)-1] for x in perm)
    vectors = []
    for i, j in product(range(4), repeat=2):
        u = [0]*64
        u[8*i+j] = 1
        u[8*(3+abs(perm[i]))+3+abs(perm[j])] = 1 if perm[i]*perm[j] > 0 else -1
        vectors.append(u)
    return vectors


def check(frame, exchange, a, b, d):
    system = echelon(matrices(frame, exchange, a, b, d))
    basis = aligned_basis(frame, exchange)
    assert all(sum(r*s for r, s in zip(row, vec)) == 0
               for row in system.values() for vec in basis)
    if b == 0:
        assert len(system) == 32  # phase tests alone allow two free diagonal blocks
        return 0
    assert len(system) == 64-len(basis)
    # For each matrix unit test twice the orthogonal projection.
    # Check orthogonality of the residual by membership in the row span.
    for j in range(64):
        projection = [sum(v[j]*v[k] for v in basis) for k in range(64)]
        residual = [2*int(k == j)-projection[k] for k in range(64)]
        for p in sorted(system):
            if residual[p]:
                y = system[p]
                residual = primitive([y[p]*x-residual[p]*z for x, z in zip(residual, y)])
        assert not any(residual)
    return 64


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    cases = [(0, 1, 1), (3, 4, 5), (4, -3, 5), (-5, 12, 13),
             (20, 21, 29), (39999, 400, 40001), (1, 0, 1)]
    tests = []
    for a, b, d in cases:
        total = sum(check(f, x, a, b, d) for f, x in product(range(4), range(2)))
        tests.append({"a_b_d": [a, b, d], "orientations_and_frames": 8,
                      "projected_matrix_units": total, "dimension": 16 if b else 32})
    result = {"engines": ["integer elimination of both commutators",
                          "transported block matrix units and their span"],
              "scope": "One pair of classical labels with two qubits, including b=0 as negative control",
              "cases": tests, "agreed": True}
    Path("coherent.run.json").write_text(json.dumps(result, indent=2)+"\n", encoding="utf-8")
    print(tests)
