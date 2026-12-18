"""Finite exact checks of the quantum lift. Run python -I -B qubits.py.
All complex numbers in the matrix engine are Gaussian integers of small
magnitude, exactly represented by the built-in complex type.
"""
from itertools import product
from pathlib import Path
import json


def entry(j, i):
    return int(j == i)


def tensor(a, b):
    return [[x*y for x in r for y in s] for r in a for s in b]


def dagger(m):
    return [[x.conjugate() for x in row] for row in zip(*m)]


def multiply(a, b):
    cols = list(zip(*b))
    return [[sum(u*v for u, v in zip(r, c)) for c in cols] for r in a]


def scaled(c, m):
    return [[c*x for x in r] for r in m]


ID = [[1, 0], [0, 1]]
X = [[0, 1], [1, 0]]
Y = [[0, -1j], [1j, 0]]
Z = [[1, 0], [0, -1]]
P = (ID, X, Z, Y)
ROT = (ID, Z, X, multiply(Z, X))
SWAP = [[entry(i, 2*(j % 2) + j//2) for j in range(4)] for i in range(4)]
ID4 = tensor(ID, ID)


def transported(active, m):
    return tensor([[entry(i, active)*entry(j, active) for j in range(2)]
                   for i in range(2)], m)


def edge(swap, b0, b1):
    # Pair of classical patterns. The forward edge applies the two frame
    # updates BEFORE the new layout. The backward edge is the true adjoint.
    d = tensor(ROT[b0], ROT[b1])
    if swap:
        d = multiply(SWAP, d)
    back = dagger(d)
    zero = [[0]*4 for _ in range(4)]
    return [r+s for r, s in zip(zero, back)] + [r+s for r, s in zip(d, zero)]


def character(label, point):
    # Engine 2. Point 0,1,2,3 encodes two independent signs, not a qubit.
    out = 1
    if label in (1, 3) and point % 2:
        out *= -1
    if label in (2, 3) and point >= 2:
        out *= -1
    return out


def virtual_image(side, swap, b0, b1, p0, p1):
    values = {}
    for u, v in product(range(4), repeat=2):
        f = character(p0, u)*character(p1, v)
        if side and swap:
            u, v = v, u
        u, v = u ^ b0, v ^ b1
        if not side and swap:
            u, v = v, u
        values[u, v] = f
    coeff = {}
    for j, k in product(range(4), repeat=2):
        c = sum(character(j, x)*character(k, y)*z for (x, y), z in values.items())
        if c:
            assert abs(c) == 16
            coeff[j, k] = c//16
    assert len(coeff) == 1
    ((j, k), c), = coeff.items()
    return transported(1-side, scaled(c, tensor(P[j], P[k])))


def check_lift():
    n = reverse = y_cases = neg = 0
    for swap, u, v in product(range(2), range(4), range(4)):
        a = edge(swap, u, v)
        assert dagger(a) == a and multiply(a, a) == tensor(ID, ID4)
        for side, p0, p1 in product(range(2), range(4), range(4)):
            m = transported(side, tensor(P[p0], P[p1]))
            result = multiply(multiply(a, m), dagger(a))
            other = virtual_image(side, swap, u, v, p0, p1)
            assert result == other
            reverse += side
            n += 1
            y_cases += (3 in (p0, p1))
            neg += (-1 in (x for row in result for x in row))
    # Ignoring adjoints on backward edges would make a wrong involution.
    assert multiply(ROT[3], ROT[3]) == scaled(-1, ID)
    return {"cases": n, "backward": reverse, "with_Y": y_cases,
            "with_negative_real_entry": neg, "inverse_negative_control": True,
            "engines": ["8 by 8 matrix conjugation", "two-sign transport and Walsh inversion"]}


def bell_check():
    # Qubits in order H0 V0 H1 V1. One pair is (1-s)I/4+s Phi+, s=7/8.
    # Matrix engine permutes wires in the joint state, applies local errors
    # on the reported qubits and discards the other two.
    pair = [[entry(a, b) + 14*int(a in (0, 3) and b in (0, 3))
             for b in range(4)] for a in range(4)]
    allpairs = tensor(pair, pair)
    n = hits = anticorrelated_y = 0
    for h, v in product(range(2), repeat=2):
        order = (h*2, v*2+1, (1-h)*2, (1-v)*2+1)
        source = []
        for i in range(16):
            source.append(sum(((i >> (3-a)) & 1) << (3-b) for a, b in enumerate(order)))
        m = [[allpairs[a][b] for b in source] for a in source]
        for a, b in product(range(4), repeat=2):
            op = tensor(tensor(ROT[a], ROT[b]), ID4)
            out = multiply(multiply(op, m), dagger(op))
            reduced = [[sum(out[4*i+k][4*j+k] for k in range(4))
                        for j in range(4)] for i in range(4)]
            # Separate engine predicts Pauli coefficients using the pair
            # labels and classical signs alone. Use all 16 components.
            for x, y in product(range(4), repeat=2):
                test = tensor(P[x], P[y])
                observed = sum(test[i][j]*reduced[j][i]
                               for i in range(4) for j in range(4))
                if x == y == 0:
                    typical = 32**2
                elif h == v and x == y:
                    cov = character(x, a)*character(y, b)
                    typical = 32**2*7//8 * cov * (-1 if x == 3 else 1)
                else:
                    typical = 0
                assert observed == typical
                anticorrelated_y += x == y == 3 and observed == -896
            n += 1
            hits += h == v
    return {"states": n, "same_source": hits, "components": 16*n,
            "negative_YY": anticorrelated_y, "visibility": "7/8",
            "engines": ["16 by 16 density matrix and partial trace",
                        "source match and classical signs for all Pauli components"]}


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    results = {"scope": "Two-site edge and two independent Bell pairs, no universal interpreter",
               "lift": check_lift(), "Bell": bell_check(), "agreed": True}
    Path("qubits.run.json").write_text(json.dumps(results, indent=2)+"\n", encoding="utf-8")
    print(json.dumps(results))
