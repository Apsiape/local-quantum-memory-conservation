"""Two-layer crossing and density-space checks. Run python -I -B crossings.py.
Four cells, two signal qubits per cell. Use real Pauli words X^x Z^z,
so transpose introduces the sign on XZ. Exact integer arithmetic.
"""
from itertools import product
from collections import defaultdict, Counter
from pathlib import Path
import json


def basis_action(bits, choices):
    # Engine A. Signed computational basis gates on all eight qubits.
    # Low nibble = H, high = V. Rows read left to right, columns down.
    a, b, c, d, e, f, g, h = [(bits >> i) & 1 for i in range(8)]
    sign = 0
    if choices & 1:       # control a, target b, phase Z_a
        sign ^= a
        b ^= a
    if choices & 2:       # swap c,d with CZ
        sign ^= c*d
        c, d = d, c
    if choices & 4:       # control g, target e, additional X_e
        e ^= g ^ 1
    if choices & 8:       # CZ on f,h with Z_h
        sign ^= (1-f)*h
    return sum(x << i for i, x in enumerate([a, b, c, d, e, f, g, h])), 1-2*sign


def whole_state():
    # Each pair has visibility 3/4, denominator 16. Form the literal
    # 256 by 256 density then average over 16 choices of commuting
    # involutions on disjoint lines. Omit common denominator.
    density = [[0]*256 for _ in range(256)]
    permutations = [[basis_action(j, choices) for j in range(256)] for choices in range(16)]
    for i, j in product(range(256), repeat=2):
        v = 1
        for k in range(4):
            u = (i >> k) & 17
            w = (j >> k) & 17
            v *= int(u == w) + 6*int(u in (0, 17) and w in (0, 17))
        if v:
            for perm in permutations:
                r, sr = perm[i]
                c, sc = perm[j]
                density[r][c] += sr*sc*v
    assert sum(density[i][i] for i in range(256)) == 16**5
    # For each bit-flip mask, the diagonal signs give a Walsh transform.
    table = {}
    for x in range(256):
        vec = [density[j][j ^ x] for j in range(256)]
        step = 1
        while step < 256:
            for pos in range(0, 256, 2*step):
                for i in range(pos, pos+step):
                    a, b = vec[i], vec[i+step]
                    vec[i], vec[i+step] = a+b, a-b
            step *= 2
        for z, value in enumerate(vec):
            table[x, z] = value
    return table


def conjugate(word, direction, choices):
    # Engine B. Propagate a four-site Pauli test using symplectic
    # coordinate updates, no state or computational basis simulation.
    x, z = word
    sign = 1
    if direction == "H":
        if choices & 1:
            if x & 1:
                sign = -sign
                x ^= 2
            if z & 2:
                z ^= 1
        if choices & 2:
            if (x & 12) == 12:
                sign = -sign
            if x & 4:
                z ^= 8
            if x & 8:
                z ^= 4
            if (x & 12) in (4, 8):
                x ^= 12
            if (z & 12) in (4, 8):
                z ^= 12
    else:
        if choices & 1:
            if z & 1:
                sign = -sign
                z ^= 4
            if x & 4:
                x ^= 1
        if choices & 2:
            if (x & 10) == 8:
                sign = -sign
            if x & 2:
                z ^= 8
            if x & 8:
                z ^= 2
    return (x, z), sign


def projected(word, direction):
    coeff = Counter()
    for m in range(4):
        w, s = conjugate(word, direction, m)
        coeff[w] += s
    return coeff


def active(w, direction):
    support = w[0] | w[1]
    masks = (3, 12) if direction == "H" else (5, 10)
    return sum(a for a in masks if a & support)


def check_state():
    whole = whole_state()
    # Regression. Both tests are XZ on the first cell. Multiplying
    # each by i gives Y and reverses this measured sign.
    assert whole[17, 17] == 196608
    words = list(product(range(16), repeat=2))
    rows = {w: projected(w, "H") for w in words}
    cols = {w: projected(w, "V") for w in words}
    nonzero = checked = negative = 0
    for a, b in product(words, repeat=2):
        box = active(a, "H") & active(b, "V")
        total = 0
        for w in rows[a].keys() & cols[b].keys():
            s = w[0] | w[1]
            # A contribution outside the intersection is an error.
            assert not s & ~box
            k = s.bit_count()
            # Here tests use the REAL basis X^x Z^z. Tr(W^T W)/d is
            # +1 also for W=XZ. Only Hermitian Y=iXZ has the minus
            # Bell-pair correlation. The transpose and W^2 signs cancel.
            total += rows[a][w]*cols[b][w]*3**k * 4**(4-k)
        # Relative denominator for the untouched tensor factors.
        observed = whole[a[0]+16*b[0], a[1]+16*b[1]]
        assert total*256 == observed, (a, b, total, observed)
        checked += 1
        nonzero += bool(observed)
        negative += observed < 0
    return {"tests": checked, "nonzero": nonzero, "negative": negative,
            "engines": ["whole 8-qubit density plus Walsh transform",
                        "separate Pauli projections restricted to crossings"]}


def shift(word, dx, dy):
    return tuple((layer, x+dx, y+dy, p) for layer, x, y, p in word)


def check_anchoring():
    # Nonperiodic patch translated on Z^2. Test a signed vector with
    # components across all sets of occupied H rows and V columns.
    # Compare a direct sum of shifted inner products (nine shifts)
    # with grouping by bottommost H row and leftmost V column.
    table = {}
    groups = defaultdict(int)
    anchored = set()
    for i, j in product(range(1, 256), repeat=2):
        word = tuple((layer, k % 2, k//2, (w >> (2*k)) & 3)
                     for layer, w in enumerate((i, j)) for k in range(4)
                     if w & (3 << (2*k)))
        value = 1+(i % 7) if j % 2 else -(1+j % 5)
        table[word] = value
        r = tuple(sorted({y for l, x, y, _ in word if l == 0}))
        c = tuple(sorted({x for l, x, y, _ in word if l == 1}))
        key = tuple((l, x-c[0], y-r[0], p) for l, x, y, p in word)
        assert (r, c, key) not in anchored
        anchored.add((r, c, key))
        groups[key] += value
    norm = 0
    for w, v in table.items():
        for dx, dy in product((-1, 0, 1), repeat=2):
            norm += v*table.get(shift(w, dx, dy), 0)
    assert norm == sum(v*v for v in groups.values())
    # Missing one anchor really fails. These sites are orthogonal at
    # trace and in the same H-row sector, but identical as densities.
    a = ((0, 0, 0, 1),)
    b = ((0, 1, 0, 1),)
    assert a != b and shift(a, 1, 0) == b
    return {"two_layer_words": len(table), "inequivalent_translates": len(groups),
            "squared_norm": norm, "one_layer_negative_control": True,
            "engines": ["direct sum over spatial shifts", "canonical mixed row and column labels"]}


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    result = {"scope": "A finite crossed twirl and an open two-by-two patch. No infinite time extrapolation.",
              "state": check_state(), "anchoring": check_anchoring(), "agree": True}
    Path("crossings.run.json").write_text(json.dumps(result, indent=2)+"\n", encoding="utf-8")
    print(result)
