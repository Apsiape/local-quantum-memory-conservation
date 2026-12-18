"""Check the relative shifts and density normalization for the chain.
Run python -I -B line_sums.py. Only the Python standard library is used.

Both finite toy layers use ordered data. B also admits 0- <-> -0,
which C excludes. The test concerns the Hilbert-space identity, not a
claim that the finite toy is the infinite hard chain. Each marked basis
element is a Pauli at one active slot conditional on a classical word.
"""
from array import array
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import prod
from pathlib import Path
from time import monotonic
import json


def neighbours(word, pos, slot, extended):
    """Engine 1. Local two-cell slot transport, cyclic indexing."""
    n = len(word)
    for i in range(n):
        j = (i+1) % n
        a, b = word[i], word[j]
        if a == b == 1:
            left, right = 2, 0
        elif (a, b) == (2, 0):
            left, right = 1, 1
        elif (a, b) in ((1, 2), (2, 1)) or (extended and (a, b) in ((1, 0), (0, 1))):
            left, right = b, a
        else:
            continue
        out = list(word)
        out[i], out[j] = left, right
        p, s = pos, slot
        if pos in (i, j):
            wire = [(i, k) for k in range(a)] + [(j, k) for k in range(b)]
            new = [(i, k) for k in range(left)] + [(j, k) for k in range(right)]
            p, s = new[wire.index((pos, slot))]
        yield tuple(out), p, s


def rank_projection(n, extended, mult):
    """Engine 2. A straightened cyclic data stream. Only a crossing of
    the cut can rotate the rank of a qubit; union all ranks by offsets.
    Distinct layouts are weighted by their microscopic multiplicities.
    """
    parent = {}
    lists = {}
    weights = {}
    for w in product(range(3), repeat=n):
        lists[w] = [(w, i, s) for i in range(n) for s in range(w[i])]
        weights[w] = prod(mult[j] for j in w)
        for v in lists[w]:
            parent[v] = v

    def root(v):
        while parent[v] != v:
            parent[v] = parent[parent[v]]
            v = parent[v]
        return v

    rules = [((2, 0), (1, 1)), ((1, 2), (2, 1))]
    if extended:
        rules.append(((0, 1), (1, 0)))
    for w, ranks in lists.items():
        for i in range(n):
            rotated = w[i:]+w[:i]
            for source, dest in rules:
                if rotated[:2] != source:
                    continue
                after = dest + rotated[2:]
                y = after[-i:]+after[:-i]
                delta = y[0]-w[0] if i == n-1 else 0
                assert len(ranks) == len(lists[y])
                for k, v in enumerate(ranks):
                    p = root(v)
                    other = root(lists[y][(k+delta) % len(ranks)])
                    if p != other:
                        parent[p] = other
    mass = defaultdict(int)
    signal = defaultdict(lambda: [0]*n)
    for w, i, s in parent:
        rep = root((w, i, s))
        mass[rep] += weights[w]
        if w[i] == 1:
            signal[rep][i] += weights[w]
    table = {v: (mass[root(v)], signal[root(v)]) for v in parent}
    kernel = [sum((Fraction(signal[r][0]*signal[r][i], mass[r]*sum(mult)**n)
                   for r in mass), Fraction(0)) for i in range(n)]
    return table, kernel


def compare(n):
    bmult, cmult = (4, 11, 1), (8, 55, 1)
    bproj, bk = rank_projection(n, True, bmult)
    cproj, ck = rank_projection(n, False, cmult)
    b = [(w, i, s) for w in product(range(3), repeat=n) for i in range(n) for s in range(w[i])]
    c = [(w, 0, s) for w in product(range(3), repeat=n) for s in range(w[0])]
    ib, ic = ({x: i for i, x in enumerate(layer)} for layer in (b, c))
    nb, nc = len(b), len(c)
    assert nb == n*nc and nc == 3**n
    # Rotate both marks so that the C mark stays at site 0.
    rot = [[ib[w[k:]+w[:k], (i-k) % n, s] for w, i, s in b] for k in range(n)]
    adj_b = [[ib[v] for v in neighbours(*u, True)] for u in b]
    adj_c = [[(ic[w[k:]+w[:k], 0, s], rot[k]) for w, k, s in neighbours(*u, False)] for u in c]
    mb = [prod(bmult[j] for j in w) for w, _, _ in b]
    mc = [prod(cmult[j] for j in w) for w, _, _ in c]
    sb = [int(i == 0 and w[i] == 1) for w, i, _ in b]
    sc = [int(w[0] == 1) for w, _, _ in c]
    predicted_b = [bproj[w] for w in b]
    predicted_c = [cproj[w] for w in c]
    visited = bytearray(nb*nc)
    components = maximum = vertices = 0
    coeff = Counter()
    for seed in range(nb*nc):
        if visited[seed]:
            continue
        visited[seed] = 1
        queue = array("I", [seed])
        total = hit = 0
        for node in queue:
            bi, ci = divmod(node, nc)
            weight = mb[bi]*mc[ci]
            total += weight
            if sb[bi] and sc[ci]:
                hit += weight
            for x in adj_b[bi]:
                key = x*nc+ci
                if not visited[key]:
                    visited[key] = 1
                    queue.append(key)
            for y, relabel in adj_c[ci]:
                key = relabel[bi]*nc+y
                if not visited[key]:
                    visited[key] = 1
                    queue.append(key)
        # Compare every individual value, not only its squared norm.
        for node in queue:
            bi, ci = divmod(node, nc)
            dm, h = predicted_b[bi]
            dn, g = predicted_c[ci]
            num = sum(h[j]*g[j] for j in range(n))
            assert hit*dm*dn == total*num
        if hit:
            coeff[total] += hit*hit
        maximum = max(maximum, len(queue))
        vertices += len(queue)
        components += 1
    assert vertices == n*9**n
    joint = sum((Fraction(v, k) for k, v in coeff.items()), Fraction(0)) / (sum(bmult)*sum(cmult))**n
    product_sum = sum(x*y for x, y in zip(bk, ck))
    assert joint == product_sum
    return {"sites": n, "marked_orbits": vertices, "components": components,
            "largest_component": maximum, "matched_squared_norm": str(joint),
            "all_coefficients_checked": True}


def ballistic():
    # Actual label arrays on open intervals versus solving the two
    # displacement equations. The initial identical label is an input pair.
    comparisons = 0
    for u, v in product((-3, -1, 1, 3), repeat=2):
        sites = list(range(-90, 91))
        h = sites.copy()
        c = sites.copy()
        for t in range(1, 26):
            for speed, tape in ((u, h), (v, c)):
                if speed > 0:
                    tape[:] = [None]*speed + tape[:-speed]
                else:
                    tape[:] = tape[-speed:] + [None]*(-speed)
            assert (h[90] == c[90]) == (t*(u-v) == 0)
            comparisons += 1
    return {"engines": ["open lists of input labels", "relative displacement equation"],
            "cases": comparisons, "same_velocity_persists": True, "opposite_velocity_lost": True}


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    result = {"scope": "Finite cyclic move projections for two toy ordered-slot layers",
              "engines": ["joint marked graph modulo spatial translations",
                          "separate rank graphs and convolution over offsets"],
              "runs": [], "ballistic": ballistic(), "complete": False}
    start = monotonic()
    for n in range(2, 8):
        row = compare(n)
        row["elapsed_s"] = round(monotonic()-start, 3)
        result["runs"].append(row)
        result["complete"] = n == 7
        Path("line_sums.run.json").write_text(json.dumps(result, indent=2)+"\n", encoding="utf-8")
        print(n, row["marked_orbits"], row["elapsed_s"], flush=True)
