"""Check finite parts of the periodic background construction.
Run python -I -B periodic.py. Two engines for each calculation.
"""
from pathlib import Path
from collections import Counter
from fractions import Fraction as F
from math import comb
from itertools import product
import json


def verify_masks():
    # Engine 1. Assign exchangeable weights by count, then enumerate
    # actual binary words and add the weights on every prefix. For each
    # count, use a common integer denominator to avoid many fractions.
    # Engine 2. Independent Bernoulli prefix law, and the exact discrepancy
    # on k+1 successes by factorial moments.
    cases = []
    for a, b, k, n in [(1, 2, 2, 6), (1, 2, 9, 15), (3, 8, 7, 16),
                       (1, 4, 4, 15), (1, 8, 2, 21), (1, 3, 6, 16)]:
        weights = []
        for j in range(n+1):
            independent = comb(n, j)*a**j*(b-a)**(n-j)
            corrected = independent - (-1)**j*comb(k+1, j)*(b-a)**n
            weights.append(F(corrected, comb(n, j)*b**n))
        assert min(weights) >= 0 and weights[0] == 0
        counts = [Counter() for _ in range(2**(k+1))]
        for mask in range(1 << n):
            counts[mask % len(counts)][mask.bit_count()] += 1
        probs = [sum((weights[j]*m for j, m in hist.items()), F(0)) for hist in counts]
        assert sum(probs) == 1
        p = F(a, b)
        for pattern in range(1 << k):
            r = pattern.bit_count()
            assert probs[pattern]+probs[pattern+(1 << k)] == p**r*(1-p)**(k-r)
        defect = probs[-1] - p**(k+1)
        assert defect == (-1)**k*(1-p)**n/comb(n, k+1) and defect != 0
        cases.append({"p": str(p), "k": k, "n": n, "words": 2**n,
                      "k_prefixes": 2**k, "first_excess_all_ones": str(defect)})
    return {"engines": ["weighted individual words", "iid probabilities and finite differences"],
            "cases": cases}


def move(board, a, b):
    # A cell is [unique content or None, list of B labels]. Content is
    # (initial position, anchor bit). Do not carry the B list with it.
    assert board[a][0] is None and board[b][0] is not None
    stream = board[a][1] + board[b][1]
    token = board[b][0]
    board[a] = [token, stream[:-2]]
    board[b] = [None, stream[-2:]]
    return token[1]


def slide_round(board):
    n = len(board)
    cuts = [i for i in range(n) if board[i][0] is None]
    moved = 0
    for c in cuts:
        u = c
        while (u+1) % n not in cuts:
            v = (u+1) % n
            moved += move(board, u, v)
            u = v
    return moved


def predicted(initial, offset, stream_length):
    # Engine 2. Rigid motion of non-vacancies and cyclic re-indexing
    # in the moving frame, with no individual swaps.
    n = len(initial)
    ans = [None]*n
    ordinal = -2*offset
    for i, (value, _) in enumerate(initial):
        size = 1 if value is not None and value[1] else 2
        ans[(i-offset) % n] = [value, [(ordinal+t) % stream_length for t in range(size)]]
        ordinal += size
    return ans


def winding():
    rows = []
    for n in range(2, 10):
        cases = rounds = crossings = 0
        for w in product(range(3), repeat=n):
            if 0 not in w or 2 not in w:
                continue
            start = []
            pos = 0
            for i, kind in enumerate(w):
                token = (i, int(kind == 2)) if kind else None
                end = pos + (1 if kind == 2 else 2)
                start.append([token, list(range(pos, end))])
                pos = end
            a = w.count(2)
            length = 2*n-a
            assert pos == length
            board = start.copy()
            # Compare every intermediate layout through one B period.
            # Then complete a full lifted loop and test restored labels.
            for t in range(1, n*length+1):
                moved = slide_round(board)
                assert moved == a
                if t <= length or t % length == 0:
                    assert board == predicted(start, t, length)
                rounds += 1
                crossings += moved
            assert board == start
            cases += 1
        assert cases == 3**n-2*2**n+1
        rows.append({"period": n, "configurations": cases, "rounds": rounds,
                     "tag_steps": crossings})
    return {"engines": ["literal swaps with individually re-partitioned lists",
                        "co-moving B ordinals, rigid non-vacancy displacement"], "sizes": rows}


def lift():
    # A small tagged cycle with nearest-neighbor swaps on a 3-ring,
    # two vacancies and one tag. Four equal choices, one empty and
    # three possible bonds. Engine 1 accumulates lifted histories.
    # Engine 2 counts unrestricted walks by Laurent polynomial coefficients.
    # The single tag moves left or right once each, stays twice.
    counts = {0: 1}
    checks = []
    for t in range(1, 181):
        nxt = Counter()
        for x, w in counts.items():
            for bond in (-1, 0, 1, 2):
                d = 0
                if bond >= 0:
                    if x % 3 == bond:
                        d = 1
                    elif x % 3 == (bond+1) % 3:
                        d = -1
                nxt[x+d] += w
        assert all(nxt[x] == comb(2*t, t+x) for x in range(-t, t+1))
        assert sum(nxt.values()) == 4**t
        wrap = sum(v for x, v in nxt.items() if x % 3 == 0)
        assert 3*wrap == 4**t + 2
        counts = nxt
        if t in (1, 3, 10, 30, 90, 180):
            checks.append({"time": t, "exact_return": str(F(nxt[0], 4**t)),
                           "modulo_return": str(F(wrap, 4**t))})
    return {"engines": ["lifted bond history recursion",
                        "unrestricted binomial walk and roots of unity"],
            "times": 180, "sample": checks}


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    r = {"scope": "Finite exchangeable rows, labelled winding and an illustrative random walk",
         "masks": verify_masks(), "winding": winding(), "lift": lift(), "agree": True}
    Path("periodic.run.json").write_text(json.dumps(r, indent=2)+"\n", encoding="utf-8")
    print("ok", r["winding"]["sizes"][-1])
