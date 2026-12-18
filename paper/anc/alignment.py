"""Exhaust all pairs of open-chain A positions.  Run python -I -B alignment.py.
The projection of any allowed history on A-occupancies uses just these slides.
A B token is labelled by its initial global ordinal.  No simulation of probabilities.
"""
import json
from collections import Counter
from math import comb
from time import monotonic
from pathlib import Path


def local_slides(n):
    """Engine L. Start each source afresh. Slide individual labelled tokens,
    branching over actual legal moves and undoing them after each visit."""
    hist = Counter()
    pairs = 0
    for source in range(1 << n):
        a = [i if (source >> i) & 1 else -1 for i in range(n)]
        b = []
        before = [0]
        for x in a:
            row = list(range(before[-1], before[-1] + (2 if x < 0 else 1)))
            b.append(row)
            before.append(row[-1] + 1)
        k = source.bit_count()

        def right(i):
            assert a[i] >= 0 and a[i+1] < 0
            a[i], a[i+1] = -1, a[i]
            b[i].append(b[i+1].pop(0))

        def left(j):
            assert a[j] >= 0 and a[j-1] < 0
            a[j-1], a[j] = a[j], -1
            b[j].insert(0, b[j-1].pop())

        def observe():
            nonlocal pairs
            pairs += 1
            for j, i in enumerate(a):
                if i < 0:
                    continue
                if j > i:
                    m = 0
                    for pos in range(i, j):
                        if a[pos] >= 0:
                            assert a[pos] < i
                            m += 1
                    # B stream begins m letters beyond the cut.
                    assert b[i][0] == before[i] + m
                    assert b[j-1][-1] == before[i] + 2 * (j-i) - 1
                elif j < i:
                    m = 0
                    for pos in range(j+1, i+1):
                        if a[pos] >= 0:
                            assert a[pos] > i
                            m += 1
                    assert b[i][-1] == before[i+1] - 1 - m
                    assert b[j+1][0] == before[i+1] - 2 * (i-j)
                else:
                    m = 0
                hist[j-i, m] += 1

        # Compact toward the left, preserving each order.
        for j in range(n):
            if a[j] >= 0:
                pos = j
                while pos and a[pos-1] == -1:
                    left(pos)
                    pos -= 1

        def walk(i, stop):
            if i < 0:
                observe()
                return
            walk(i-1, i)
            for j in range(i+1, stop):
                right(j-1)
                walk(i-1, j)
            for j in range(stop-1, i, -1):
                left(j)
        walk(k-1, n)
    return pairs, hist


def formula(n):
    """Engine C. Count by rank of a tagged letter, without moving any token."""
    total = 0
    hist = Counter()
    for k in range(n+1):
        total += comb(n,k) ** 2
        for i in range(n):
            for r in range(k):
                init = comb(i,r) * comb(n-i-1,k-r-1)
                if not init:
                    continue
                for j in range(i,n):
                    d = j-i
                    right_part = comb(n-1-j,k-r-1)
                    for m in range(min(d,r)+1):
                        ways = init * comb(i,r-m) * comb(d,m) * right_part
                        if ways:
                            hist[d,m] += ways
                            if d:
                                hist[-d,m] += ways
    return total, hist


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    out = {"scope":"Finite open chains. Exact tag offsets and two streams. No infinite-time inference.",
           "engines":["individual slides of labelled tokens", "rank and binomial counts"], "sizes":[]}
    for n in range(1, 15):
        start = monotonic()
        count, measured = local_slides(n)
        alt, correct = formula(n)
        assert count == alt == comb(2*n,n)
        assert measured == correct
        assert sum(measured.values()) * 2 == n * count
        row = {"length": n, "source_target_pairs":count, "tagged_cases":sum(measured.values()),
               "nonempty_bins":len(measured), "agreement":True,
               "elapsed_s":round(monotonic()-start,3)}
        if n == 14:
            row["histogram_d_m_count"] = [[d,m,c] for (d,m),c in sorted(measured.items())]
        out["sizes"].append(row)
        print(n, count, row["elapsed_s"], flush=True)
        Path("alignment.run.json").write_text(json.dumps(out, indent=2)+"\n",encoding="utf-8")


if __name__ == "__main__":
    main()
