"""All small periodic words with a vacancy.
python -I -B rings.py
"""
from collections import Counter
from itertools import product
from math import comb, gcd
from pathlib import Path
import json


def lift(word):
    """Engine L. Slide each run one place left through its preceding hole.
    Both non-holes and the B stream are individually labelled."""
    n = len(word)
    front = [None if c=="." else (c,i) for i,c in enumerate(word)]
    b = []
    k = 0
    for c in word:
        b.append([k] if c=="A" else [k,k+1])
        k += len(b[-1])
    original = front[:]
    counts = list(map(len,b))
    for turn in range(1,k+1):
        hole = front.index(None)
        moved = 0
        for j in range(hole+1,hole+n):
            i = j%n
            p = (i-1)%n
            if front[i] is not None:
                assert front[p] is None
                if front[i][0]=="A":
                    b[i].insert(0,b[p].pop())
                front[p],front[i] = front[i],front[p]
                moved += 1
        assert moved == n-word.count(".")
        # Independent prediction from the co-moving cut:
        # start two B ordinals earlier with each left shift.
        r = turn%n
        assert front == original[r:]+original[:r]
        lab = []
        for s in range(n):
            row = b[(s-r)%n]
            assert len(row)==counts[s]
            lab.extend(row)
        start = (-2*turn)%k
        assert lab == list(range(start,k))+list(range(start))
    shift = word.count("A")%n
    assert front == original[-shift:]+original[:-shift]
    target = []
    first = 0
    for m in counts:
        target.append(list(range(first,first+m)))
        first += m
    assert b == target[-shift:]+target[:-shift]
    orbit = set()
    site = 0
    while site not in orbit:
        orbit.add(site)
        site = (site+shift)%n
    return len(orbit), k


def census(n):
    """Engine O. Count translations as a subgroup of Z/n, directly by
    anchor count. At least one of the remaining positions must be a hole."""
    return Counter({}) + sum((Counter({n//gcd(a,n): comb(n,a)*(2**(n-a)-1)})
                              for a in range(n)), Counter())


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    out = {"scope":"All periodic occupancy strings through length 11 having at least one hole.",
           "engines":["individual labelled left slides","two-slot moving cut and cyclic subgroup counts"],
           "runs":[]}
    for n in range(1,12):
        counts = Counter()
        steps = 0
        for word in product(".AX",repeat=n):
            if "." not in word:
                continue
            orbit, cost = lift(word)
            counts[orbit] += 1
            steps += cost
        assert counts == census(n) and sum(counts.values()) == 3**n-2**n
        out["runs"].append({"n":n,"cases":sum(counts.values()),"rounds":steps,
                           "word_counts_by_orbit":dict(sorted(counts.items())),"agreement":True})
        print(n,sum(counts.values()),steps,flush=True)
    Path("rings.run.json").write_text(json.dumps(out,indent=2)+"\n",encoding="utf-8")


if __name__ == "__main__":
    main()
