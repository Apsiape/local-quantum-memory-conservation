"""Full interleavings of two signed controllers with enough working space.
Run python -I -B overlap.py. Only vacancies are factored out of Engine H.
The other engine is the joint cut/stack model in joint.py.
"""
from collections import Counter,deque
from itertools import product
from math import comb
from pathlib import Path
from time import monotonic
import json
import runpy

other = runpy.run_path("joint.py")
logical = other["quotient"]
edges = [(a.replace(".",""),b.replace(".",""),s)
         for a,b,s in other["RULES"]]
skip_r = str.maketrans("", "", "01")
roots = frozenset("AHZ")


def nonholes(n,stream,cuts):
    """Engine H. No cut variables or reference-ordinal arithmetic.
    Explore strings with holes removed. Each literal rule needs exactly
    the space of the larger word. Vacancies can be slid to the pattern.
    Every placement of the unused holes represents a separate concrete word."""
    l,r = cuts
    initial = stream[:l]+"Z"+stream[l:r]+"Z"+stream[r:]
    seen = {initial:0}
    queue = deque([initial])
    histogram = Counter()
    placements = [comb(n,k) for k in range(n+1)]
    while queue:
        w = queue.popleft()
        value = seen[w]
        key = w.translate(skip_r)
        flags = [key[i-1] if c=="A" else c for i,c in enumerate(key) if c in roots]
        assert len(flags)==2 and "w" not in flags and "z" not in flags
        histogram[flags[0],flags[1],value] += placements[len(w)]
        if len(seen)>2000000:
            raise RuntimeError("component too large")
        for i,c in enumerate(w):
            if c in "01":
                for j in (i-1,i+1):
                    if 0<=j<len(w) and w[j] not in "01AHZ":
                        v = list(w)
                        v[i],v[j] = v[j],v[i]
                        adj = "".join(v)
                        if adj in seen:
                            assert seen[adj]==value
                        else:
                            seen[adj]=value
                            queue.append(adj)
        for old,new,flip in edges:
            if len(w)+len(new)-len(old)>n:
                continue
            at = w.find(old)
            while at>=0:
                adj = w[:at]+new+w[at+len(old):]
                par = value
                if flip:
                    par ^= 2 if not roots.isdisjoint(w[:at]) else 1
                if adj in seen:
                    assert seen[adj]==par
                else:
                    seen[adj]=par
                    queue.append(adj)
                at = w.find(old,at+1)
    return histogram,len(seen)


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    out = {"scope":"Finite two-reader toy, all four-letter reference streams. Full interleavings after eliminating free vacancy slides.",
           "engines":["literal non-hole word graph with individual R swaps",
                      "abstract signed cut and shuffled placement counts"],
           "runs":[]}
    for n in (14,15,16):
        start = monotonic()
        sum_abstract = sum_literal = both = largest = tests = 0
        parity_cases = Counter()
        for b in ((2,2),(2,3),(3,3)):
            for stream in map("".join,product("01",repeat=4)):
                expected = logical(n,stream,b)
                h,visited = nonholes(n,stream,b)
                assert h==expected,(n,b,stream,h-expected,expected-h)
                # On a joint start both signs are computed directly by
                # the neighbouring right and left bits at the two cuts.
                ptarget = sum(int(stream[k-1-int(stream[k])])<<j for j,k in enumerate(b))
                possible = [z for c,d,z in h if c=="s" and d=="s"]
                if possible:
                    assert possible==[ptarget]
                    both += 1
                    parity_cases[ptarget] += 1
                sum_literal += visited
                sum_abstract += sum(h.values())
                largest = max(largest,visited)
                tests += 1
                if tests==1 or tests%8==0:
                    print(n,tests,both,sum_literal,largest,round(monotonic()-start,2),flush=True)
        assert both
        out["runs"].append({"sites":n,"components":tests,"simultaneous_starts":both,
                            "joint_parities":dict(parity_cases),
                            "explicit_nonhole_visits":sum_literal,
                            "weighted_states":sum_abstract,"largest_explicit_graph":largest,
                            "agreement":True, "elapsed_s":round(monotonic()-start,2)})
        Path("overlap.run.json").write_text(json.dumps(out,indent=2)+"\n",encoding="utf-8")


if __name__=="__main__":
    main()
