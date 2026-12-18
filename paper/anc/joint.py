"""Two live signed readers on the same ordered reference, including
all interleavings and all inverse branches. Run python -I -B joint.py.
The local rule shop and the independent forward table are in signs.py.
"""
from collections import Counter,deque
from itertools import product
from math import comb
from time import monotonic
from pathlib import Path
import json
import runpy

single = runpy.run_path("signs.py")
TABLE = single["GATES"]
ABS = single["describe"]
RULES = [(a,b,t) for v in TABLE.values() for a,b,t in v]
SKIP = str.maketrans("", "", ".01")
ROOT = "AHZ"
BOUND = 1400000


def physical(n,r,b):
    """Concrete graph, with a parity bit per anchor. Label by rank."""
    left,right = b
    w = (r[:left]+"ZZ"+r[left:] if left==right else
         r[:left]+"Z"+r[left:right]+"Z"+r[right:])
    w = w.ljust(n,".")
    seen = {w:0}
    queue = deque((w,))
    hist = Counter()

    def add(s,p):
        if s in seen:
            assert seen[s] == p, ("inconsistent sign",s,p,seen[s])
        else:
            seen[s]=p
            queue.append(s)

    while queue:
        w = queue.popleft()
        p = seen[w]
        core = w.translate(SKIP)
        q = tuple(core[i-1] if a=="A" else a for i,a in enumerate(core) if a in ROOT)
        assert len(q)==2 and not set(q).intersection("zw")
        hist[q[0],q[1],p] += 1
        for i in range(n-1):
            a,b0 = w[i],w[i+1]
            if a==b0:
                continue
            if a=="." or b0=="." or (a in "01" and b0 not in "01AHZ") or (
                                    b0 in "01" and a not in "01AHZ"):
                add(w[:i]+b0+a+w[i+2:],p)
        for x,y,t in RULES:
            j = w.find(x)
            while j>=0:
                # Each rule has exactly one root.
                bit = 1 if t and any(c in ROOT for c in w[:j]) else 0
                add(w[:j]+y+w[j+len(x):],p^(t<<bit))
                j = w.find(x,j+1)
        if len(seen)>BOUND:
            raise RuntimeError("large graph")
    return hist


def controller(r,b):
    # Build the abstract return graph without any substitution rules:
    # each live start has a declared output and a read itinerary.
    l1,l2,rr = int(r[b-1]),int(r[b-2]),int(r[b])
    vals = ABS(r,b)
    vals["Z"] = (0,0)
    adj = {a:set() for a in vals}
    paths = ["ZHt","ZHu","gt","hu","ig","jh",
             "de","bd","ac","s"+"ab"[rr],"c"+"gh"[l1],
             "e"+"ij"[l2]]
    if not rr:
        paths.append("ma")
    for path in paths:
        for s,t in zip(path,path[1:]):
            adj[s].add(t)
            adj[t].add(s)
    return vals,adj


def quotient(n,r,b):
    """Two stacks per station. Counts all placements by interval shuffle
    coefficients. Existence of references is expressed by inequalities on
    cuts, and there are no individually tracked physical sites."""
    nr = len(r)
    vals,adj = zip(*(controller(r,j) for j in b))
    start = (("Z",()),("Z",()))
    seen = {start}
    todo = [start]
    hist = Counter()

    def stats(s):
        pre,post,cuts,parity = [],[],[],0
        for slot,(q,c) in enumerate(s):
            p,v = vals[slot][q]
            pre.append(0 if q in "ZH" else 2)
            post.append((q!="Z")+len(c)+abs(p))
            cuts.append(b[slot]+p+sum(c))
            parity |= v << slot
        u,v = cuts
        vacant = n-nr-2-sum(pre)-sum(post)
        return (vacant,(u,v-u,nr-v),(pre[0],post[0]+pre[1],post[1]),parity)

    while todo:
        s = todo.pop()
        free,refs,letters,sign = stats(s)
        weight=comb(n,free)
        for a,r_count in zip(letters,refs):
            weight *= comb(a+r_count,r_count)
        hist[s[0][0],s[1][0],sign] += weight
        for k,(q,c) in enumerate(s):
            opts = []
            if q != "Z":
                if free:
                    opts.extend(((q,c+(-1,)),(q,c+(1,))))
                if c:
                    opts.append((q,c[:-1]))
            if not c:
                opts.extend((j,()) for j in adj[k][q])
            for step in opts:
                nxt=s[:k]+(step,)+s[k+1:]
                if nxt in seen:
                    continue
                slots,amounts,_,_ = stats(nxt)
                if slots>=0 and min(amounts)>=0:
                    seen.add(nxt)
                    todo.append(nxt)
    return hist


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    out = {"engines":["literal two-controller local rewrites",
                      "joint logical cut graph with analytic layout multiplicity"],
           "scope":"Small signed readers sharing one stream. Full connected components only. No numerical inference of infinite limits.",
           "runs":[]}
    for n,nr in ((10,3),(11,3),(11,4),(12,4),(12,5),(13,5),(13,6)):
        start = monotonic()
        choices = [(i,j) for i in range(2,nr) for j in range(i,nr)]
        # Cost depends only on letters referenced by the two short readers.
        patterns = list(map("".join,product("01",repeat=nr)))
        # Exhaust short cases, and on longer streams test all single-bit
        # inputs and complements, including both constant strings.
        if nr>=5:
            patterns=[p for p in patterns if min(p.count("0"),p.count("1"))<=1]
        jobs = [(b,r) for b in choices for r in patterns]
        tested = total = largest = skips = 0
        both = simultaneous_negative = 0
        for b,r in jobs:
            expected=quotient(n,r,b)
            cost=sum(expected.values())
            if cost>1100000:
                skips += 1
                continue
            actual=physical(n,r,b)
            assert actual==expected,(n,r,b,actual-expected,expected-actual)
            both += int(any(x=="s" and y=="s" for x,y,v in expected))
            simultaneous_negative += int(any(v==3 for x,y,v in expected))
            tested += 1
            total += cost
            largest=max(largest,cost)
            if tested==1 or tested%16==0:
                print(n,nr,tested,total,round(monotonic()-start,2),flush=True)
        out["runs"].append(dict(sites=n,reference_count=nr,components=tested,large_skips=skips,
                               visited=total,largest=largest,two_start_components=both,
                               both_negative_possible=simultaneous_negative,
                               agreement=(True if tested else None),
                               seconds=round(monotonic()-start,2)))
        Path("joint.run.json").write_text(json.dumps(out,indent=2)+"\n",encoding="utf-8")
        print("done",n,nr,tested,skips,flush=True)


if __name__=="__main__":
    main()
