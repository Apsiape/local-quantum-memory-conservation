"""Finite signed controller at an addressed anchor. python -I -B signs.py
Exact checks only.  The toy program replaces the universal interpreter.
"""
from collections import Counter,deque
from math import comb
from itertools import product
from pathlib import Path
from time import monotonic
import json


def gates():
    # Engine L implements literal local rewriting in BOTH directions.
    subst = {k:[] for k in "AHZ"}
    def add(lhs,rhs,x=0):
        assert len(lhs)==len(rhs)
        for a,b in ((lhs,rhs),(rhs,lhs)):
            who = next(i for i in "AHZ" if i in a)
            subst[who].append((a,b,x))
    add("Z.","HD")
    add("|tAD","..HD",0)
    add("|uAD","..HD",1)
    add("zA","wA")
    for r in "01":
        for root in "AH":
            add(root+r+".",r+root+"+")
            add(r+root+".",root+r+"-")
        # s looks right. m follows it on zero and loops on one.
        add("sA"+r+".D","ab"[int(r)]+r+"A>D")
        add("mA"+r+".D","az"[int(r)]+r+"A>D")
        for a,b in zip("ab","cd"):
            add(a+r+"A>D",b+"A"+r+".D")
        # Read one left bit on zero, two on one.
        add("c"+r+"A.D","gh"[int(r)]+"A"+r+"<D")
        add("d"+r+"A.D","eA"+r+"<D")
        add("e"+r+"A.<","ij"[int(r)]+"A"+r+"<<")
        for a,b in zip("ij","gh"):
            add(a+"A"+r+"<<",b+r+"A.<")
        for a,b in zip("gh","tu"):
            add(a+"A"+r+"<D",b+r+"A.D")
    return subst


GATES = gates()


def explore(n,stream,cut):
    first = (stream[:cut]+"HD"+stream[cut:]).ljust(n,".")
    work = deque([first])
    parity = {first:0}
    hist = Counter()

    def put(w,p):
        if w in parity:
            assert parity[w]==p, (w,parity[w],p)
        else:
            parity[w]=p
            work.append(w)

    while work:
        w = work.popleft()
        sign = parity[w]
        if "A" in w:
            root = "A"
            ctrl = w.replace(".","").replace("0","").replace("1","")[1]
        else:
            root = ctrl = "H" if "H" in w else "Z"
        hist[ctrl,sign] += 1
        for a,b,toggle in GATES[root]:
            if a in w:
                put(w.replace(a,b,1),sign^toggle)
        for k in range(n-1):
            a,b = w[k],w[k+1]
            if a==b:
                continue
            if a=="." or b=="." or (a in "01" and b not in "01AHZ") or (
                                      b in "01" and a not in "01AHZ"):
                put(w[:k]+b+a+w[k+2:],sign)
        if len(parity)>1200000:
            raise RuntimeError("component too large")
    assert len(parity)==sum(hist.values())
    assert ("z",0) not in hist and ("z",1) not in hist
    return hist


def describe(stream,b):
    # Engine O never looks at the local moves. Direct forward semantics.
    # Two physically present letters on the left, at least one on the right.
    left1,left2,right = int(stream[b-1]),int(stream[b-2]),int(stream[b])
    values = {"H":(0,0), "s":(0,left2 if right else left1),
              "a":(1,left1), "b":(1,left2), "c":(0,left1),
              "d":(0,left2), "e":(-1,left2), "g":(-1,0), "h":(-1,1),
              "i":(-2,0), "j":(-2,1), "t":(0,0), "u":(0,1)}
    if right == 0:
        values["m"] = (0,left1)
    return values


def formula(n,stream,b):
    # Every programmed state on a successful return has a known cut and
    # sign. Count possible incidental stacks by the walk they describe.
    # For each, intersperse the bits and holes independently.
    nr = len(stream)
    assert b>=2 and nr-b>=1 and n>=nr+6
    h = Counter()
    h["Z",0]=comb(n,nr+1)
    for q,(p,parity) in describe(stream,b).items():
        tape = 0 if q=="H" else 2
        post = abs(p)+1
        available = n-(nr+tape+post+1)
        ways = {b+p:1}
        for depth in range(available+1):
            advance = Counter()
            for pos,mult in ways.items():
                left = comb(tape+pos,pos)
                other = nr-pos
                right = comb(post+depth+other,other)
                placements = comb(n,available-depth)
                h[q,parity] += mult*left*right*placements
                if pos>0:
                    advance[pos-1] += mult
                if pos<nr:
                    advance[pos+1] += mult
            ways = advance
    return h


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    out = {"scope":"Finite signed one-cell branching reader. Home component.",
           "engines":["reversible local word graph", "static forward outputs and stack-walk counts"],
           "runs":[]}
    for n,nr in ((9,3),(10,4),(11,4),(12,4),(12,5)):
        start = monotonic()
        total = trials = loops = reverse = 0
        largest = 0
        for stream in map("".join,product("01",repeat=nr)):
            for b in range(2,nr):
                h = formula(n,stream,b)
                size = sum(h.values())
                if size>950000:
                    continue
                r = explore(n,stream,b)
                assert r==h, (n,stream,b,r,h)
                assert r["s",int(stream[b-2] if stream[b]=="1" else stream[b-1])]
                assert bool(r["m",0]+r["m",1])==(stream[b]=="0")
                loops += stream[b]=="1"
                reverse += int(bool(r["s",1]))
                largest = max(largest,size)
                total += size
                trials += 1
                if trials==1 or trials%16==0:
                    print(n,nr,trials,total,round(monotonic()-start,2),flush=True)
        if trials:
            assert reverse and loops
            out["runs"].append(dict(sites=n,reference_count=nr,components=trials,
                start_with_negative_multiplier=reverse,isolated_loop_cases=loops,
                reachable_states=total,largest_component=largest,agreed=True,
                seconds=round(monotonic()-start,2)))
            Path("signs.run.json").write_text(json.dumps(out,indent=2)+"\n",encoding="utf-8")


if __name__=="__main__":
    main()
