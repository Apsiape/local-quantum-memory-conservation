"""Finite components of the two stacks in isolation.
    python -I -B addresses.py
a = anchor, d = delimiter, r = reference letter, . = hole.
+,- record incidental motion and >,< record programmed motion.
The control head is left free to request either direction for this test.
"""
from collections import Counter, deque
import json
from math import comb
from pathlib import Path
import re
from time import monotonic


def make_rules():
    rules = []
    # A moving right in the stream adds a positive credit.
    for x,y in (("ar.","ra+"),("ra.","ar-")):
        rules.extend(((x,y,0),(y,x,0)))
    for top in ">d":
        rules.extend((("ar."+top,"ra>"+top,1),("ra>"+top,"ar."+top,-1)))
    for top in "<d":
        rules.extend((("ra."+top,"ar<"+top,-1),("ar<"+top,"ra."+top,1)))
    return rules


def raw(n, nr, origin):
    """Engine S. Explore concrete strings under literal substring rewrites."""
    w = ""
    at = 0
    for idx in origin:
        w += "r"*(idx-at)+"ad"
        at = idx
    w += "r"*(nr-at)
    start = w.ljust(n,".")
    if len(start) != n:
        raise ValueError("too few sites")
    rules = make_rules()
    seen = {start}
    queue = deque([start])
    data = Counter()
    reads = Counter()
    full = re.compile(r"a([+-]*)(>*|<*)d")
    active = [0]*len(origin)
    while queue:
        word = queue.popleft()
        s = word.replace(".","").replace("r","")
        parts = list(full.finditer(s))
        assert len(parts) == len(origin) and "".join(x[0] for x in parts) == s
        data[word.count(".")] += 1
        pos = -1
        for k, g in enumerate(parts):
            pos = word.index("a",pos+1)
            c,p = g.groups()
            active[k] = len(p) if p.startswith(">") else -len(p)
            assert word.count("r",0,pos)-c.count("+")+c.count("-")-active[k] == origin[k]
        if len(seen) > 1800000:
            raise RuntimeError("component exceeds test memory budget")
        for i in range(n-1):
            a,b = word[i],word[i+1]
            if a != b and ("." in (a,b) or ("r" in (a,b) and "a" not in (a,b))):
                v = word[:i]+b+a+word[i+2:]
                if v not in seen:
                    seen.add(v)
                    queue.append(v)
            if (a,b) not in (("a","r"),("r","a")):
                continue
            for old,new,direction in rules:
                if word.startswith(old,i):
                    v = word[:i]+new+word[i+len(old):]
                    if direction:
                        k = word.count("a",0,i)
                        ordinal = word.count("r",0,i)
                        assert ordinal == origin[k]+active[k]-(direction < 0)
                        reads[k, direction, ordinal] += 1
                    if v not in seen:
                        seen.add(v)
                        queue.append(v)
    assert len(seen) == sum(data.values())
    return data, reads


def stack_graph(n,nr,origin):
    """Engine Q. BFS on abstract stacks, with no physical sites or substring
    rules. The segment before each anchor ends at that cut of the R stream.
    Slots for all shuffles are counted by binomial coefficients."""
    count = len(origin)
    empty = tuple(((),0) for _ in origin)
    stack = [empty]
    seen = {empty}
    data = Counter()
    reads = Counter()
    while stack:
        v = stack.pop()
        heads = [origin[k]+sum(c)+p for k,(c,p) in enumerate(v)]
        cuts = [0]+heads+[nr]
        rs = [j-i for i,j in zip(cuts,cuts[1:])]
        lengths = [0]+[1+len(c)+abs(p) for c,p in v]
        holes = n-count-sum(lengths)-nr
        shuffles = [comb(r+l,r) for r,l in zip(rs,lengths)]
        ways = 1
        for mult in shuffles:
            ways *= mult
        data[holes] += ways * comb(n,holes)
        for k,(c,p) in enumerate(v):
            for d in (1,-1):
                if not rs[k + (d>0)]:
                    continue
                opts = []
                if holes:
                    opts.append(((d,)+c,p))
                if c and c[0] == -d:
                    opts.append((c[1:],p))
                if not c:
                    push = p*d >= 0
                    if not push or holes:
                        opts.append((c,p+d))
                        # Prescribe R on the required side of A. Freeze
                        # one right symbol for push and two for pop.
                        fixed = 1 if push else 2
                        l0,l1 = lengths[k],lengths[k+1]-fixed
                        r0,r1 = rs[k]-(d<0),rs[k+1]-(d>0)
                        other = ways//(shuffles[k]*shuffles[k+1])
                        w = other * comb(l0+r0,r0)*comb(l1+r1,r1)
                        # Contract each four-site read block to ONE slot.
                        w *= comb(n-3,holes-int(push))
                        reads[k,d,heads[k]-(d<0)] += w
                for item in opts:
                    adj = v[:k]+(item,)+v[k+1:]
                    if adj not in seen:
                        seen.add(adj)
                        stack.append(adj)
    return data,reads


def guard_regression():
    # Dropping the guard on a programmed push allows a plus above a minus.
    # Start just before r, one programmed step to the left of the origin.
    source = "ar.<d"
    wrong = source.replace("ar.", "ra>", 1)
    right = source.replace("ar<d", "ra.d", 1)  # applicable only after moving the hole
    assert right == source
    assert wrong == "ra><d"
    # Engine S. Enumerate ALL literal directed reads here, before and after
    # the free slide placing the minus against the anchor.
    slide = "ar<d."
    before = [source.replace(a,b) for a,b,step in make_rules() if step and a in source]
    after = [slide.replace(a,b) for a,b,step in make_rules() if step and a in slide]
    assert not before and after == ["ra.d."]
    # Engine Q. Origin at ordinal 1, no incidental credit, active offset -1.
    # One right read returns to zero. Only the empty reduced stack encodes zero.
    from_cut = 1 - 1
    new_p = from_cut+1-1
    expected = (">"*new_p if new_p>=0 else "<"*(-new_p))
    suffix = lambda w:w.replace(".","").replace("r","").split("a")[1][:-1]
    assert suffix(wrong) != expected == suffix(after[0])
    return {"start":source,"unguarded":wrong, "guarded_after_slide":after[0],
            "expected_final_offset":new_p,"guard_required":True}


def run(limit):
    if not __debug__:
        raise RuntimeError("Enable assertions")
    out = {"engines":["all local substring moves", "abstract cuts and shuffle counts"],
           "scope":"Finite open strings. Both directions of programmed motion available. Does not model a universal machine.",
           "guard_regression":guard_regression(), "components":[]}
    total = 0
    for n in range(6,limit+1):
        for nr in (2,3,4,5,6):
            for origin in ((0,),(nr//2,), (0,nr), (0,0), (nr//3,2*nr//3), (0,nr//2,nr)):
                if n <= nr+2*len(origin):
                    continue
                start = monotonic()
                target,reads = stack_graph(n,nr,origin)
                size = sum(target.values())
                if size > 1400000:
                    continue
                obs,seen = raw(n,nr,origin)
                assert target == obs, (n,nr,origin,target,obs)
                assert reads == seen, (n,nr,origin,reads,seen)
                total += size
                out["components"].append(dict(n=n,letters=nr,cuts=origin,states=size,
                    directed_read_edges=sum(reads.values()),different_reads=len(reads),agreed=True,
                    elapsed_s=round(monotonic()-start,3)))
        out["total_component_state_visits"] = total
        out["complete_through"] = n
        Path("addresses.run.json").write_text(json.dumps(out,indent=2)+"\n",encoding="utf-8")
        print(n, len(out["components"]),total,flush=True)


if __name__ == "__main__":
    run(17)

