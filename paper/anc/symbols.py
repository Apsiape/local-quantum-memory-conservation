"""Symbolic finite-circuit stress test. Run with python -I -B symbols.py.
A different arbitrary unitary can act at every enabled space-time bond.
Only cancellation with its own inverse and disjoint commutation are used.
A passive basis scratch bit selects this unitary. The controls determine
scratch flips independently of the target. Test one deliberately dense
background exhaustively on a slice of the ray and scratch variables.
"""
from collections import Counter
import json
from pathlib import Path
from random import Random
from time import monotonic

N = 640
FULL = (1<<N)-1
V = (8,16,16,8)
LANE_VARS = [(j,0) for j in range(4)]
LANE_VARS += [(j,i) for j,v in enumerate(V) for i in (-v,v)]
MEM_VARS = [0,-16,16,32]
rng = Random(132190017)
_BASE = [rng.getrandbits(N) | rng.getrandbits(N) for _ in range(4)]
_BASE.append(rng.getrandbits(N))
for k,i in LANE_VARS + [(4,i) for i in MEM_VARS]:
    _BASE[k] &= ~(1 << (i%N))
# Eight-site and 32-site offsets meet the slow/fast ray intersection
# at successive times. Other controls are a reproducible background.
W = rng.getrandbits(N) & rng.getrandbits(N)
for i in (0,8,-8,32,-32):
    W |= 1 << (i%N)
    W &= ~(1<<((i-1)%N)) & ~(1<<((i+1)%N))


def initial(q):
    c = _BASE[:]
    for j,(lane,i) in enumerate(LANE_VARS + [(4,i) for i in MEM_VARS]):
        c[lane] |= ((q>>j)&1) << (i%N)
    return c


def rot(z,n):
    n %= N
    return (z<<n)&FULL | z>>(N-n)


def ingredients(depth):
    # Codes are past x, future y, past u, future v, in chronological order
    # within the written list. Every excursion is its own inverse.
    left = [0,1,0,1]
    right = [2,3,2,3]
    word = left+right+left[::-1]+right[::-1]
    return [(j,depth if j%2 else -depth) for j in word]


def full_engine(state, schedule):
    """Engine A. Literally translate packed ray lanes. Every scratch bit
    evolves. The two incident wire stacks must agree to cancel a letter."""
    x,y,u,v,s = state
    w = W
    wire = [[] for _ in range(N)]
    gates = 0
    for a,r in schedule:
        d = 1 if r>0 else -1
        j = 0
        for step in (d,-d):
            for _ in range(abs(r)):
                if step < 0:
                    j -= 1
                    x,y = rot(x,-8),rot(y,-16)
                    u,v,w = rot(u,-16),rot(v,-8),rot(w,-24)
                selected = w & ~rot(w,-1) & ~rot(w,1)
                toggle = selected & x & y
                if step < 0:
                    s ^= toggle
                live = selected & u & v & s
                gates += live.bit_count()
                while live:
                    low = live & -live
                    live -= low
                    i = low.bit_length()-1
                    p,t = wire[i],wire[(i+1)%N]
                    letter = (j,i,step)
                    inv = (j,i,-step)
                    if p and t and p[-1]==inv and t[-1]==inv:
                        p.pop()
                        t.pop()
                    else:
                        p.append(letter)
                        t.append(letter)
                if step > 0:
                    s ^= toggle
                    x,y = rot(x,8),rot(y,16)
                    u,v,w = rot(u,16),rot(v,8),rot(w,24)
                    j += 1
            if j == r:
                q = [x,y,u,v]
                q[a] ^= 1<<((V[a]*r)%N)
                x,y,u,v = q
        assert j == 0
    assert [x,y,u,v,s]==state and w==W
    assert wire[0]==wire[1] and not any(wire[2:])
    return wire[0],gates


def cone_list(a,r):
    """Retain only gates that might occur in an uncancelled conjugation.
    The input on a retained bond consists of initial ray coordinates."""
    sign = -1 if r<0 else 1
    dates = list(range(-1,r-1,-1) if r<0 else range(r))
    rows = []
    touched = set()
    for t in reversed(dates):
        candidates = touched | {i-1 for i in touched} | {V[a]*t}
        row = []
        for i in sorted(candidates):
            def post(k):
                return (W>>((k-24*t)%N))&1
            if post(i) and not post(i-1) and not post(i+1):
                row.append((t,i,1<<((i-8*t)%N),1<<((i-16*t)%N)))
                touched.update([i,i+1])
        rows.append(row)
    return [(t,i,p,b,sign) for row in reversed(rows) for t,i,p,b in row]


def sparse_engine(state,schedule,overs):
    """Engine B. Evaluate a circuit with its common gates cancelled on
    the way out and back. Instead of wire stacks, keep a single word.
    Scan through commuting letters to the last obstructing bond."""
    x,y,u,v,bits = state
    scratch = {i for i in overs["sites"] if bits & (1<<(i%N))}
    original = scratch.copy()
    word = []
    for mode,r in schedule:
        for outbound in (True,False):
            steps = overs[mode] if outbound else reversed(overs[mode])
            for t,i,slow,fast,d in steps:
                forward = (d>0) == outbound
                flip = x & slow and y & fast
                if not forward and flip:
                    scratch.symmetric_difference_update((i,))
                if u & fast and v & slow and i in scratch:
                    places = len(word)
                    while places and abs(i-word[places-1][1])>1:
                        places -= 1
                    op = 1 if forward else -1
                    if places and word[places-1] == (t,i,-op):
                        word.pop(places-1)
                    else:
                        word.append((t,i,op))
                if forward and flip:
                    scratch.symmetric_difference_update((i,))
            if outbound:
                if mode==0:
                    x ^= 1
                elif mode==1:
                    y ^= 1
                elif mode==2:
                    u ^= 1
                else:
                    v ^= 1
    assert scratch==original and [x,y,u,v]==state[:4]
    return word


def exercise():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    out = {"engines":["packed full circuit with two stacks per bond",
                      "activated cones and signed word scanning"],
           "ring":N,"variables":[LANE_VARS,MEM_VARS],
           "scope":"Formal unitary words on a ring. Only a 16-bit slice of controls and scratch is exhaustive.",
           "runs":[]}
    for n in (2,5,12):
        schedule = ingredients(n)
        overs = {a:cone_list(a,r) for a,r in schedule}
        overs["sites"] = set(i for a in range(4) for _,i,*_ in overs[a])
        assert max(map(abs,overs["sites"])) < N//2-2
        start = monotonic()
        counts = Counter()
        total = 0
        for q in range(1<<16):
            state = initial(q)
            a,used = full_engine(state,schedule)
            b = sparse_engine(state,schedule,overs)
            _,_,u,v,s = state
            eps = (1-2*(u&1)) * (2*(v&1)-1) * (1-2*(s&1))
            assert a == b == [(0,0,eps)],(q,n,a,b,eps)
            counts[eps] += 1
            total += used
            if q+1 in (64,1024) or (q+1)%8192 == 0:
                print(n,q+1,total,round(monotonic()-start,2),flush=True)
        out["runs"].append({"depth":n,"tested":sum(counts.values()),
                             "forward":counts[1],"inverse":counts[-1],
                             "literal_word_letters":total,"agreed":True,
                             "elapsed_s":round(monotonic()-start,2)})
        Path("symbols.run.json").write_text(json.dumps(out,indent=2)+"\n",encoding="utf-8")


if __name__=="__main__":
    exercise()
