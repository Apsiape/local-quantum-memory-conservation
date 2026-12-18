"""Compare one and two control pairs in the local commutator construction.
Usage: python -I -B collisions.py.  No limiting value is estimated.
"""
from collections import Counter
import hashlib
import json
from pathlib import Path
from random import Random

N = 256
MASK = (1 << N) - 1
# 0,1 = past-slow, future-fast. 2,3 = past-fast, future-slow.
# 4 and 5 carry the selector. Matter and scratch are separate rings.
SPEED = (8,16,16,8,24,24)
W3 = (1 << (N-1)) | 3
TYPES = {0:"idle", 1:"CNOT", 2:"swap", 3:"CZ"}


def rot(z, r):
    r %= N
    return ((z << r) & MASK) | (z >> (N-r))


def masks_run(state, schedule, old=False):
    """Engine M. Literally move all rings of controls after the layer
    (before the inverse). All sites act in parallel using integer masks."""
    m, u, *c, phase = state

    def layer(m,u,phase,inverse):
        x,y,r,s,lo,hi = c
        used = lo | hi
        edge = used & ~rot(used,1) & ~rot(used,-1)
        a = x & y & edge
        if not old and inverse:
            u ^= a
        on = a if old else (r & s & edge & u)
        z = rot(m,-1)
        sw = (m ^ z) & on & hi & ~lo
        cn = on & lo & ~hi & m
        phase ^= (on & lo & hi & m & z).bit_count() & 1
        m ^= sw ^ rot(sw | cn,1)
        if not old and not inverse:
            u ^= a
        return m,u,phase

    for lane, t, flags in schedule:
        d = 1 if t > 0 else -1
        for direction in (d,-d):
            for _ in range(abs(t)):
                if direction == 1:
                    m,u,phase = layer(m,u,phase,False)
                c = [rot(a,direction*v) for a,v in zip(c,SPEED)]
                if direction == -1:
                    m,u,phase = layer(m,u,phase,True)
            if direction == d:
                for l, flag in enumerate(flags, start=lane):
                    c[l] ^= rot(flag,t*SPEED[l])
    return m,u,*c,phase


def ray_run(initial, schedule, old=False):
    """Engine R. Keep controls on labelled rays. Cancel every matched pair
    of gates outside the affected cone on each round trip. Apply retained
    bonds to ordinary lists of individual bits, accumulating signs."""
    m,u,*ctl,z = initial
    bits,scratch,*rays = [[(a>>i)&1 for i in range(N)] for a in (m,u,*ctl)]

    def at(i,t,r):
        return rays[r][(i-SPEED[r]*t)%N]

    def sel(i,t):
        return at(i,t,4)+2*at(i,t,5)

    def fire(i,t,backwards):
        nonlocal z
        code = sel(i,t)
        if not code or sel(i-1,t) or sel(i+1,t):
            return
        p,q = i%N,(i+1)%N
        flip = at(i,t,0) * at(i,t,1)
        if not old and backwards:
            scratch[p] ^= flip
        enabled = flip if old else scratch[p] * at(i,t,2) * at(i,t,3)
        if enabled:
            if code == 1:
                bits[q] ^= bits[p]
            elif code == 2:
                bits[p],bits[q] = bits[q],bits[p]
            else:
                z ^= bits[p] * bits[q]
        if not old and not backwards:
            scratch[p] ^= flip

    for lane, tmax, flags in schedule:
        forward = tmax > 0
        order = list(range(tmax)) if forward else list(range(-1,tmax-1,-1))
        active = set()
        windows = {}
        for t in reversed(order):
            x0 = SPEED[lane]*t
            changed = {x0} if lane < 4 else set(range(x0-2,x0+3))
            bonds = changed | active | {h-1 for h in active}
            windows[t] = tuple(sorted(bonds))
            active = bonds | {h+1 for h in bonds}
        for t in order:
            for i in windows[t]:
                fire(i,t,not forward)
        for offset, flag in enumerate(flags):
            for i in (-1,0,1):
                rays[lane+offset][i%N] ^= (flag >> (i%N)) & 1
        for t in reversed(order):
            for i in reversed(windows[t]):
                fire(i,t,forward)
    return tuple(sum(v<<i for i,v in enumerate(a)) for a in [bits,scratch]+rays)+(z,)


def intended(state, code):
    m,*rest,z = state
    if code == 1:
        if m%2:
            m ^= 2
    if code == 2 and m%4 in (1,2):
        m ^= 3
    if code == 3 and m%4 == 3:
        z ^= 1
    return m,*rest,z


def sample(trial):
    prng = Random(trial+700907)
    w = [prng.getrandbits(N) for _ in range(5)]
    if trial%2:
        w[3] &= prng.getrandbits(N) & prng.getrandbits(N)
        w[4] &= prng.getrandbits(N) & prng.getrandbits(N)
    if trial%5 == 1:
        w[1] |= prng.getrandbits(N)
        w[2] |= prng.getrandbits(N)
    u,r,s = [prng.getrandbits(N) for _ in range(3)]
    return w[0],u,w[1],w[2],r,s,w[3],w[4],trial%2


def comm(a,b):
    return a+b+a[::-1]+b[::-1]


def schedules(state,code,n):
    lo,hi = state[-3:-1]
    a,b,c,d = [[(j,t,(1,))] for j,t in enumerate((-n,n,-n,n))]
    w = [(4,-n,((lo&W3) ^ (code%2),(hi&W3) ^ (code//2)))]
    h = comm(comm(a,b),comm(c,d))
    gate = (lo&1)+2*(hi&1) if not (lo|hi)&(W3 ^ 1) else 0
    return gate,comm(a,b),h,w+h+w


def run():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    out = {"engines":["whole moving rings, packed masks", "fixed ray coordinates, cancelled cones"],
           "ring":N, "speeds":list(SPEED),
           "scope":"Finite algebra on signed basis vectors for selected two-site involutions."}
    # Retain the exact counterexample to the preliminary one-pair argument.
    t = sample(205)
    actual, old, new, _ = schedules(t,0,2)
    failed = masks_run(t,old,True)
    assert failed == ray_run(t,old,True) and failed != intended(t,actual)
    assert masks_run(t,new) == ray_run(t,new) == intended(t,actual)
    out["regression"] = {"trial":205, "depth":2, "selected":actual,
        "spurious_one_pair_sites":[i if i < N//2 else i-N for i in range(N)
                                     if (failed[0] ^ intended(t,actual)[0]) & (1<<i)],
        "nested_commutator_correct":True}
    print(out["regression"],flush=True)
    report = []
    for n in (1,2,3,4):
        passed = Counter()
        old_errors = 0
        digest = hashlib.sha256()
        for trial in range(8192):
            s = sample(trial)
            code = trial % 4
            chosen,old,h,force = schedules(s,code,n)
            for case,routine,want in (("old",old,chosen),("natural",h,chosen),("forced",force,code)):
                a = masks_run(s,routine,case=="old")
                b = ray_run(s,routine,case=="old")
                assert a == b, (n,trial,case,a,b)
                if case == "old":
                    old_errors += int(a != intended(s,want))
                else:
                    assert a == intended(s,want), (n,trial,case,want)
                    if case == "forced":
                        passed[TYPES[want]] += 1
                        if want == 3 and a[-1] != s[-1]:
                            passed["nontrivial_CZ_sign"] += 1
                digest.update(b"".join(v.to_bytes(32,"little") for v in a))
                passed["schedules"] += 1
        assert passed["nontrivial_CZ_sign"]
        report.append({"excursion":n,"counts":dict(passed),
                       "one_pair_wrong_results":old_errors,
                       "verified_state_stream_sha256":digest.hexdigest()})
        out["batches"] = report
        Path("collisions.run.json").write_text(json.dumps(out,indent=2)+"\n",encoding="utf-8")
        print(n,dict(passed),old_errors,flush=True)


if __name__ == "__main__":
    run()
