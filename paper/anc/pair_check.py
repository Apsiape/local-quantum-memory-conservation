"""Exact 5x5 crossed Floquet test. Run python -I -B pair_check.py.
P=0 packed, H=1 hole, W=2 work, R=3 inert. Temporary qubits at every centre.
Selector choices 0:PH, 1:WH, 2:P/W using ZX and its adjoint, 3,4:X,Z on
unused slots (H,R), 5,6:label phases, 7..10:X,Z on scratch 0 then 1.
Choices 11..15 idle. Each layer has its own opposed readout fillers.
"""
from itertools import product
from functools import cache
from collections import Counter, defaultdict
from fractions import Fraction as F
from pathlib import Path
import json

# Engine A. Exact marginal of the perpendicular lane inputs on a row.
# Each speed 1,2,3 has period five. The first three steps use fresh cells.
# A row and column retain only one common input pair on taking marginals.
N=5
def field():
    hist=Counter()
    for w in product(range(16),repeat=5):
        live=[i for i,x in enumerate(w) if x<11]
        if len(live)==1: hist[live[0],w[live[0]]]+=1
        else: hist[None]+=1
    assert sum(hist.values())==16**5
    return hist

def kernels():
    row=field()
    table=defaultdict(Counter)
    for (position,proposal),amount in ((k,v) for k,v in row.items() if k is not None):
        if position!=0: continue
        ctrl=int(proposal in (7,8))
        for scratch in range(4):
            for x,y,u,v in product(range(2),repeat=4):
                new=scratch
                vertex=-1
                if u and v and ((new>>ctrl)&1):
                    if proposal<5: vertex=proposal
                    if proposal in (7,9): new^=1<<(1-ctrl)
                if x and y: new^=1<<ctrl
                table[scratch][vertex,new]+=amount
    return 16*row[None], table

def schedules():
    idle,kern=kernels()
    # Factor scratch over visited centres. A local chronological list carries
    # the count of its scratch and bit-lane settings. Divide by 4 per centre.
    @cache
    def local(times):
        dist=Counter({((),z):1 for z in range(4)})
        for _ in range(times):
            out=Counter()
            for (log,z),a in dist.items():
                for (act,r),b in kern[z].items(): out[log+(act,),r]+=a*b
            dist=out
        result=Counter()
        for (log,z),a in dist.items(): result[log]+=a
        return list(result.items())
    for t in range(4):
        logs=Counter()
        for centres in product(range(-1,N),repeat=t):
            loc=sorted(set(centres)-{-1})
            for parts in product(*(local(centres.count(c)) for c in loc)):
                seq=[None]*t
                weight=idle**centres.count(-1)*4**(N-len(loc))
                for c,(entries,w) in zip(loc,parts):
                    weight*=w
                    for j,e in zip((j for j,i in enumerate(centres) if i==c),entries):
                        if e!=-1: seq[j]=(c,e)
                # A local gate outside the backward light cone cancels.
                cone={0}
                kept=[]
                for entry in seq[::-1]:
                    if entry is None: continue
                    j,k=entry
                    sites={j,(j+1)%5} if k<2 else {j}
                    if sites & cone: kept.append(entry);cone.update(sites)
                logs[tuple(reversed(kept))]+=weight
        den=4**N * (16**6)**t
        assert sum(logs.values())==den
        yield logs,den

def wire_swap(bits,i,j):
    if (bits>>i ^ bits>>j)&1: bits^=(1<<i)|(1<<j)
    return bits

@cache
def partial(ops):
    # Direct evolution of each 5-data-qubit matrix unit, tracial on four
    # environment qubits. Basis entry pairs are propagated with both signs.
    perm=[]
    for start in range(32):
        bits,sign=start,1
        for kind,i in ops:
            if kind=="swap": bits=wire_swap(bits,i,(i+1)%5)
            if kind in ("XZ","Z") and (bits>>i)&1: sign=-sign
            if kind in ("XZ","ZX","X"): bits^=1<<i
            if kind=="ZX" and (bits>>i)&1: sign=-sign
        perm.append((bits,sign))
    assert len({x for x,y in perm})==32
    channel=[0]*16
    for i,j in product(range(2),repeat=2):
        for k in range(0,32,2):
            a,p=perm[k+i]
            b,q=perm[k+j]
            if a//2==b//2: channel[(2*i+j)*4+2*(a%2)+b%2]+=p*q
    return channel

@cache
def classical(log,t):
    # Fillers are shifted exactly. If both readouts are on filler, trace
    # its permutation like any other. Different registers give I/2 on
    # diagonal matrix units and zero on off-diagonal units.
    out=[0]*16
    filler_ops=tuple(("swap",j) for j in range(3,-1,-1))*t
    for labels in product(range(4),repeat=5):
        l=list(labels)
        ops=[]
        for i,k in log:
            j=(i+1)%5
            if k<2 and {l[i],l[j]}=={2*k,1}:
                l[i],l[j]=l[j],l[i]
                ops.append(("swap",i))
            elif k==2 and l[i] in (0,2):
                ops.append(("ZX" if l[i]==0 else "XZ",i))
                l[i]^=2
            elif k in (3,4) and l[i] in (1,3):
                ops.append(("X" if k==3 else "Z",i))
        if (labels[0]==0)!=(l[0]==0):
            for r in (0,3,12,15):out[r]+=8
        else:
            ch=partial(tuple(ops) if labels[0]==0 else filler_ops)
            for r,v in enumerate(ch): out[r]+=v
    return out

def matrix_channels():
    for t,(logs,den) in enumerate(schedules()):
        flat=[0]*16
        for log,w in logs.items():
            for j,a in enumerate(classical(log,t)):flat[j]+=a*w
        yield [F(x,den*4**5*16) for x in flat],len(logs)

def reduce_pair(channel,s):
    # Contract both independently evolved channels with the four-by-four
    # input in the computational basis, without using Pauli correlators.
    out=[[F(0) for i in range(4)] for j in range(4)]
    for i,j in product(range(4),repeat=2):
        v=(1-s)*int(i==j)/4 + s*int(i in (0,3) and j in (0,3))/2
        for a,b in product(range(4),repeat=2):
            h=4*(2*(i//2)+(j//2))+2*(a//2)+b//2
            k=4*(2*(i%2)+(j%2))+2*(a%2)+b%2
            out[a][b]+=v*channel[h]*channel[k]
    return out

# Engine B. A classical tagged-anchor transition. Integrate out simultaneous
# bit pairs as independent Bernoulli(1/4). Work with the uniform counting law
# on layouts plus ONE marked anchor, and use the inverse transition for
# the first tick of a two/three-tick return. Does not call Engine A.
def tags():
    unit=16**5*16
    scale=5**4
    # Direct one-tick probabilities of being packed at 0 with the given
    # tag, forward (+) or backward (-). Only gates at -1 and 0 can do it.
    def hit(l,j,z,back=False):
        def rate(site):
            old=z[site]%2
            return scale*((3 if old else 1) if back else 4*old)
        if j==0:
            if l[0]==2: return rate(0)
            assert l[0]==0
            return unit-rate(0)*(1+(l[1]==1))-rate(-1)*(l[-1]==1)
        if l[j]==0 and l[0]==1:
            if j==1: return rate(0)
            if j==4: return rate(-1)
        return 0
    # Transition of the one-step forward probability through a middle tick.
    # Only the two scratch bits per centre at -1,0 can affect 'hit'.
    # At -2,+1 the active scratch is fair and can be integrated out.
    def middle(l,j,z,base):
        result=unit*base
        for i in (0,4,1,3):
            h=(i+1)%5
            near=i in (0,4)
            for kind in range(11):
                if not near and kind>=3:continue
                a,b=l[i],l[h]
                bond=((kind==1 and sorted((a,b))==[1,2]) or
                      (kind==0 and sorted((a,b))==[0,1]))
                flip=kind==2 and a in (0,2)
                changed=l
                loc=j
                if bond:
                    w=list(l);w[i],w[h]=w[h],w[i]
                    changed=tuple(w)
                    loc=h if j==i else i if j==h else j
                if flip: changed=l[:i]+(a^2,)+l[i+1:]
                if not near:
                    if bond or flip: result+=scale*2*(hit(changed,loc,z)-base)
                    continue
                scratch=z[0 if i==0 else -1]
                ctrl=2 if kind in (7,8) else 1
                prob=int(bool(scratch&ctrl))
                for go,ng in ((False,4-prob),(True,prob)):
                    if not ng:continue
                    val=scratch
                    if go and kind in (7,9):val^=(3-ctrl)
                    for toggle,nt in ((0,3),(ctrl,1)):
                        after=(val^toggle,z[1]) if i==0 else (z[0],val^toggle)
                        ans=hit(changed,loc,after) if go else hit(l,j,after)
                        result+=scale*ng*nt*(ans-base)
        return result
    sums=[0]*4
    for l in product(range(4),repeat=5):
        for j in (4,0,1):
            if l[j] not in (0,2): continue
            initial=int(j==0 and l[0]==0)
            for z in product(range(4),repeat=2):
                previous=hit(l,j,z,True)
                if not initial and not previous:continue
                after=hit(l,j,z)
                sums[0]+=initial
                sums[1]+=initial*after
                sums[2]+=previous*after
                sums[3]+=previous*middle(l,j,z,after)
    return [F(1)]+[F(sums[t],4**7*unit**t) for t in (1,2,3)]

def main():
    assert __debug__
    prob=tags()
    report=[]
    for t,(ch,num) in enumerate(matrix_channels()):
        c=prob[t]
        for s in (F(0),F(7,8),F(1)):
            out=reduce_pair(ch,s)
            v=s*c*c
            # Pauli expansion gives diagonal (1+v,1-v,1-v,1+v)/4,
            # corner coherence v/2 and all other entries zero.
            predicted=[[F(0)]*4 for j in range(4)]
            for i,k in enumerate([1,-1,-1,1]):predicted[i][i]=(1+k*v)/4
            predicted[0][3]=predicted[3][0]=v/2
            assert out==predicted,(t,s,out,predicted)
            yy=out[1][2]+out[2][1]-out[0][3]-out[3][0]
            assert yy==-v
            if s==F(7,8):
                report.append(dict(t=t,c=str(c),zz=str(v),yy=str(yy),gate_words=num,
                                   density=[[str(x) for x in row] for row in out]))
                print(t,c,v,num,flush=True)
    data={"scope":"5 x 5 signed toy, times 0..3, s = 0, 7/8, 1, all entries",
          "engines":["signed basis matrix units and partial traces","tag transition and reverse-step conditioning"],
          "agreed":True,"s=7/8":report}
    Path("pair_check.run.json").write_text(json.dumps(data,indent=2)+"\n")
if __name__=="__main__": main()
