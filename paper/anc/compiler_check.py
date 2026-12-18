"""Independent longitudinal control check. Run with python -I -B compiler_check.py.
Two new finite engines and an independent prediction from the nested commutator identity.
Bits in order x y u v selector[0:3] scratch0 scratch1 data.
Choices 1,2 are signed four-cycles on the data at -1,+1, in opposite
bit orders with different signs. Choices 3..6 are X,Z on either scratch.
All seven non-idle/idle codes 0..6, with code 7 padding (also idle).
"""
from random import Random

N=6503
ALL=(1<<N)-1
speeds=(200,400,400,200,600,600,600)
def rotate(m,k):
    k %= N
    return ((m<<k)&ALL)|(m>>(N-k))

def packed(initial, depth, force):
    # Direct evolutions on entire binary registers. Lay down each gate
    # type in parallel. Reset no registers between the 18 excursions.
    x,y,u,v,l,m,h,a,b,z=initial
    phase=0
    def layer(back):
        nonlocal a,b,z,phase
        proposed=(l|m|h)&~(l&m&h)
        on=proposed & ~(rotate(proposed,1)|rotate(proposed,-1)|
                        rotate(proposed,2)|rotate(proposed,-2))
        c1=on&l&~m&~h
        c2=on&~l&m&~h
        c3=on&l&m&~h
        c4=on&~l&~m&h
        c5=on&l&~m&h
        c6=on&~l&m&h
        xa=(c1|c5|c6)&x&y
        xb=(c2|c3|c4)&x&y
        if back:
            a ^= xa
            b ^= xb
        sf=u&v
        # Apply controlled signs to the scratch, then toggles.
        phase ^= ((c4|c6)&sf&a&b).bit_count()&1
        a ^= c3&sf&b
        b ^= c5&sf&a
        for live,side in ((c1&sf&a,1),(c2&sf&b,-1)):
            low=rotate(z,side)
            high=rotate(z,-side)
            carry=live&(~low if back else low)
            z ^= rotate(live,-side)|rotate(carry,side)
            if side==1:
                neg=carry&(~high if back else high)
            else:
                neg=carry&(high if back else ~high)
            phase ^= neg.bit_count()&1
        if not back:
            a ^= xa
            b ^= xb
    def shift(direction):
        nonlocal x,y,u,v,l,m,h
        x,y,u,v,l,m,h=[rotate(w,s*direction) for w,s in zip((x,y,u,v,l,m,h),speeds)]
    def travel(sign):
        for _ in range(depth):
            if sign>0:
                layer(False)
                shift(1)
            else:
                shift(-1)
                layer(True)
    patch=31<<0
    patch=rotate(patch,-2)
    changes=[(w&patch)^((force>>i)&1) for i,w in enumerate((l,m,h))]
    # Chronological order, rightmost transformation first.
    for lane in (4,2,3,2,3,0,1,0,1,3,2,3,2,1,0,1,0,4):
        d=1 if lane in (1,3) else -1
        travel(d)
        if lane==4:
            dl,dm,dh=[rotate(t,-600*depth) for t in changes]
            l ^= dl
            m ^= dm
            h ^= dh
        else:
            rays=[x,y,u,v]
            rays[lane] ^= 1<<((d*depth*speeds[lane])%N)
            x,y,u,v=rays
        travel(-d)
    return (x,y,u,v,l,m,h,a,b,z),phase

def bitarray(w):
    return [int(c) for c in format(w,'0%db'%N)[::-1]]

def rays(initial,depth,choice):
    # Scalar engine. Track control rays by date-0 labels and compute the
    # lists of isolated proposals for each of two selector backgrounds.
    controls=list(map(bitarray,initial[:4]))
    rows=list(zip(*map(bitarray,initial[4:7])))
    selector=[s+2*t+4*r for s,t,r in rows]
    temp=list(map(bitarray,initial[7:9]))
    data=bitarray(initial[-1])
    phase=0
    def selected(w):
        return [(i,c) for i,c in enumerate(w) if 0<c<7 and
                all(w[(i+j)%N] in (0,7) for j in (-2,-1,1,2))]
    modified=selector.copy()
    for k in range(-2,3):
        modified[k]=choice if k==0 else 0
    lists=(selected(selector),selected(modified))
    background=0
    # Signed permutation tables as images of basis vectors 1,2,3,4.
    fwd=((2,3,4,-1),(2,-3,4,1))
    inv=((-4,1,2,3),(4,1,-2,3))
    def do(t,back):
        nonlocal phase
        for home,c in lists[background]:
            i=(home+600*t)%N
            X,U=(i-200*t)%N,(i-400*t)%N
            flip=controls[0][X] and controls[1][U]
            test=controls[2][U] and controls[3][X]
            ctrl=(0,0,1,1,1,0,0)[c]
            if back and flip:
                temp[ctrl][i]^=1
            if test and temp[ctrl][i]:
                if c<=2:
                    p,q=(i-1)%N,(i+1)%N
                    if c==2:
                        p,q=q,p
                    y=(inv if back else fwd)[c-1][data[p]+2*data[q]]
                    phase ^= int(y<0)
                    data[q],data[p]=divmod(abs(y)-1,2)
                elif c%2:
                    temp[1-ctrl][i]^=1
                else:
                    phase^=temp[1-ctrl][i]
            if not back and flip:
                temp[ctrl][i]^=1
    def comm(g,h):
        return g+h+g[::-1]+h[::-1]
    written=comm(comm('x','y'),comm('u','v'))
    for ch in 'w'+written[::-1]+'w':
        past=ch in 'xuw'
        dates=range(-1,-depth-1,-1) if past else range(depth)
        for t in dates:
            do(t,past)
        if ch=='w':
            background^=1
        else:
            controls['xyuv'.index(ch)][0]^=1
        for t in reversed(dates):
            do(t,not past)
    assert background==0
    def bits(a):
        return int(''.join(map(str,reversed(a))),2)
    return tuple(map(bits,controls))+initial[4:7]+tuple(map(bits,temp+[data])),phase

def prediction(initial,c):
    w=list(initial)
    neg=0
    if c in (1,2):
        delta=(1 if w[2]%2==w[3]%2 else -1)*(-1 if w[6+c]%2 else 1)
        p,q=(N-1,1) if c==1 else (1,N-1)
        before=(w[9]>>p&1)+2*(w[9]>>q&1)
        after=(before+delta)%4
        neg=int((before if delta==1 else after)==(3 if c==1 else 1))
        w[9]^=(((before^after)&1)<<p)|(((before^after)>>1)<<q)
    if c in (3,5):
        w[7+(c==5)]^=1
    if c in (4,6):
        neg=w[7+(c==6)]&1
    return tuple(w),neg

def main():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    gen=Random(413117)
    for d in (2,5):
        nontrivial=0
        for trial in range(128):
            initial=[gen.getrandbits(N) for _ in range(10)]
            # Force selector coincidences on the two types of ray and
            # arrange different control pairs and scratch at date zero.
            for i in range(4,7):
                initial[i]&=gen.getrandbits(N)&gen.getrandbits(N)&gen.getrandbits(N)
            for i in range(-10,11):
                at=200*i
                c=gen.randrange(1,7)
                for k in range(3):
                    initial[4+k]&=~rotate(31,at-2)
                    initial[4+k]|=(c>>k&1)<<(at%N)
            for i,k in enumerate((2,3,7,8)):
                initial[k]=(initial[k]&~1)|((trial>>(3+i))&1)
            args=(tuple(initial),d,trial%8)
            a=packed(*args)
            b=rays(*args)
            expected=prediction(args[0],args[2])
            assert a==b==expected,(d,trial)
            nontrivial+=int(a!=(args[0],0))
        assert nontrivial
        print('depth',d,'128 passed',nontrivial,'nonidentity on sampled input',flush=True)
if __name__=='__main__':
    main()