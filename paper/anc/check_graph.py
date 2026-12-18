"""Run from the program directory with python -I -B check_graph.py.
Build one local enumerator using g++ and compare to independent ballot counts.
No generated source or binary outside this directory. Peak storage is dominated
by the compiler or by the bit set and the single-component BFS queue.
"""
import os, subprocess, json, math, time, struct
from pathlib import Path
from functools import cache
from fractions import Fraction
from collections import defaultdict

source = Path("expected")
@cache
def ballot(length, start, end):
    # Remove flat positions, reflect at the first visit to -1. The reflected
    # paths count bad shapes. Keep weights from the ORIGINAL endpoints.
    count=mass=0
    for m in range(abs(start-end),length+1,2):
        up=(m+end-start)//2
        reflected=up+start+1
        ways=math.comb(length,m)*(math.comb(m,up)-math.comb(m,reflected))
        count+=ways
        mass+=ways*(8**(m-up))*(55**(length-m))
    return count,mass

@cache
def split(length, end, j):
    return [(j+h,ballot(j,0,h)[1]*55*ballot(length-j-1,h,end)[1])
            for h in range(j+1) if abs(h-end)<length-j]

def verify(n, key, size, mass, table):
    mid=n//2
    dry, final=divmod(key,32)
    previous=0
    segments=[]
    count=1
    expected=8**dry.bit_count()
    for stop in range(n+1):
        if stop==n or (dry>>stop)&1:
            end=final if stop==n else 0
            length=stop-previous
            k,z=ballot(length,0,end)
            count*=k
            expected*=z
            if length: segments.append((previous,stop,end,z))
            previous=stop+1
    assert (size,mass)==(count,expected)
    singles=[{} for _ in range(n)]
    for j in range(n+2):
        # Every multi-mark in the source is determined by its central
        # ordinal since endpoints or adjacent flats are forced.
        focus=mid if j>=n else j
        extra=() if j<n else ((0,n-1) if j==n else (mid-1,))
        if dry>>focus&1 or any(dry>>x&1 for x in extra): continue
        scale=mass
        if extra:
            for l,r,h,z in segments:
                cnt=sum(l<=x<r for x in extra)
                if cnt:
                    scale=scale//z*ballot(r-l-cnt,0,h)[1]*55**cnt
        if not scale: continue  # Forced flats may make the endpoint impossible.
        for l,r,h,z in segments:
            if l<=focus<r:
                removed=sum(l<=x<r for x in extra)
                left_removed=sum(l<=x<focus for x in extra)
                length=r-l-removed
                factor=scale//ballot(length,0,h)[1]
                offset=l-(dry&((1<<l)-1)).bit_count()+left_removed
                for slot,value in split(length,h,focus-l-left_removed):
                    idx=offset+slot
                    assert table.pop(1+2*n*j+idx)==value*factor
                    if j<n: singles[j][idx]=value*factor
                break
    assert not table
    ref=singles[mid]
    return (sum(x*x for x in ref.values()),
            sum(v*ref.get(k,0) for row in singles for k,v in row.items()))

def compare(p,n,original):
    assert original["length"]==n
    keys=set()
    totals=defaultdict(lambda:[0,0])
    def integer(): return struct.unpack("<i",p.stdout.read(4))[0]
    def big(): return int.from_bytes(p.stdout.read(16),"little")
    while (key:=integer())!=-1:
        assert key not in keys
        keys.add(key)
        size,mass=integer(),big()
        bins={}
        while (j:=integer()):
            assert j not in bins
            bins[j]=big()
        x,y=verify(n,key,size,mass,bins)
        if y:
            totals[mass][0]+=x
            totals[mass][1]+=y
    result={j:integer() for j in ("words","directed_moves","largest_graph","components")}
    assert len(keys)==2**(n+1)-1==result["components"]
    assert result["words"]==3**n and result["directed_moves"]==4*(n-1)*3**(n-2)
    for i,j in enumerate(("central_covariance","sum_covariance")):
        result[j]=str(sum(Fraction(v[i],m) for m,v in totals.items())/64**n)
    for j,v in result.items(): assert v==original[j],j
    result.update(length=n,matching_histograms_per_component=n+2,
                  agrees_with_archived_counts_and_fractions=True)
    print({k:v for k,v in result.items() if not k.endswith("covariance")},flush=True)
    return result

def main():
    assert __debug__
    start=time.monotonic()
    here=Path.cwd()
    exe=here/"graph_kernel_check.exe"
    assert not exe.exists()
    env=dict(os.environ,TMP=str(here),TEMP=str(here),TMPDIR=str(here))
    original=json.loads((source/"excursions.run.json").read_text())["runs"]
    try:
        subprocess.run(["g++","-O3","-std=c++17",*(["-static"] if os.name=="nt" else []),"graph_kernel.cpp","-o",str(exe)],check=True,env=env)
        with subprocess.Popen([str(exe)],stdout=subprocess.PIPE,bufsize=1<<20,env=env) as p:
            try:
                runs=[compare(p,n,original[n-3]) for n in range(3,18)]
                assert not p.stdout.read(1)
                assert p.wait()==0
            except BaseException:
                p.kill()
                raise
    finally:
        exe.unlink(missing_ok=True)
    result=dict(runs=runs,seconds=round(time.monotonic()-start,3))
    Path("check_graph.run.json").write_text(json.dumps(result,indent=2)+"\n")
if __name__=="__main__": main()
