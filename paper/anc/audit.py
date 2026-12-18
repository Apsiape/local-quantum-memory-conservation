"""Run from the program directory with python -I -B audit.py.
Compare separate implementations on a bounded selection.
This script only tests the local move rules and reads no stored results.
"""
from pathlib import Path
import itertools
import runpy

src = Path(".")
read = runpy.run_path

def module(name):
    assert name in ('addresses.py', 'alignment.py', 'signs.py', 'symbols.py',
                    'routing.py', 'joint.py', 'overlap.py')
    return read(str(src/name))

def words(symbols,n):
    return map(''.join,itertools.product(symbols,repeat=n))

if not __debug__:
    raise RuntimeError("Enable assertions")
# The joint tests internally use relative references to the other test scripts.
runpy.run_path = module
o=module('overlap.py')
j=o['other']
s=j['single']
runpy.run_path=read
a=module('alignment.py')
d=module('addresses.py')
y=module('symbols.py')
r=module('routing.py')

for n in range(1,11):
    assert a['local_slides'](n) == a['formula'](n)
print('alignment through 10',flush=True)
for n in (2,5,12):
    steps=y['ingredients'](n)
    cones={l:y['cone_list'](l,t) for l,t in steps}
    cones['sites']=set(i for l in range(4) for _,i,*_ in cones[l])
    assert max(map(abs,cones['sites'])) < y['N']//2-2
    for index in range(256):
        state=y['initial']((index*40503) % 65536)
        x1=y['full_engine'](state,steps)[0]
        x2=y['sparse_engine'](state,steps,cones)
        _,_,u,v,b=state
        target=(1-2*(u&1))*(2*(v&1)-1)*(1-2*(b&1))
        assert x1==x2==[(0,0,target)]
    print('symbolic slice',n,flush=True)
print(d['guard_regression'](),flush=True)
for n in range(7,11):
    for nr in (2,3,4):
        for offsets in ((1,),(0,nr),(1,1),(0,1,nr)):
            if n >= nr+2*len(offsets):
                assert d['raw'](n,nr,offsets)==d['stack_graph'](n,nr,offsets)
print('addresses through 10',flush=True)
def route(lft,rgt):
    w=r['word_for'](lft,rgt)
    assert r['physical'](w,6)[0]==r['order_model'](w,6)
for word in words(r['CATEGORIES'],5):
    route(word,word[::-1])
    route('Z'*5,word)
    route(word,'A'*5)
print('routing selected flanks',flush=True)
for w in words('01',3):
    assert s['explore'](9,w,2)==s['formula'](9,w,2)
    assert j['physical'](10,w,(2,2))==j['quotient'](10,w,(2,2))
print('signs 9, joint 10',flush=True)
for cuts in ((2,2),(2,3),(3,3)):
    for w in words('01',4):
        h=o['nonholes'](14,w,cuts)[0]
        assert h==j['quotient'](14,w,cuts)
        val=sum(int(w[k-1-int(w[k])])<<z for z,k in enumerate(cuts))
        assert [v for u,t,v in h if u==t=='s']==[val]
    print('overlap 14',cuts,flush=True)
print('PASS')