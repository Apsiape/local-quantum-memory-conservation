"""Finite sample of transverse control configurations and additional
return words. Use python -I -B check_compiler.py from the program directory."""
import runpy
from pathlib import Path
import json, random
src = Path(".")
lib=runpy.run_path(str(src/"transverse.py"))
assert __debug__
out=[]
rng=random.Random(937141)
for depth in (2,5,11):
    count=0
    for target in range(8):
        ctx=lib["make_context"](depth,target)
        pivot,initial,masks=ctx[2],ctx[-2],ctx[-1]
        for pattern in [0,65535]+rng.sample(range(1,65535),126):
            state=initial.copy()
            for bit,(reg,mask) in enumerate(masks):
                if pattern>>bit&1:state[reg]^=mask
            actual=lib["engine_a"](state,ctx,depth)
            isolated=lib["engine_b"](state,pivot,target)
            assert actual==isolated
            # Both inner commutators leave controls unchanged. Only one
            # open half-plane can be affected besides the central bond.
            for side,word in enumerate((lib["LEFT"],lib["RIGHT"])):
                row=pivot.bit_length()-1
                row=row//lib["WIDTH"]
                grid=ctx[1]
                center=((1<<lib["WIDTH"])-1)<<(lib["WIDTH"]*row)
                lower=(1<<(row*lib["WIDTH"]))-1
                excluded=(lower^grid^center) if side==0 else lower
                v=lib["engine_a"](state,ctx,depth,(4,)+word+(4,))
                assert all((s^r)&excluded==0 for s,r in zip(state[4:],v[:4]))
            count+=1
    out.append({"depth":depth,"cases":count,"matches_scalar":True,"inner_excluded_half_unchanged_in_basis":True})
    print(out[-1],flush=True)
Path("check_compiler.run.json").write_text(json.dumps(out,indent=2)+"\n")
