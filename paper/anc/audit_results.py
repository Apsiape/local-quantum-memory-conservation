"""Run python -I -B audit_results.py after the comparisons in the appendix."""
import json
from fractions import Fraction
from pathlib import Path
source = Path("expected")
def loadfile(file):
    return json.loads(file.read_text(encoding="utf8"),object_hook=lambda d:{k:v for k,v in d.items() if k!="elapsed_s"})
assert __debug__
for name in ["qubits","coherent","crossings","periodic","line_sums","resolvent"]:
    p=Path(name+".run.json")
    assert loadfile(p)==loadfile(source/p)
    print("matched",name)
graphs=loadfile(Path("check_graph.run.json"))["runs"]
assert [g["length"] for g in graphs]==list(range(3,18))
for g,orig in zip(graphs,loadfile(source/"excursions.run.json")["runs"],strict=True):
    assert all(g[k]==v for k,v in orig.items() if k!="agreed")
    assert g["matching_histograms_per_component"]==g["length"]+2
    assert Fraction(1,2)<Fraction(g["central_covariance"])<=Fraction(g["sum_covariance"])<=1
for r in loadfile(Path("pair_check.run.json"))["s=7/8"]:
    m=[[Fraction(x) for x in row] for row in r["density"]]
    b=Fraction(r["zz"])
    assert m[0][3]==m[3][0]==b/2 and b==Fraction(7,8)*Fraction(r["c"])**2
    assert sum(m[i][i] for i in range(4))==1 and b==-Fraction(r["yy"])
    print(r["t"],r["c"],float(b))
assert all(row["matches_scalar"] and row["inner_excluded_half_unchanged_in_basis"]
           for row in loadfile(Path("check_compiler.run.json")))
print("OK")
