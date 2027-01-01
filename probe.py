"""Empirical selection check. Run by verify.py inside a new work directory."""
from pathlib import Path
from fractions import Fraction as F
import re
import subprocess

if not __debug__:
    raise SystemExit("Assertions required")

data = Path(__file__).resolve().parent/"data"
version = subprocess.check_output(["ngspice","-n","--version"],text=True)
assert re.search(r"\bngspice-47\b",version), "Simulator observation requires ngspice 47"
models = {}
params = set()
for k in "np":
    raw = (data/(k+".spice")).read_text()
    params.update(re.findall(r"(sky130_fd_pr__\w+__\w+_slope1?)/sqrt",raw))
    pre, *blocks = raw.split(".model ")
    last, end = blocks[-1].split(".ends ")
    blocks[-1] = last
    for block in blocks:
        name = block.split()[0]
        limits = tuple(F(x) for x in re.findall(r"\b(?:lmin|lmax|wmin|wmax) = (\S+)",block))
        assert len(limits)==4 and (k,limits) not in models
        models[k,limits] = k+name.rsplit(".",1)[-1]
    a,b = (89,98) if k=="n" else (80,89)
    blocks[a],blocks[b] = blocks[b],blocks[a]
    notice = "* Modified for this test by exchanging the two boundary cards.\n"
    Path(k+"-swap.spice").write_text(notice+pre+".model "+".model ".join(blocks)+".ends "+end)
assert len(params)==8

def probe(cell, swap):
    count = 2 if cell=="inv" else 4
    sub = "a 0 0 vdd vdd out" if count==2 else "a vdd 0 0 vdd vdd out"
    cap = "181.284" if count==2 else "166.636"
    defs = "".join(".param "+s+"=0\n" for s in sorted(params))
    files = [Path(k+"-swap.spice") if swap else data/(k+".spice") for k in "np"]
    defs += "".join('.include "' + str(f) + '"\n' for f in files+[data/(cell+".spice")])
    deck = f"""Boundary test
.option scale=1u
.temp 25
{defs}Vdd vdd 0 1.8
Xcell {sub} sky130_fd_sc_hd__{cell}_1
Cext out 0 {cap}f
Vsig a 0 0
.control
op
showmod : lmin lmax wmin wmax
quit
.endc
.end
"""
    out = subprocess.check_output(["ngspice","-n","-b"],input=deck,text=True)
    found = {}
    for group in out.split(" BSIM4v5 models ")[1:]:
        rows = [s.split() for s in group.splitlines() if s.split()]
        assert [r[0] for r in rows[1:6]] == ["model","lmin","lmax","wmin","wmax"]
        for col in zip(*rows[1:6]):
            if col[0]=="model":
                continue
            x = int(re.match(r"xcell\.x(\d+):",col[0]).group(1))
            assert x not in found
            mapkey = ("np" if count==2 else "ppnn")[x]
            found[x] = models[mapkey,tuple(map(F,col[1:]))]
    n,p = ("n89","p80") if swap else ("n98","p89")
    assert [found[i] for i in range(count)]==([n,p] if count==2 else [p,p,n,n])
    print("ngspice 47",cell,"swapped" if swap else "as supplied",sorted(found.items()))

for cell in ("inv","nand2"):
    probe(cell,False)
    probe(cell,True)
print("PASS ngspice 47 bins")
