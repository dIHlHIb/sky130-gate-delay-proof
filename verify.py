"""Rebuild the proofs from the checked source tree. No saved result is an input."""
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import math
import os
import re
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
FILES = set("""README.md SOURCES.md DEVICE.md PROOF.md VOLTAGE.md NOTICE LICENSE
verify.py probe.py voltage.cpp inverter.cpp nand.cpp equilibrium.cpp
interval.hpp bsim.hpp cv.hpp stack.hpp timing.hpp
data/LICENSE data/n.spice data/p.spice data/inv.spice data/nand2.spice
data/inv.json data/nand2.json data/common.json data/base.json""".split())
if not __debug__:
    raise SystemExit("Assertions required")

def inventory():
    manifest = ROOT / "SHA256SUMS"
    assert manifest.is_file() and not manifest.is_symlink()
    wanted = {}
    for line in manifest.read_text().splitlines():
        digest, name = re.fullmatch(r"([0-9a-f]{64})  ((?:data/)?[A-Za-z0-9][\w.-]*)", line).groups()
        assert name not in wanted and name != manifest.name
        wanted[name] = digest
    assert wanted.keys() == FILES, "Unexpected manifest contents"
    actual = {}
    for f in ROOT.rglob("*"):
        if f.relative_to(ROOT).parts[0] in (".git", "cell-tool"):  # Git's own folder; cell-tool has its own manifest and replay
            continue
        if f.is_symlink() or (f != DATA and not f.is_file()):
            raise SystemExit("Unexpected entry " + str(f.relative_to(ROOT)))
        if f != manifest and f != DATA:
            actual[f.relative_to(ROOT).as_posix()] = f
    if set(wanted) != set(actual):
        raise SystemExit("Inventory mismatch " + str(sorted(wanted.keys() ^ actual.keys())))
    for name, f in actual.items():
        if sha256(f.read_bytes()).hexdigest() != wanted[name]:
            raise SystemExit("Digest mismatch " + name)
    print("Matched", len(wanted), "files", flush=True)

def forgeries(work):
    # Each test invokes this same entry point on an otherwise intact copy.
    # Check the particular rejection, so a compiler failure cannot pass a test.
    cases = [
        ("results/inv0.25.log", "delay = 5.2300e-10 targ= 6.31e-10 trig= 1.08e-10"),
        ("results/wrap_nand2.log", "delay = 8.628026e-10\ndelay = 7.610000e-10"),
        ("results/inverter.txt", "inv delay [522,523] width 1 ps\nPASS inv nominal"),
        ("results/nand.txt", "N margins 1 1 1\nnand2 delay [755,765] width 10 ps\nchecks 21241 seconds 3"),
        ("voltage.log", "Voltage delay [522.22,522.23] ps, 2056 post steps\nPASS voltage\nALL PROOFS REGENERATED")]
    copy = work / "trial"
    for name in FILES | {"SHA256SUMS"}:
        (copy/name).parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(ROOT/name,copy/name)
    for name, text in cases:
        target = copy/name
        target.parent.mkdir(exist_ok=True)
        target.write_text(text+"\n")
        trial = subprocess.run([sys.executable,"-I","-B","verify.py"], cwd=copy,
                               text=True,capture_output=True,timeout=10)
        reason = "Unexpected entry results" if "/" in name else "Inventory mismatch ['voltage.log']"
        assert trial.returncode==1 and trial.stderr.strip()==reason and trial.stdout=="",trial
        print("Rejected",name,flush=True)
        target.unlink()
        if target.parent!=copy:
            target.parent.rmdir()

def obj(name):
    return json.loads((DATA / (name + ".json")).read_text(), parse_float=F)

def schematic():
    c, base = obj("common"), obj("base")
    assert c["time_unit"] == "1ns" and c["comp_attribute,capacitive_load_unit"] == [1, "pf"]
    axes = c["lu_table_template,del_1_7_7"]
    assert (axes["variable_1"], axes["variable_2"]) == ("input_net_transition", "total_output_net_capacitance")
    for direction in ["rise", "fall"]:
        for part, v in [("slew_lower",20), ("slew_upper",80), ("input",50), ("output",50)]:
            assert c[part + "_threshold_pct_" + direction] == v
    corner = base["operating_conditions,tt_025C_1v80"]
    assert corner["temperature"] == 25 and corner["voltage"] == F("1.8")
    w = base["normalized_driver_waveform,driver_waveform_template"]
    assert w["index_2"] == [0, F("0.5"), 1] and w["index_1"][0] == F(".01")
    assert w["values"][0] == [0, F(".0083333333"), F(".016666667")]
    x = "a_113_47#"
    cases = [
        ("inv", "A", [("VGND","A","Y","VNB"), ("VPWR","A","Y","VPB")],
         "67.8883 181.284 239.6302 616.8033"),
        ("nand2", "A B", [("Y","A","VPWR","VPB"), ("VPWR","B","Y","VPB"),
                           ("VGND","B",x,"VNB"), (x,"A","Y","VNB")],
         "63.2852 166.636 337.9392 862.8026")]
    for cell, pins, nodes, ref in cases:
        lines = [s.split() for s in (DATA / (cell+".spice")).read_text().splitlines()
                 if s.strip() and not s.startswith("*")]
        assert lines[0] == (".subckt sky130_fd_sc_hd__"+cell+"_1 "+pins+" VGND VNB VPB VPWR Y").split()
        assert lines[-1] == [".ends"] and len(lines) == len(nodes)+2
        for i, row in enumerate(nodes):
            kind = ("nfet_01v8 w=650000u" if row[-1] == "VNB" else "pfet_01v8_hvt w=1e+06u")
            assert lines[i+1] == [f"X{i}", *row, *("sky130_fd_pr__"+kind+" l=150000u").split()]
        arcs = obj(cell)["pin,Y"]["timing"]
        arc, = [a for a in (arcs if isinstance(arcs, list) else [arcs]) if a["related_pin"]=="A"]
        assert arc["timing_sense"]=="negative_unate" and arc["timing_type"]=="combinational"
        t = arc["cell_fall,del_1_7_7"]
        assert t["index_1"][0]==F(".01") and len(t["index_2"])==7
        assert [v*1000 for v in t["index_2"][-2:]+t["values"][0][-2:]] == list(map(F,ref.split()))

KEYS = """vth0 k1 k2 k3 k3b dvt0 dvt1 dvt2 dvt0w dvt1w dvt2w dsub lpe0 lpeb
cdscd cit voff nfactor eta0 etab u0 ua ub uc vsat a0 ags a2 keta dwg dwb pclm
pdiblc1 pdiblc2 pdiblcb drout pscbe1 pscbe2 delta rdsw prwb prwg alpha0 alpha1
beta0 agidl bgidl egidl cgso cgdo cgbo cgdl cgsl clc cle cf ckappas acde moin
noff voffcv kt1 kt2 at ute ua1 ub1 uc1 cjswgs pbswgs mjswgs tcjswg tpbswg""".split()

def assumptions(d, p):
    zeros = """mobmod igcmod igbmod rdsmod rgatemod trnqsmod acnqsmod tempmod geomod
    xl xw ll lw lwl wl ww wwl llc lwc lwlc wlc wwc wwlc dwc dtox w0 minv dvtp0 phin
    cdsc cdscb ud up vtl a1 b0 b1 fprout pvag pdits lambda rdswmin xpart kt1l prt tvoff""".split()
    fixed = dict(capmod=2,level=54,version="4.5",binunit=2,ngate="1e23",ndep="1.7e17",
                 nsd="1e20",epsrox="3.9",xj="1.5e-7",tnom=30,vbm=-3,wr=1,rbodymod=1,
                 diomod=1,rbpb=50,rbps=50,rbpd=50,rbsb=50,rbdb=50,gbmin="1e-12",
                 cgidl=300 if p else ".5",permod=1,njs="1.2556" if p else "1.2928",ijthsfwd=".1")
    for k, v in {**dict.fromkeys(zeros, 0), **fixed}.items():
        assert d[k] == F(v), k
    assert d["toxe"] == d["toxm"]
    assert not set("vfb dwj toxp njd jswgd cjswgd pbswgd mjswgd ckappad ijthdfwd".split()) & d.keys()
    assert d["cgdo"]==d["cgso"] and d["cgdl"]==d["cgsl"]
    assert 0 <= d["cjsws"]*(1-5*d["tcjsw"])*10**9 < F(".096" if p else ".037")
    assert 0 <= d["mjsws"]/(d["pbsws"]+5*d["tpbsw"]) < F(".37" if p else ".005")

def cards(kind):
    p = kind=="p"
    prefix = "sky130_fd_pr__" + ("pfet_01v8_hvt" if p else "nfet_01v8")
    raw = (DATA/(kind+".spice")).read_text()
    pre, *blocks = raw.split(".model ")
    assert len(blocks)==(198 if p else 180)
    assert ".subckt  "+prefix+" d g s b" in pre
    assert ".param  l = 1 w = 1 ad = 0 as = 0 pd = 0 ps = 0 nrd = 0 nrs = 0 sa = 0 sb = 0 sd = 0 mult = 1 nf = 1.0" in pre
    assert ("m"+prefix+" d g s b "+prefix+"__model "+" ".join(k+" = {"+k+"}" for k in
            "l w ad as pd ps nrd nrs sa sb sd nf".split())) in pre
    zeros = set(re.findall(r"^\.param (\w+) = 0\.0$", pre, re.M))
    for i, block in enumerate(blocks):
        title,*lines = block.splitlines()
        assert title.split() == [prefix+"__model."+str(i),kind+"mos"]
        row = {}
        for line in lines:
            if not line or line.startswith("*") or line==".ends "+prefix:
                continue
            mark,*tokens = line.split()
            assert mark=="+" and len(tokens)%3==0
            for k, eq, v in zip(tokens[::3],tokens[1::3],tokens[2::3]):
                assert eq=="=" and k not in row
                if v.startswith("{"):
                    v, slope, _ = re.fullmatch(r"\{([^{}]+?)\+(\w+)\*(\(.+\))\}",v).groups()
                    assert slope in zeros and slope.endswith("_slope_spectre")
                row[k] = F(v)
        yield i,row

def pair(kind, width):
    length, width = F(150,10**9), F(width,10**9)
    matches = [(i,d) for i,d in cards(kind)
               if d["lmin"]<=length<=d["lmax"] and d["wmin"]<=width<=d["wmax"]]
    p = kind=="p"
    assert [i for i,d in matches]==([80,89] if p else [89,98])
    (_,a),(_,b) = matches
    assert a["wmin"]==width==b["wmax"]
    propagated = {prefix+k for k in KEYS for prefix in ("","l","w","p")}
    for k in (a.keys()|b.keys())-propagated-{"wmin","wmax"}:
        assert a[k]==b[k],k
    def reduce(d):
        assumptions(d,p)
        l, w = length-2*d["lint"], width-2*d["wint"]
        v = [l,w,length-2*d["dlc"],width-2*d["dwc"],d["toxe"],d["voffl"]]
        for k in KEYS:
            v.append(d[k]+d.get("l"+k,0)/l+d.get("w"+k,0)/w+d.get("p"+k,0)/(l*w))
        assert F(".01") < v[6+KEYS.index("a2")] <= 1
        return v
    pairs = list(zip(reduce(a),reduce(b)))
    changed = sum(x!=y for x,y in pairs)
    assert changed==(34 if p else 18)
    print(kind, "closed-edge bins", [i for i,d in matches], "effective differences",changed)
    return pairs

def span(x,y):
    a,b = sorted((x,y))
    lo,hi = float(a),float(b)
    if F(lo)>a:
        lo = math.nextafter(lo,-math.inf)
    if F(hi)<b:
        hi = math.nextafter(hi,math.inf)
    assert F(lo)<=a<=b<=F(hi)
    return f"I({lo.hex()},{hi.hex()})"

def generate(work):
    s = "// Modified from SKY130 TT by joint reduction. Copyright 2020 The SkyWater PDK Authors. Apache-2.0.\n"
    s += "struct Bin { I L,W,LC,WC,tox,voffl,"+",".join(KEYS)+"; int s; };\n"
    for t,w,sign in [("n",650,1),("p",1000,-1)]:
        s += "const Bin "+t+str(w)+"={"+",\n".join(span(x,y) for x,y in pair(t,w))+","+str(sign)+"};\n"
    (work/"bins.hpp").write_text(s)

def run(work):
    generate(work)
    for src in ROOT.glob("*.*pp"):
        shutil.copyfile(src,work/src.name)
    env = {"PATH":os.environ["PATH"],"TMPDIR":str(work),"LC_ALL":"C","HOME":str(work)}
    flags = ["clang++","-std=c++20","-O2","-ffp-contract=off","-fno-fast-math","-Wall","-Wextra","-fno-modules"]
    def fresh(cmd, markers):
        out = subprocess.check_output(cmd,cwd=work,text=True,env=env)
        print(out,end="",flush=True)
        for marker in markers:
            assert out.splitlines().count(marker)==1,marker
    for prog in ["inverter","nand","equilibrium","voltage"]:
        print("Building",prog,flush=True)
        subprocess.run(flags+[prog+".cpp","-o",prog],cwd=work,env=env,check=True)
        if prog=="equilibrium":
            fresh(["./equilibrium"],["PASS inverter static existence","PASS NAND2 static existence",
                                     "Rejected unguarded DC range"])
        elif prog=="voltage":
            fresh(["./voltage",str(DATA)],["PASS voltage"])
        else:
            label = "inv" if prog=="inverter" else "nand2"
            for case in ["nominal","upper","lower"]:
                fresh(["./"+prog,case],["PASS "+label+" "+case])
    if shutil.which("ngspice",path=env["PATH"]):
        fresh([sys.executable,"-I","-B",str(ROOT/"probe.py")],["PASS ngspice 47 bins"])
    else:
        print("ngspice unavailable. Skipped the empirical check of the 47 selection.")

if __name__=="__main__":
    if len(sys.argv)!=1:
        raise SystemExit("No arguments or input logs accepted")
    inventory()
    schematic()
    assert F(2,2**17*math.factorial(17))<F("1e-19")
    assert F(2,37*3**37)*F(9,8)<F("2e-19")
    assert F(1,37*3**36)*F(9,8)<F("1e-18")
    assert F(2,16**13*math.factorial(13))<F("1e-24")
    assert 2*F(".18")**25/(25*(1-F(".18")**2))<F("1e-18")
    assert F(2,43*3**43)*F(9,8)<F("1e-20")
    with TemporaryDirectory(dir=ROOT,prefix=".build-") as d:
        forgeries(Path(d))
        run(Path(d))
    print("ALL PROOFS REGENERATED")
