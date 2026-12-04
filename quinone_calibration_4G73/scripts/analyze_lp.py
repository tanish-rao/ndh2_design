"""Where does Boltz put the quinone in L. plantarum Ndh2, relative to the 4G73 crystal quinone?
Superimpose on FAD (same CCD atom names in both) -> compare in the yeast frame. Also list contacting residues
and overlap with Porokhin et al. 2024 regions (320-322, 353-355, 381-390)."""
import glob, json, os, re
import numpy as np
from Bio.PDB import PDBParser
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
HEAD = ["C1","C1M","C2","O2","C3","O3","C3M","C4","O4","C4M","C5","O5","C6","C7"]
ISO = {"N1","C2","O2","N3","C4","O4","C4X","N5","C5X","C6","C7","C7M","C8","C8M","C9","C9A","N10","C10"}
PAPER = set(range(320,323)) | set(range(353,356)) | set(range(381,391))
P = PDBParser(QUIET=True)
x = P.get_structure("x", f"{ROOT}/inputs/4G73.pdb")[0]
def res(ch, name, seq=None):
    for r in ch:
        if r.get_resname()==name and (seq is None or r.id[1]==seq): return r
xfad = {k: res(x[k], "FAD") for k in "AB"}
xq = {"A": res(x["A"], "UQ5", 604), "B": res(x["B"], "UQ5", 605)}

def kabsch(P_, Q_):
    pc, qc = P_.mean(0), Q_.mean(0); H = (P_-pc).T @ (Q_-qc)
    U, S, Vt = np.linalg.svd(H); d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1,1,d]) @ U.T
    return R, qc - R @ pc          # x_new = R @ x + t

rows = []
for pdb in sorted(glob.glob(f"{ROOT}/results/boltz_lp_*_seed*/**/lp_*_model_*.pdb", recursive=True)):
    m = re.search(r"boltz_(lp_\w+?)_seed(\d+)", pdb); name, seed = m.group(1), int(m.group(2))
    mi = int(re.search(r"model_(\d+)", pdb).group(1)); is_uq = "uq5" in name
    pm = P.get_structure("p", pdb)[0]
    fad = res(pm["B"], "LIG"); q = res(pm["C"], "LIG")
    names = [a.get_name() for a in fad if a.get_name() in xfad["A"]]
    best = None
    for k in "AB":
        Pm = np.array([fad[n].coord for n in names]); Qx = np.array([xfad[k][n].coord for n in names])
        R, t = kabsch(Pm, Qx); rms = float(np.sqrt(((Pm@R.T+t-Qx)**2).sum(1).mean()))
        if best is None or rms < best[0]: best = (rms, R, t, k)
    rms, R, t, k = best
    qa = {a.get_name(): R @ a.coord + t for a in q}
    allq = np.array(list(qa.values()))
    rk = np.array([R @ fad[n].coord + t for n in ISO if n in fad]); rc = rk.mean(0)
    nrm = np.linalg.svd(rk-rc)[2][2]
    xrk = np.array([xfad[k][n].coord for n in ISO if n in xfad[k]]); xrc = xrk.mean(0); xn = np.linalg.svd(xrk-xrc)[2][2]
    xh = np.array([a.coord for a in xq[k]]); xhc = np.array([xq[k][n].coord for n in HEAD]).mean(0)
    # quinone ring centroid (6 ring atoms for UQ5; whole molecule for DHNA, 14 heavy atoms)
    ring_names = ["C1","C2","C3","C4","C5","C6"] if is_uq else None
    qc = np.mean([qa[n] for n in ring_names], 0) if is_uq else allq.mean(0)
    row = dict(name=name, seed=seed, model=mi, fad_rms=round(rms,2), xtal_site=k,
               q_to_flavin=round(float(np.linalg.norm(allq[:,None]-rk[None],axis=-1).min()),2),
               face=round(float(np.dot(qc-xrc, xn)*np.sign(np.dot(xhc-xrc, xn))),1),   # + = same face as crystal quinone
               centroid_to_xtal_quinone=round(float(np.linalg.norm(qc-xhc)),2))
    if is_uq:
        h = np.array([qa[n] for n in HEAD]); xr = np.array([xq[k][n].coord for n in HEAD])
        row["head_rmsd"] = round(float(np.sqrt(((h-xr)**2).sum(1).mean())),2)
    pa = [(r.id[1], a.coord) for r in pm["A"] for a in r if a.element != "H"]
    near = sorted({i for i,c in pa if np.linalg.norm(c-np.array([a.coord for a in q])[:,None],axis=-1).min() < 4.5}) if False else None
    qraw = np.array([a.coord for a in q])
    near = sorted({i for i,c in pa if np.linalg.norm(qraw - c, axis=1).min() < 4.5})
    row["contacts"] = near; row["paper_overlap"] = sorted(set(near) & PAPER)
    c = json.load(open(os.path.join(os.path.dirname(pdb), f"confidence_{os.path.basename(pdb)[:-4]}.json")))
    row["iptm"] = round(c.get("iptm", float("nan")), 3)
    rows.append(row)
json.dump(rows, open(f"{ROOT}/results/lp_summary.json","w"), indent=1)
for n in sorted({r["name"] for r in rows}):
    rr = [r for r in rows if r["name"]==n]; g = lambda key: np.array([r[key] for r in rr])
    print(f"\n== {n} ({len(rr)} models) iptm {g('iptm').mean():.2f}")
    print(f"  quinone-flavin min dist: median {np.median(g('q_to_flavin')):.1f} A (range {g('q_to_flavin').min():.1f}-{g('q_to_flavin').max():.1f}); same face as crystal: {(g('face')>0).sum()}/{len(rr)}")
    print(f"  centroid distance to crystal quinone: median {np.median(g('centroid_to_xtal_quinone')):.1f} A (range {g('centroid_to_xtal_quinone').min():.1f}-{g('centroid_to_xtal_quinone').max():.1f})")
    if "uq5" in n: print(f"  head RMSD to crystal: median {np.median(g('head_rmsd')):.1f} (range {g('head_rmsd').min():.1f}-{g('head_rmsd').max():.1f}); <3A {(g('head_rmsd')<3).sum()}/{len(rr)}")
    from collections import Counter
    cnt = Counter(i for r in rr for i in r["contacts"])
    print("  residues contacting quinone in >=80% of models:", sorted(i for i,c in cnt.items() if c >= 0.8*len(rr)))
    print("  paper-region residues contacted (any model):", sorted({i for r in rr for i in r["paper_overlap"]}))
