"""Compare Boltz co-folded UQ5 against the 4G73 crystal quinone (head atoms by CCD atom name)."""
import glob, json, os, re
import numpy as np
from Bio.PDB import PDBParser, Superimposer
from Bio.Align import PairwiseAligner
from Bio.SeqUtils import seq1

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
HEAD = ["C1","C1M","C2","O2","C3","O3","C3M","C4","O4","C4M","C5","O5","C6","C7"]
ISO = {"N1","C2","O2","N3","C4","O4","C4X","N5","C5X","C6","C7","C7M","C8","C8M","C9","C9A","N10","C10"}
P = PDBParser(QUIET=True)
xtal = P.get_structure("x", f"{ROOT}/inputs/4G73.pdb")[0]

def ca_list(chain):
    return [(r.id[1], seq1(r.get_resname()), r["CA"]) for r in chain if r.id[0] == " " and "CA" in r]

def ligand(chain_or_model, resname=None, resseq=None):
    for r in chain_or_model.get_residues():
        if resname and r.get_resname() != resname: continue
        if resseq and r.id[1] != resseq: continue
        return r
xA, xB = xtal["A"], xtal["B"]
refs = {"A604": ligand(xA, "UQ5", 604), "B605": ligand(xB, "UQ5", 605)}
refhead = {k: np.array([v[n].coord for n in HEAD]) for k, v in refs.items()}
xfad = {"A": ligand(xA, "FAD"), "B": ligand(xB, "FAD")}
xring = {k: np.array([v[n].coord for n in ISO if n in v]) for k, v in xfad.items()}

rows = []
for pdb in sorted(glob.glob(f"{ROOT}/results/boltz_*_seed*/**/yeast_*_model_*.pdb", recursive=True)):
    cond = re.search(r"boltz_(\w+?)_seed(\d+)", pdb); cond, seed = cond.group(1), int(cond.group(2))
    mi = int(re.search(r"model_(\d+)", pdb).group(1))
    pm = P.get_structure("p", pdb)[0]
    pc = ca_list(pm["A"])
    best = None
    for xc in ("A", "B"):
        xl = ca_list(xtal[xc])
        al = PairwiseAligner(); al.mode = "global"; al.match_score = 2; al.mismatch_score = -1
        al.open_gap_score = -5; al.extend_gap_score = -0.5
        s1 = "".join(s for _, s, _ in pc); s2 = "".join(s for _, s, _ in xl)
        a = al.align(s1, s2)[0]
        pa, xa = [], []
        for (i0, i1), (j0, j1) in zip(*a.aligned):
            for k in range(i1 - i0):
                pa.append(pc[i0 + k][2]); xa.append(xl[j0 + k][2])
        sup = Superimposer(); sup.set_atoms(xa, pa)
        if best is None or sup.rms < best[1].rms: best = (xc, sup, len(pa))
    xc, sup, n = best
    rot, tran = sup.rotran
    lig = ligand(pm, "LIG") if False else None
    for r in pm["C"] if "C" in pm else []:
        lig = r
    ph = np.array([lig[n_].coord for n_ in HEAD]) @ rot + tran      # coords moved into crystal frame
    pcen = ph.mean(0)
    fl = ligand(pm["B"]); pr = np.array([fl[n_].coord for n_ in ISO if n_ in fl]) @ rot + tran
    row = dict(cond=cond, seed=seed, model=mi, ca_rmsd=round(sup.rms, 2), n_ca=n, xtal_chain=xc)
    for k, rh in refhead.items():
        row[f"head_rmsd_{k}"] = round(float(np.sqrt(((ph - rh) ** 2).sum(1).mean())), 2)
        row[f"centroid_{k}"] = round(float(np.linalg.norm(pcen - rh.mean(0))), 2)
    row["quinone_to_flavin_A"] = round(float(np.linalg.norm(ph[:, None] - pr[None], axis=-1).min()), 2)
    cj = os.path.join(os.path.dirname(pdb), f"confidence_{os.path.basename(pdb)[:-4]}.json")
    c = json.load(open(cj))
    row.update(iptm=round(c.get("iptm", float("nan")), 3), conf=round(c.get("confidence_score", float("nan")), 3))
    pl = c.get("chains_ptm") or {}
    rows.append(row)
json.dump(rows, open(f"{ROOT}/results/boltz_summary.json", "w"), indent=1)
import collections
for cond in ("nadh", "nonadh"):
    rr = [r for r in rows if r["cond"] == cond]
    print(f"\n== {cond}: {len(rr)} models ==")
    for k in ("A604", "B605"):
        v = np.array([r[f"head_rmsd_{k}"] for r in rr])
        print(f"vs {k}: head RMSD min {v.min():.2f} median {np.median(v):.2f} max {v.max():.2f}; <2A: {(v<2).sum()}/{len(v)}; <3A: {(v<3).sum()}/{len(v)}")
    d = np.array([r["quinone_to_flavin_A"] for r in rr])
    print(f"quinone-flavin min dist: median {np.median(d):.1f} (crystal 3.3); CA RMSD median {np.median([r['ca_rmsd'] for r in rr]):.2f}")
print("\nper-model (cond seed model | head_rmsd A604/B605 | centroid A604/B605 | q-flavin | iptm)")
for r in rows:
    print(r["cond"], r["seed"], r["model"], "|", r["head_rmsd_A604"], r["head_rmsd_B605"], "|", r["centroid_A604"], r["centroid_B605"], "|", r["quinone_to_flavin_A"], "|", r["iptm"])
