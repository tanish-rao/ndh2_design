"""Compare WT vs block1 (9 substitutions): Boltz co-folds (FAD+NADH, 3 seeds) and ESMFold v1 apo.
Noise floor = WT-vs-WT between seeds; a mutant effect is only meaningful if it exceeds it."""
import json, itertools, glob, os, sys
import numpy as np
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'results')
MUT = [209,216,224,250,286,325,331,333,354]
SEEDS = [11,22,33]

def parse(pdb):
    prot, lig = {}, {}
    for l in open(pdb):
        if not l.startswith(('ATOM','HETATM')): continue
        n, res, ch, i = l[12:16].strip(), l[17:20].strip(), l[21], int(l[22:26])
        xyz = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])]); b = float(l[60:66])
        if l.startswith('ATOM'): prot.setdefault(i, {})[n] = (xyz, b)
        else: lig.setdefault(ch, {})[n] = xyz
    return prot, lig

def ca(p): return np.array([p[i]['CA'][0] for i in sorted(p)])
def kabsch(P, Q, w=None):
    pc, qc = P.mean(0), Q.mean(0); H = (P-pc).T @ (Q-qc); U,_,Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T@U.T)); D = np.diag([1,1,d]); Rm = Vt.T@D@U.T
    return Rm, pc, qc
def apply(X, T): Rm, pc, qc = T; return (X-pc)@Rm.T + qc
def rmsd(A,B): return float(np.sqrt(((A-B)**2).sum(1).mean()))

def pocket(p, lig, cut=6.0):
    L = np.array([x for ch in lig.values() for x in ch.values()])
    out = []
    for i in sorted(p):
        c = p[i]['CA'][0]
        if (np.linalg.norm(L-c, axis=1) < cut+4).any(): out.append(i)  # CA within cut+4 of any ligand atom
    return out

def metrics(a, b):
    """a=reference model, b=other. returns dict of structural differences after global CA superposition."""
    pa, la = a; pb, lb = b
    T = kabsch(ca(pb), ca(pa)); out = {}
    out['ca_rmsd_all'] = rmsd(ca(pa), apply(ca(pb), T))
    # core = exclude residues whose own displacement is large (iterative trim) -> robust to flexible tails
    d = np.linalg.norm(ca(pa)-apply(ca(pb), T), axis=1)
    out['ca_rmsd_median_resid'] = float(np.median(d))
    idx = sorted(pa)
    out['disp_at_sites'] = {m: float(d[idx.index(m)]) for m in MUT}
    out['mean_disp_sites'] = float(np.mean([d[idx.index(m)] for m in MUT]))
    blk = [idx.index(i) for i in range(200,362)]
    out['ca_rmsd_block_region'] = float(np.sqrt((d[blk]**2).mean()))
    if la and lb:
        pk = pocket(pa, la); k = [idx.index(i) for i in pk]
        out['n_pocket_res'] = len(pk); out['ca_rmsd_pocket'] = float(np.sqrt((d[k]**2).mean()))
        for ch, nm in (('B','FAD'),('C','NADH')):
            A = np.array([la[ch][n] for n in sorted(la[ch]) if n in lb[ch]]); B = np.array([lb[ch][n] for n in sorted(la[ch]) if n in lb[ch]])
            out[f'{nm}_rmsd_after_prot_fit'] = rmsd(A, apply(B, T))
    return out

def c4n5(lig): return float(np.linalg.norm(lig['C']['C4N'] - lig['B']['N5']))

def load_boltz(name, seed):
    f = glob.glob(f'{R}/boltz_seed{seed}/boltz_results_{name}/predictions/{name}/{name}_model_0.pdb')
    if not f: return None
    conf = json.load(open(f[0].replace(f'{name}_model_0.pdb', f'confidence_{name}_model_0.json')))
    return parse(f[0]), conf

def per_res_plddt(p): return {i: p[i]['CA'][1] for i in p}

def main():
    out = {'boltz': {}, 'esmfold': {}}
    B = {n: {s: load_boltz(n, s) for s in SEEDS} for n in ('wt','block1')}
    miss = [(n,s) for n in B for s in SEEDS if B[n][s] is None]
    if miss: print('missing boltz:', miss)
    rows = []
    for n in B:
        for s in SEEDS:
            if B[n][s]:
                (p,l),c = B[n][s]
                rows.append((n,s,c['ligand_iptm'],c['complex_plddt'],c4n5(l)))
    print('\nBOLTZ per model: name seed ligand_iptm complex_plddt C4N->N5(A)')
    for r in rows: print('  %-7s %d  %.3f  %.3f  %.2f'%r)
    def grp(n, k): return [r[k] for r in rows if r[0]==n]
    for k,lab in ((2,'ligand_iptm'),(3,'complex_plddt'),(4,'C4->N5 A')):
        w, m = grp('wt',k), grp('block1',k)
        if w and m: print(f'  {lab:14s} WT {np.mean(w):.3f}+/-{np.std(w):.3f}  block1 {np.mean(m):.3f}+/-{np.std(m):.3f}  delta {np.mean(m)-np.mean(w):+.3f}')
    # noise floor (WT seed vs WT seed) vs mutant effect (matched seed, and all pairs)
    noise, eff = [], []
    for s1, s2 in itertools.combinations(SEEDS, 2):
        if B['wt'][s1] and B['wt'][s2]: noise.append(metrics(B['wt'][s1][0], B['wt'][s2][0]))
    for s1 in SEEDS:
        for s2 in SEEDS:
            if B['wt'][s1] and B['block1'][s2]: eff.append(metrics(B['wt'][s1][0], B['block1'][s2][0]))
    keys = ['ca_rmsd_all','ca_rmsd_median_resid','ca_rmsd_block_region','ca_rmsd_pocket','mean_disp_sites','FAD_rmsd_after_prot_fit','NADH_rmsd_after_prot_fit']
    print('\nBOLTZ structural difference (A): WT-vs-WT (noise floor) vs WT-vs-block1')
    for k in keys:
        nv = [x[k] for x in noise if k in x]; ev = [x[k] for x in eff if k in x]
        if nv and ev: print(f'  {k:26s} noise {np.mean(nv):.2f} (max {np.max(nv):.2f})   WT-vs-block1 {np.mean(ev):.2f} (range {np.min(ev):.2f}-{np.max(ev):.2f})')
    if eff:
        print('\n  per-site CA displacement WT vs block1 (A, mean over 9 seed pairs) | noise floor:')
        for m in MUT: print(f'    {m}: {np.mean([x["disp_at_sites"][m] for x in eff]):.2f} | {np.mean([x["disp_at_sites"][m] for x in noise]):.2f}')
        # local pLDDT at sites
        print('  pLDDT at substituted sites (WT -> block1, Boltz mean over seeds):')
        for m in MUT:
            w = np.mean([per_res_plddt(B['wt'][s][0][0])[m] for s in SEEDS if B['wt'][s]]); b = np.mean([per_res_plddt(B['block1'][s][0][0])[m] for s in SEEDS if B['block1'][s]])
            print(f'    {m}: {w:.1f} -> {b:.1f}')
    # ESMFold
    ew = f'{R}/esmfold/wt_1-422.pdb'; eb = f'{R}/esmfold/block1_1-422.pdb'
    if os.path.exists(ew) and os.path.exists(eb):
        a, b = parse(ew), parse(eb); m = metrics((a[0], {}), (b[0], {}))
        mp = lambda p: np.mean([p[i]['CA'][1] for i in p]); 
        print('\nESMFOLD v1 (apo): CA RMSD all %.2f  median per-res %.2f  block-region RMSD %.2f  mean site disp %.2f'%(m['ca_rmsd_all'],m['ca_rmsd_median_resid'],m['ca_rmsd_block_region'],m['mean_disp_sites']))
        print('  mean pLDDT WT %.1f  block1 %.1f | block region 200-361: WT %.1f block1 %.1f'%(mp(a[0]),mp(b[0]),np.mean([a[0][i]['CA'][1] for i in range(200,362)]),np.mean([b[0][i]['CA'][1] for i in range(200,362)])))
        print('  pLDDT at sites WT->block1: '+', '.join(f'{x}:{a[0][x]["CA"][1]:.0f}->{b[0][x]["CA"][1]:.0f}' for x in MUT))
    else: print('\nESMFold outputs not found yet')
main()
