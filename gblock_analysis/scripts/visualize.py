import os, glob, itertools
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
src=open('scripts/compare.py').read().replace('\nmain()\n','\n').replace("os.path.dirname(os.path.abspath(__file__))","'scripts'"); exec(src)
os.makedirs('results/overlay',exist_ok=True)
def aligned_pdb(wt,b1,out):
    """write wt as chain A (+ligands B,C) and block1 superposed onto wt as chain D (+ligands E,F)."""
    pw,lw=parse(wt); pb,lb=parse(b1); T=kabsch(ca(pb),ca(pw))
    lines=[]; n=0
    def emit(path,chmap,tf):
        nonlocal n
        for l in open(path):
            if not l.startswith(('ATOM','HETATM')): continue
            x=np.array([float(l[30:38]),float(l[38:46]),float(l[46:54])])
            if tf: x=apply(x[None],T)[0]
            n+=1
            lines.append(l[:6]+f'{n:5d}'+l[11:21]+chmap[l[21]]+l[22:30]+f'{x[0]:8.3f}{x[1]:8.3f}{x[2]:8.3f}'+l[54:])
    emit(wt,{'A':'A','B':'B','C':'C'},False); lines.append('TER\n')
    emit(b1,{'A':'D','B':'E','C':'F'},True); lines.append('END\n'); open(out,'w').writelines(lines)
B=lambda n,s: glob.glob(f'results/boltz_seed{s}/boltz_results_{n}/predictions/{n}/{n}_model_0.pdb')[0]
aligned_pdb(B('wt',11),B('block1',11),'results/overlay/boltz_wt_vs_block1_seed11.pdb')
aligned_pdb('results/esmfold/wt_1-422.pdb','results/esmfold/block1_1-422.pdb','results/overlay/esmfold_wt_vs_block1.pdb')
open('results/overlay/open_in_pymol.pml','w').write('''load boltz_wt_vs_block1_seed11.pdb, ov
hide everything
show cartoon, chain A+D
color grey70, chain A
color tv_orange, chain D
show sticks, chain B+E+C+F and not elem H
color grey40, chain B+C
color orange, chain E+F
select subs, (chain A+D) and resi 209+216+224+250+286+325+331+333+354
show sticks, subs and (name CA+CB+CG+CD+CE+NZ+OD1+ND2+OE1+NE2+CG1+CG2+CD1+CD2+OG)
show spheres, subs and name CA
set sphere_scale, 0.4
select a354, (chain A+D) and resi 354
show sticks, a354
color red, a354 and chain A
color yellow, a354 and chain D
zoom subs
''')
# per-residue displacement (Boltz, all 9 wt-vs-block1 seed pairs; noise = wt-vs-wt pairs)
def disp(a,b):
    T=kabsch(ca(b[0]),ca(a[0])); return np.linalg.norm(ca(a[0])-apply(ca(b[0]),T),axis=1)
W={s:parse(B('wt',s)) for s in SEEDS}; M={s:parse(B('block1',s)) for s in SEEDS}
eff=np.mean([disp(W[a],M[b]) for a in SEEDS for b in SEEDS],axis=0)
noi=np.mean([disp(W[a],W[b]) for a,b in itertools.combinations(SEEDS,2)],axis=0)
ew=parse('results/esmfold/wt_1-422.pdb'); eb=parse('results/esmfold/block1_1-422.pdb'); esm=disp(ew,eb)
x=np.arange(1,423)
fig,ax=plt.subplots(2,1,figsize=(11,7),gridspec_kw={'height_ratios':[3,2]})
a=ax[0]; a.axvspan(200,361,color='#ffe9c7',label='block 1 (aa 200-361)')
a.plot(x,noi,color='0.6',lw=1,label='Boltz noise floor (WT vs WT)')
a.plot(x,eff,color='#d95f02',lw=1.3,label='Boltz WT vs block 1')
a.plot(x,esm,color='#1b7837',lw=1,alpha=.8,label='ESMFold WT vs block 1')
for m in MUT: a.axvline(m,color='k',lw=.5,ls=':')
a.annotate('A354G\n~1.5 Å',(354,eff[353]),(372,2.6),arrowprops=dict(arrowstyle='->'),fontsize=9)
a.set_ylabel('CA displacement (Å)'); a.set_xlabel('residue'); a.legend(fontsize=8,loc='upper left'); a.set_title('Where block 1 differs from wild type (dotted lines = the 9 substitutions)')
# backbone trace colored by displacement
c=ca(W[11][0]); c=c-c.mean(0)
b=ax[1]; b.axis('off'); b.remove()
ax3=fig.add_subplot(2,1,2,projection='3d')
for i in range(len(c)-1): ax3.plot(c[i:i+2,0],c[i:i+2,1],c[i:i+2,2],color=plt.cm.YlOrRd(min(eff[i]/1.5,1)),lw=1.5)
s=np.array([c[m-1] for m in MUT]); ax3.scatter(s[:,0],s[:,1],s[:,2],color='blue',s=25,label='9 substituted sites')
ax3.scatter(*c[353],color='red',s=70,label='A354G'); ax3.legend(fontsize=8); ax3.set_axis_off(); ax3.set_title('Boltz WT backbone, colored by displacement (yellow=0, dark red >=1.5 Å)',fontsize=9)
fig.tight_layout(); fig.savefig('results/overlay/difference_plot.png',dpi=150)
print('ok', eff[353], noi[353])
