load boltz_wt_vs_block1_seed11.pdb, ov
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
