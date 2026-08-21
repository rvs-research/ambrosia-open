# Amb a 1 (P27759) blocking-antibody target patches
load ../data/raw/af_models/AF-P27759.pdb, amba1
hide everything
show surface, amba1 and resi 26-396
color grey80, amba1
select target1, amba1 and resi 90+93+95+96+99+101+102
color red, target1
select target2, amba1 and resi 358+360+361+362+363+364+366+367
color orange, target2
select target3, amba1 and resi 316+318+346+347+348+349+351
color yellow, target3
select target4, amba1 and resi 290+291+316+320+346+347+348+349
color green, target4
select target5, amba1 and resi 92+122+124+126+145+147+170+387
color cyan, target5
select target6, amba1 and resi 170+172+173+193+214+216+217+240
color magenta, target6
set transparency, 0.1
bg_color white
orient
