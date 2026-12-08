# PyMOL script to inspect AlphaFold 3D structures and YPGly suppressor missense sites (21-strain dataset)
bg_color white
set cartoon_fancy_helices, 1
load alphafold_pdb/AF-P39960-F1-model_v6.pdb, BEM2
spectrum b, blue_white_red, BEM2, minimum=50, maximum=95
select BEM2_mut, BEM2 and resi 2048
show sticks, BEM2_mut
show spheres, BEM2_mut and name CA
color magenta, BEM2_mut
label BEM2_mut and name CA, "BEM2 p.Tyr2048Cys (pLDDT=88.8)"
load alphafold_pdb/AF-P25042-F1-model_v6.pdb, ROX1
spectrum b, blue_white_red, ROX1, minimum=50, maximum=95
select ROX1_mut, ROX1 and resi 75
show sticks, ROX1_mut
show spheres, ROX1_mut and name CA
color magenta, ROX1_mut
label ROX1_mut and name CA, "ROX1 p.His75Asn (pLDDT=98.3)"
load alphafold_pdb/AF-P07252-F1-model_v6.pdb, CBP1
spectrum b, blue_white_red, CBP1, minimum=50, maximum=95
select CBP1_mut, CBP1 and resi 199
show sticks, CBP1_mut
show spheres, CBP1_mut and name CA
color magenta, CBP1_mut
label CBP1_mut and name CA, "CBP1 p.Asp199Tyr (pLDDT=89.9)"
load alphafold_pdb/AF-P47104-F1-model_v6.pdb, RAV1
spectrum b, blue_white_red, RAV1, minimum=50, maximum=95
select RAV1_mut, RAV1 and resi 322
show sticks, RAV1_mut
show spheres, RAV1_mut and name CA
color magenta, RAV1_mut
label RAV1_mut and name CA, "RAV1 p.Thr322Asn (pLDDT=61.1)"
load alphafold_pdb/AF-Q12236-F1-model_v6.pdb, PKH2
spectrum b, blue_white_red, PKH2, minimum=50, maximum=95
select PKH2_mut, PKH2 and resi 511
show sticks, PKH2_mut
show spheres, PKH2_mut and name CA
color magenta, PKH2_mut
label PKH2_mut and name CA, "PKH2 p.His511Asp (pLDDT=39.0)"
load alphafold_pdb/AF-P43573-F1-model_v6.pdb, BUD27
spectrum b, blue_white_red, BUD27, minimum=50, maximum=95
select BUD27_mut, BUD27 and resi 529
show sticks, BUD27_mut
show spheres, BUD27_mut and name CA
color magenta, BUD27_mut
label BUD27_mut and name CA, "BUD27 p.Thr529Ile (pLDDT=34.9)"
grid_mode, 1
zoom
