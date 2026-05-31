# gsrs_zolbetuximab  cutoff=8.0Å
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/gsrs_zolbetuximab/fold_zolbetuximab_model_0.cif, gsrs_zolbetuximab
hide everything
show cartoon
color grey80
select paratope_VH, gsrs_zolbetuximab and chain A and resi 27+28+29+30+31+32+54+55+103
color red, paratope_VH
select paratope_VL, gsrs_zolbetuximab and chain B and resi 32+33+34+35+58+59+97+98+99+100
color green, paratope_VL
select epitope_VH, gsrs_zolbetuximab and chain C and resi 40+41+42+43+44+56+57+58
color salmon, epitope_VH
select epitope_VL, gsrs_zolbetuximab and chain C and resi 71+72+73+142+143+144+145+146+147+148+149+150+162+163+164
color palegreen, epitope_VL
select epitope_both, gsrs_zolbetuximab and chain C and resi 165
color purple, epitope_both
select all_epitope, epitope_VH or epitope_VL or epitope_both
zoom all_epitope
set cartoon_transparency, 0.3
set cartoon_transparency, 0.1, (chain C)
deselect
