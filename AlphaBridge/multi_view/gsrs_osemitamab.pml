# gsrs_osemitamab  cutoff=8.0Å
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/gsrs_osemitamab/fold_osemitamab_model_0.cif, gsrs_osemitamab
hide everything
show cartoon
color grey80
select paratope_VH, gsrs_osemitamab and chain A and resi 28+29+30+31+32+33+50+51+52+53+54+55+56+57+58+59+99+100+101+102+103
color red, paratope_VH
select paratope_VL, gsrs_osemitamab and chain B and resi 1+98+99+100+101
color green, paratope_VL
select epitope_VH, gsrs_osemitamab and chain C and resi 38+39+40+41+42+43+56+57+58
color salmon, epitope_VH
select epitope_VL, gsrs_osemitamab and chain C and resi 162+163+164+165+166
color palegreen, epitope_VL
select all_epitope, epitope_VH or epitope_VL
zoom all_epitope
set cartoon_transparency, 0.3
set cartoon_transparency, 0.1, (chain C)
deselect
