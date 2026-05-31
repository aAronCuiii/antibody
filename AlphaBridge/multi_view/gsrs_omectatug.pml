# gsrs_omectatug  cutoff=8.0Å
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/gsrs_omectatug/fold_omectatug_model_0.cif, gsrs_omectatug
hide everything
show cartoon
color grey80
select paratope_VH, gsrs_omectatug and chain A and resi 1+27+28+29+30+31+32+33+55+56+57+99+100+101+102+103+104
color red, paratope_VH
select paratope_VL, gsrs_omectatug and chain B and resi 31+38+98+99
color green, paratope_VL
select epitope_VH, gsrs_omectatug and chain C and resi 38+39+40+41+42+43+52+64+65+66+67+162+163+164+165+166+167
color salmon, epitope_VH
select epitope_VL, gsrs_omectatug and chain C and resi 56+57+58
color palegreen, epitope_VL
select all_epitope, epitope_VH or epitope_VL
zoom all_epitope
set cartoon_transparency, 0.3
set cartoon_transparency, 0.1, (chain C)
deselect
