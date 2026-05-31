# csv_01_aatcggtgtgcatcta_e38_b  cutoff=8.0Å
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/csv_01_aatcggtgtgcatcta_e38_b/fold_csv_01_aatcggtgtgcatcta_e38_b_model_0.cif, ab_01
hide everything
show cartoon
color grey80
select paratope_VH, ab_01 and chain A and resi 32+56+57+58+104+105
color red, paratope_VH
select paratope_VL, ab_01 and chain B and resi 30+31+52+92+93+94
color green, paratope_VL
select epitope_VH, ab_01 and chain C and resi 45+52+53+54+58+59+60+61+62
color salmon, epitope_VH
select epitope_VL, ab_01 and chain C and resi 36+37+38+39+40+41+162+163+164+165
color palegreen, epitope_VL
select all_epitope, epitope_VH or epitope_VL
zoom all_epitope
set cartoon_transparency, 0.3
set cartoon_transparency, 0.1, (chain C)
deselect
