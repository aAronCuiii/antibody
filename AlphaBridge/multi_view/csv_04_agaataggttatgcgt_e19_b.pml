# csv_04_agaataggttatgcgt_e19_b  cutoff=8.0Å
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/csv_04_agaataggttatgcgt_e19_b/fold_csv_04_agaataggttatgcgt_e19_b_model_0.cif, csv_04_agaataggttatgcgt_e19_b
hide everything
show cartoon
color grey80
select paratope_VH, csv_04_agaataggttatgcgt_e19_b and chain A and resi 31+54+55+56+57+58+71+72+73+74+100+101+102+103
color red, paratope_VH
select paratope_VL, csv_04_agaataggttatgcgt_e19_b and chain B and resi 31+97
color green, paratope_VL
select epitope_VH, csv_04_agaataggttatgcgt_e19_b and chain C and resi 35+36+37+47+51+52+53+63+64+65+66+71+72+73+150+165+166+167
color salmon, epitope_VH
select epitope_VL, csv_04_agaataggttatgcgt_e19_b and chain C and resi 39+40+41+42+43+56
color palegreen, epitope_VL
select epitope_both, csv_04_agaataggttatgcgt_e19_b and chain C and resi 38
color purple, epitope_both
select all_epitope, epitope_VH or epitope_VL or epitope_both
zoom all_epitope
set cartoon_transparency, 0.3
set cartoon_transparency, 0.1, (chain C)
deselect
