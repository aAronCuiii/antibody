# csv_03_acagctaagactacaa_e19_b  cutoff=8.0Å
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/csv_03_acagctaagactacaa_e19_b/fold_csv_03_acagctaagactacaa_e19_b_model_0.cif, csv_03_acagctaagactacaa_e19_b
hide everything
show cartoon
color grey80
select paratope_VH, csv_03_acagctaagactacaa_e19_b and chain A and resi 27+28+29+30+31+57+75+101+102+103
color red, paratope_VH
select paratope_VL, csv_03_acagctaagactacaa_e19_b and chain B and resi 92+93+94
color green, paratope_VL
select epitope_VH, csv_03_acagctaagactacaa_e19_b and chain C and resi 35+36+37+45+52+53+54+62+63+64+71+72+73+153+165+166+167
color salmon, epitope_VH
select epitope_VL, csv_03_acagctaagactacaa_e19_b and chain C and resi 67+68
color palegreen, epitope_VL
select all_epitope, epitope_VH or epitope_VL
zoom all_epitope
set cartoon_transparency, 0.3
set cartoon_transparency, 0.1, (chain C)
deselect
