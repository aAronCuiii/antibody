# csv_07_ctacgtctcaccctca_e19_b  cutoff=8.0Å
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/csv_07_ctacgtctcaccctca_e19_b/fold_csv_07_ctacgtctcaccctca_e19_b_model_0.cif, csv_07_ctacgtctcaccctca_e19_b
hide everything
show cartoon
color grey80
select paratope_VH, csv_07_ctacgtctcaccctca_e19_b and chain A and resi 26+27+28+29+30+31+55+56+57+58+59+74+75+100+101+102+103
color red, paratope_VH
select paratope_VL, csv_07_ctacgtctcaccctca_e19_b and chain B and resi 31+97+98
color green, paratope_VL
select epitope_VH, csv_07_ctacgtctcaccctca_e19_b and chain C and resi 33+34+35+40+41+42+43+51+52+56+57+66+67+68+69+70+71+72+73+149+150+151+152+153+162+163+164+165+166+167
color salmon, epitope_VH
select epitope_VL, csv_07_ctacgtctcaccctca_e19_b and chain C and resi 60+61+62+63+64+65
color palegreen, epitope_VL
select all_epitope, epitope_VH or epitope_VL
zoom all_epitope
set cartoon_transparency, 0.3
set cartoon_transparency, 0.1, (chain C)
deselect
