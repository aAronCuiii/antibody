# csv_06_catgacacaaactgtc_e38_fu1  cutoff=8.0Å
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/csv_06_catgacacaaactgtc_e38_fu1/fold_csv_06_catgacacaaactgtc_e38_fu1_model_0.cif, csv_06_catgacacaaactgtc_e38_fu1
hide everything
show cartoon
color grey80
select paratope_VH, csv_06_catgacacaaactgtc_e38_fu1 and chain A and resi 58+59+60+103+108
color red, paratope_VH
select paratope_VL, csv_06_catgacacaaactgtc_e38_fu1 and chain B and resi 1+93+94
color green, paratope_VL
select epitope_VH, csv_06_catgacacaaactgtc_e38_fu1 and chain C and resi 58+59+60+61+62+63+64+65+66+67
color salmon, epitope_VH
select epitope_VL, csv_06_catgacacaaactgtc_e38_fu1 and chain C and resi 41+42+43+54+55+56
color palegreen, epitope_VL
select all_epitope, epitope_VH or epitope_VL
zoom all_epitope
set cartoon_transparency, 0.3
set cartoon_transparency, 0.1, (chain C)
deselect
