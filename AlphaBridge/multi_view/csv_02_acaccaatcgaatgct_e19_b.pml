# csv_02_acaccaatcgaatgct_e19_b  cutoff=8.0Å
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/csv_02_acaccaatcgaatgct_e19_b/fold_csv_02_acaccaatcgaatgct_e19_b_model_0.cif, csv_02_acaccaatcgaatgct_e19_b
hide everything
show cartoon
color grey80
select paratope_VH, csv_02_acaccaatcgaatgct_e19_b and chain A and resi 28+29+30+31+52+53+54+55+56+57+58+59+60+73+74+75+76+101+102+103
color red, paratope_VH
select paratope_VL, csv_02_acaccaatcgaatgct_e19_b and chain B and resi 97+98+99
color green, paratope_VL
select epitope_VH, csv_02_acaccaatcgaatgct_e19_b and chain C and resi 33+34+35+36+37+38+39+40+41+42+43+44+45+52+53+54+55+56+62+63+69+70+71+72+73+74+75+76+150+151+152+153+154+164+165+166+167+168+169
color salmon, epitope_VH
select epitope_VL, csv_02_acaccaatcgaatgct_e19_b and chain C and resi 64+65+66+67
color palegreen, epitope_VL
select epitope_both, csv_02_acaccaatcgaatgct_e19_b and chain C and resi 68
color purple, epitope_both
select all_epitope, epitope_VH or epitope_VL or epitope_both
zoom all_epitope
set cartoon_transparency, 0.3
set cartoon_transparency, 0.1, (chain C)
deselect
