# csv_11_gtagtcatcgtacggc_e38_fu1  cutoff=8.0Å
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/csv_11_gtagtcatcgtacggc_e38_fu1/fold_csv_11_gtagtcatcgtacggc_e38_fu1_model_0.cif, csv_11_gtagtcatcgtacggc_e38_fu1
hide everything
show cartoon
color grey80
select paratope_VH, csv_11_gtagtcatcgtacggc_e38_fu1 and chain A and resi 31+32+100+101
color red, paratope_VH
select paratope_VL, csv_11_gtagtcatcgtacggc_e38_fu1 and chain B and resi 30+31+32+33+52+94+95+96+97
color green, paratope_VL
select epitope_VH, csv_11_gtagtcatcgtacggc_e38_fu1 and chain C and resi 54+62+63+64+65
color salmon, epitope_VH
select epitope_VL, csv_11_gtagtcatcgtacggc_e38_fu1 and chain C and resi 35+40+41+42+43+44+45+56+57+58
color palegreen, epitope_VL
select all_epitope, epitope_VH or epitope_VL
zoom all_epitope
set cartoon_transparency, 0.3
set cartoon_transparency, 0.1, (chain C)
deselect
