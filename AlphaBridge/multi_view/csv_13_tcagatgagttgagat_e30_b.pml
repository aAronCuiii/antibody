# csv_13_tcagatgagttgagat_e30_b  cutoff=8.0Å
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/csv_13_tcagatgagttgagat_e30_b/fold_csv_13_tcagatgagttgagat_e30_b_model_0.cif, csv_13_tcagatgagttgagat_e30_b
hide everything
show cartoon
color grey80
select paratope_VH, csv_13_tcagatgagttgagat_e30_b and chain A and resi 59+108+109+110+111+112+113
color red, paratope_VH
select paratope_VL, csv_13_tcagatgagttgagat_e30_b and chain B and resi 93+94+95
color green, paratope_VL
select epitope_VH, csv_13_tcagatgagttgagat_e30_b and chain C and resi 60+61+62+63+64+65+66+71
color salmon, epitope_VH
select epitope_VL, csv_13_tcagatgagttgagat_e30_b and chain C and resi 68
color palegreen, epitope_VL
select epitope_both, csv_13_tcagatgagttgagat_e30_b and chain C and resi 67
color purple, epitope_both
select all_epitope, epitope_VH or epitope_VL or epitope_both
zoom all_epitope
set cartoon_transparency, 0.3
set cartoon_transparency, 0.1, (chain C)
deselect
