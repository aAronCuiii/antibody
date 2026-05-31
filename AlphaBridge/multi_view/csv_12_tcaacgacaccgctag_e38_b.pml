# csv_12_tcaacgacaccgctag_e38_b  cutoff=8.0Å
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/csv_12_tcaacgacaccgctag_e38_b/fold_csv_12_tcaacgacaccgctag_e38_b_model_0.cif, csv_12_tcaacgacaccgctag_e38_b
hide everything
show cartoon
color grey80
select paratope_VH, csv_12_tcaacgacaccgctag_e38_b and chain A and resi 1+26+27+28+29+30+56+57+102+103+104+105+106+107+108
color red, paratope_VH
select paratope_VL, csv_12_tcaacgacaccgctag_e38_b and chain B and resi 55+56
color green, paratope_VL
select epitope_VH, csv_12_tcaacgacaccgctag_e38_b and chain C and resi 33+52+71+72+146+150+162+163+164+165+166+167
color salmon, epitope_VH
select epitope_VL, csv_12_tcaacgacaccgctag_e38_b and chain C and resi 38+39+40+41
color palegreen, epitope_VL
select all_epitope, epitope_VH or epitope_VL
zoom all_epitope
set cartoon_transparency, 0.3
set cartoon_transparency, 0.1, (chain C)
deselect
