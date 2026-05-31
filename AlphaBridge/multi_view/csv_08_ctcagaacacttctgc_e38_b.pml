# csv_08_ctcagaacacttctgc_e38_b  cutoff=8.0Å
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/csv_08_ctcagaacacttctgc_e38_b/fold_csv_08_ctcagaacacttctgc_e38_b_model_0.cif, csv_08_ctcagaacacttctgc_e38_b
hide everything
show cartoon
color grey80
select paratope_VH, csv_08_ctcagaacacttctgc_e38_b and chain A and resi 32+57+58+59+60+101+102+103+104+105+106
color red, paratope_VH
select paratope_VL, csv_08_ctcagaacacttctgc_e38_b and chain B and resi 94
color green, paratope_VL
select epitope_VH, csv_08_ctcagaacacttctgc_e38_b and chain C and resi 43+44+45+54+60+61+62+63+64+65+66+68+69+70+71+72+73
color salmon, epitope_VH
select epitope_both, csv_08_ctcagaacacttctgc_e38_b and chain C and resi 67
color purple, epitope_both
select all_epitope, epitope_VH or epitope_both
zoom all_epitope
set cartoon_transparency, 0.3
set cartoon_transparency, 0.1, (chain C)
deselect
