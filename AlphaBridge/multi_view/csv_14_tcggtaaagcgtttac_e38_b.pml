# csv_14_tcggtaaagcgtttac_e38_b  cutoff=8.0Å
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/csv_14_tcggtaaagcgtttac_e38_b/fold_csv_14_tcggtaaagcgtttac_e38_b_model_0.cif, csv_14_tcggtaaagcgtttac_e38_b
hide everything
show cartoon
color grey80
select paratope_VH, csv_14_tcggtaaagcgtttac_e38_b and chain A and resi 25+26+27+28+54+75+76+77+100+101+102+103+104+105+106
color red, paratope_VH
select paratope_VL, csv_14_tcggtaaagcgtttac_e38_b and chain B and resi 31+50+51+52+53
color green, paratope_VL
select epitope_VH, csv_14_tcggtaaagcgtttac_e38_b and chain C and resi 33+34+35+36+37+54+67+68+69+70+71+72+73+74+146+147+165+166+167
color salmon, epitope_VH
select epitope_VL, csv_14_tcggtaaagcgtttac_e38_b and chain C and resi 150+151+152+153+154
color palegreen, epitope_VL
select all_epitope, epitope_VH or epitope_VL
zoom all_epitope
set cartoon_transparency, 0.3
set cartoon_transparency, 0.1, (chain C)
deselect
