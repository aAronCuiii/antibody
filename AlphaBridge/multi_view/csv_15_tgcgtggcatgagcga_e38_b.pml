# csv_15_tgcgtggcatgagcga_e38_b  cutoff=8.0Å
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/csv_15_tgcgtggcatgagcga_e38_b/fold_csv_15_tgcgtggcatgagcga_e38_b_model_0.cif, csv_15_tgcgtggcatgagcga_e38_b
hide everything
show cartoon
color grey80
select paratope_VH, csv_15_tgcgtggcatgagcga_e38_b and chain A and resi 56+57+58+59+101
color red, paratope_VH
select paratope_VL, csv_15_tgcgtggcatgagcga_e38_b and chain B and resi 27+28+29+30+66+67+68+69+70+93+94
color green, paratope_VL
select epitope_VH, csv_15_tgcgtggcatgagcga_e38_b and chain C and resi 38+154+155+156+157
color salmon, epitope_VH
select epitope_VL, csv_15_tgcgtggcatgagcga_e38_b and chain C and resi 47+52+66+67+71+72+73+146+147+148+149+150+151+152
color palegreen, epitope_VL
select epitope_both, csv_15_tgcgtggcatgagcga_e38_b and chain C and resi 153
color purple, epitope_both
select all_epitope, epitope_VH or epitope_VL or epitope_both
zoom all_epitope
set cartoon_transparency, 0.3
set cartoon_transparency, 0.1, (chain C)
deselect
