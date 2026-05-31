# csv_05_agggagtgtggcaaac_e38_fu1  cutoff=8.0Å
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/csv_05_agggagtgtggcaaac_e38_fu1/fold_csv_05_agggagtgtggcaaac_e38_fu1_model_0.cif, csv_05_agggagtgtggcaaac_e38_fu1
hide everything
show cartoon
color grey80
select paratope_VH, csv_05_agggagtgtggcaaac_e38_fu1 and chain A and resi 1+26+27+28+54+55+56+57
color red, paratope_VH
select paratope_VL, csv_05_agggagtgtggcaaac_e38_fu1 and chain B and resi 53+54+55+56
color green, paratope_VL
select epitope_VH, csv_05_agggagtgtggcaaac_e38_fu1 and chain C and resi 71+72+73+150+162+163+164+165
color salmon, epitope_VH
select epitope_VL, csv_05_agggagtgtggcaaac_e38_fu1 and chain C and resi 38+39+40+41+56+57
color palegreen, epitope_VL
select all_epitope, epitope_VH or epitope_VL
zoom all_epitope
set cartoon_transparency, 0.3
set cartoon_transparency, 0.1, (chain C)
deselect
