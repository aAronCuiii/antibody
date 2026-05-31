# csv_10_gatgctagtaccatca_e38_fu1  cutoff=8.0Å
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/csv_10_gatgctagtaccatca_e38_fu1/fold_csv_10_gatgctagtaccatca_e38_fu1_model_0.cif, csv_10_gatgctagtaccatca_e38_fu1
hide everything
show cartoon
color grey80
select paratope_VH, csv_10_gatgctagtaccatca_e38_fu1 and chain A and resi 1+2+26+27+28+56+57
color red, paratope_VH
select epitope_VH, csv_10_gatgctagtaccatca_e38_fu1 and chain C and resi 35+36+37+38+71+72+73+165+166+167
color salmon, epitope_VH
select all_epitope, epitope_VH
zoom all_epitope
set cartoon_transparency, 0.3
set cartoon_transparency, 0.1, (chain C)
deselect
