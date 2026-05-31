# Multi-complex AlphaBridge view — cutoff 8.0Å
# 18 complexes superimposed on antigen chain C
# Reference: csv_01_aatcggtgtgcatcta_e38_b

# ── Load structures ───────────────────────────────────────────
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/csv_01_aatcggtgtgcatcta_e38_b/fold_csv_01_aatcggtgtgcatcta_e38_b_model_0.cif, csv_01_aatcggtgtgcatcta_e38_b
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/csv_02_acaccaatcgaatgct_e19_b/fold_csv_02_acaccaatcgaatgct_e19_b_model_0.cif, csv_02_acaccaatcgaatgct_e19_b
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/csv_03_acagctaagactacaa_e19_b/fold_csv_03_acagctaagactacaa_e19_b_model_0.cif, csv_03_acagctaagactacaa_e19_b
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/csv_04_agaataggttatgcgt_e19_b/fold_csv_04_agaataggttatgcgt_e19_b_model_0.cif, csv_04_agaataggttatgcgt_e19_b
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/csv_05_agggagtgtggcaaac_e38_fu1/fold_csv_05_agggagtgtggcaaac_e38_fu1_model_0.cif, csv_05_agggagtgtggcaaac_e38_fu1
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/csv_06_catgacacaaactgtc_e38_fu1/fold_csv_06_catgacacaaactgtc_e38_fu1_model_0.cif, csv_06_catgacacaaactgtc_e38_fu1
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/csv_07_ctacgtctcaccctca_e19_b/fold_csv_07_ctacgtctcaccctca_e19_b_model_0.cif, csv_07_ctacgtctcaccctca_e19_b
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/csv_08_ctcagaacacttctgc_e38_b/fold_csv_08_ctcagaacacttctgc_e38_b_model_0.cif, csv_08_ctcagaacacttctgc_e38_b
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/csv_09_cttaactcatcgggtc_e38_fu1/fold_csv_09_cttaactcatcgggtc_e38_fu1_model_0.cif, csv_09_cttaactcatcgggtc_e38_fu1
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/csv_10_gatgctagtaccatca_e38_fu1/fold_csv_10_gatgctagtaccatca_e38_fu1_model_0.cif, csv_10_gatgctagtaccatca_e38_fu1
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/csv_11_gtagtcatcgtacggc_e38_fu1/fold_csv_11_gtagtcatcgtacggc_e38_fu1_model_0.cif, csv_11_gtagtcatcgtacggc_e38_fu1
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/csv_12_tcaacgacaccgctag_e38_b/fold_csv_12_tcaacgacaccgctag_e38_b_model_0.cif, csv_12_tcaacgacaccgctag_e38_b
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/csv_13_tcagatgagttgagat_e30_b/fold_csv_13_tcagatgagttgagat_e30_b_model_0.cif, csv_13_tcagatgagttgagat_e30_b
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/csv_14_tcggtaaagcgtttac_e38_b/fold_csv_14_tcggtaaagcgtttac_e38_b_model_0.cif, csv_14_tcggtaaagcgtttac_e38_b
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/csv_15_tgcgtggcatgagcga_e38_b/fold_csv_15_tgcgtggcatgagcga_e38_b_model_0.cif, csv_15_tgcgtggcatgagcga_e38_b
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/gsrs_omectatug/fold_omectatug_model_0.cif, gsrs_omectatug
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/gsrs_osemitamab/fold_osemitamab_model_0.cif, gsrs_osemitamab
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/gsrs_zolbetuximab/fold_zolbetuximab_model_0.cif, gsrs_zolbetuximab

# ── Global appearance ─────────────────────────────────────────────
hide everything
show cartoon
color grey80

# ── Align all complexes on antigen (chain C) ───────────────────
align csv_02_acaccaatcgaatgct_e19_b and chain C, csv_01_aatcggtgtgcatcta_e38_b and chain C
align csv_03_acagctaagactacaa_e19_b and chain C, csv_01_aatcggtgtgcatcta_e38_b and chain C
align csv_04_agaataggttatgcgt_e19_b and chain C, csv_01_aatcggtgtgcatcta_e38_b and chain C
align csv_05_agggagtgtggcaaac_e38_fu1 and chain C, csv_01_aatcggtgtgcatcta_e38_b and chain C
align csv_06_catgacacaaactgtc_e38_fu1 and chain C, csv_01_aatcggtgtgcatcta_e38_b and chain C
align csv_07_ctacgtctcaccctca_e19_b and chain C, csv_01_aatcggtgtgcatcta_e38_b and chain C
align csv_08_ctcagaacacttctgc_e38_b and chain C, csv_01_aatcggtgtgcatcta_e38_b and chain C
align csv_09_cttaactcatcgggtc_e38_fu1 and chain C, csv_01_aatcggtgtgcatcta_e38_b and chain C
align csv_10_gatgctagtaccatca_e38_fu1 and chain C, csv_01_aatcggtgtgcatcta_e38_b and chain C
align csv_11_gtagtcatcgtacggc_e38_fu1 and chain C, csv_01_aatcggtgtgcatcta_e38_b and chain C
align csv_12_tcaacgacaccgctag_e38_b and chain C, csv_01_aatcggtgtgcatcta_e38_b and chain C
align csv_13_tcagatgagttgagat_e30_b and chain C, csv_01_aatcggtgtgcatcta_e38_b and chain C
align csv_14_tcggtaaagcgtttac_e38_b and chain C, csv_01_aatcggtgtgcatcta_e38_b and chain C
align csv_15_tgcgtggcatgagcga_e38_b and chain C, csv_01_aatcggtgtgcatcta_e38_b and chain C
align gsrs_omectatug and chain C, csv_01_aatcggtgtgcatcta_e38_b and chain C
align gsrs_osemitamab and chain C, csv_01_aatcggtgtgcatcta_e38_b and chain C
align gsrs_zolbetuximab and chain C, csv_01_aatcggtgtgcatcta_e38_b and chain C

# ── Interface colouring (per complex) ─────────────────────────
# csv_01_aatcggtgtgcatcta_e38_b
select csv_01_aatcggtgtgcatcta_e38_b_paratope_VH, csv_01_aatcggtgtgcatcta_e38_b and chain A and resi 32+56+57+58+104+105
color red, csv_01_aatcggtgtgcatcta_e38_b_paratope_VH
select csv_01_aatcggtgtgcatcta_e38_b_paratope_VL, csv_01_aatcggtgtgcatcta_e38_b and chain B and resi 30+31+52+92+93+94
color green, csv_01_aatcggtgtgcatcta_e38_b_paratope_VL
select csv_01_aatcggtgtgcatcta_e38_b_epitope_VH, csv_01_aatcggtgtgcatcta_e38_b and chain C and resi 45+52+53+54+58+59+60+61+62
color salmon, csv_01_aatcggtgtgcatcta_e38_b_epitope_VH
select csv_01_aatcggtgtgcatcta_e38_b_epitope_VL, csv_01_aatcggtgtgcatcta_e38_b and chain C and resi 36+37+38+39+40+41+162+163+164+165
color palegreen, csv_01_aatcggtgtgcatcta_e38_b_epitope_VL

# csv_02_acaccaatcgaatgct_e19_b
select csv_02_acaccaatcgaatgct_e19_b_paratope_VH, csv_02_acaccaatcgaatgct_e19_b and chain A and resi 28+29+30+31+52+53+54+55+56+57+58+59+60+73+74+75+76+101+102+103
color red, csv_02_acaccaatcgaatgct_e19_b_paratope_VH
select csv_02_acaccaatcgaatgct_e19_b_paratope_VL, csv_02_acaccaatcgaatgct_e19_b and chain B and resi 97+98+99
color green, csv_02_acaccaatcgaatgct_e19_b_paratope_VL
select csv_02_acaccaatcgaatgct_e19_b_epitope_VH, csv_02_acaccaatcgaatgct_e19_b and chain C and resi 33+34+35+36+37+38+39+40+41+42+43+44+45+52+53+54+55+56+62+63+69+70+71+72+73+74+75+76+150+151+152+153+154+164+165+166+167+168+169
color salmon, csv_02_acaccaatcgaatgct_e19_b_epitope_VH
select csv_02_acaccaatcgaatgct_e19_b_epitope_VL, csv_02_acaccaatcgaatgct_e19_b and chain C and resi 64+65+66+67
color palegreen, csv_02_acaccaatcgaatgct_e19_b_epitope_VL
select csv_02_acaccaatcgaatgct_e19_b_epitope_both, csv_02_acaccaatcgaatgct_e19_b and chain C and resi 68
color purple, csv_02_acaccaatcgaatgct_e19_b_epitope_both

# csv_03_acagctaagactacaa_e19_b
select csv_03_acagctaagactacaa_e19_b_paratope_VH, csv_03_acagctaagactacaa_e19_b and chain A and resi 27+28+29+30+31+57+75+101+102+103
color red, csv_03_acagctaagactacaa_e19_b_paratope_VH
select csv_03_acagctaagactacaa_e19_b_paratope_VL, csv_03_acagctaagactacaa_e19_b and chain B and resi 92+93+94
color green, csv_03_acagctaagactacaa_e19_b_paratope_VL
select csv_03_acagctaagactacaa_e19_b_epitope_VH, csv_03_acagctaagactacaa_e19_b and chain C and resi 35+36+37+45+52+53+54+62+63+64+71+72+73+153+165+166+167
color salmon, csv_03_acagctaagactacaa_e19_b_epitope_VH
select csv_03_acagctaagactacaa_e19_b_epitope_VL, csv_03_acagctaagactacaa_e19_b and chain C and resi 67+68
color palegreen, csv_03_acagctaagactacaa_e19_b_epitope_VL

# csv_04_agaataggttatgcgt_e19_b
select csv_04_agaataggttatgcgt_e19_b_paratope_VH, csv_04_agaataggttatgcgt_e19_b and chain A and resi 31+54+55+56+57+58+71+72+73+74+100+101+102+103
color red, csv_04_agaataggttatgcgt_e19_b_paratope_VH
select csv_04_agaataggttatgcgt_e19_b_paratope_VL, csv_04_agaataggttatgcgt_e19_b and chain B and resi 31+97
color green, csv_04_agaataggttatgcgt_e19_b_paratope_VL
select csv_04_agaataggttatgcgt_e19_b_epitope_VH, csv_04_agaataggttatgcgt_e19_b and chain C and resi 35+36+37+47+51+52+53+63+64+65+66+71+72+73+150+165+166+167
color salmon, csv_04_agaataggttatgcgt_e19_b_epitope_VH
select csv_04_agaataggttatgcgt_e19_b_epitope_VL, csv_04_agaataggttatgcgt_e19_b and chain C and resi 39+40+41+42+43+56
color palegreen, csv_04_agaataggttatgcgt_e19_b_epitope_VL
select csv_04_agaataggttatgcgt_e19_b_epitope_both, csv_04_agaataggttatgcgt_e19_b and chain C and resi 38
color purple, csv_04_agaataggttatgcgt_e19_b_epitope_both

# csv_05_agggagtgtggcaaac_e38_fu1
select csv_05_agggagtgtggcaaac_e38_fu1_paratope_VH, csv_05_agggagtgtggcaaac_e38_fu1 and chain A and resi 1+26+27+28+54+55+56+57
color red, csv_05_agggagtgtggcaaac_e38_fu1_paratope_VH
select csv_05_agggagtgtggcaaac_e38_fu1_paratope_VL, csv_05_agggagtgtggcaaac_e38_fu1 and chain B and resi 53+54+55+56
color green, csv_05_agggagtgtggcaaac_e38_fu1_paratope_VL
select csv_05_agggagtgtggcaaac_e38_fu1_epitope_VH, csv_05_agggagtgtggcaaac_e38_fu1 and chain C and resi 71+72+73+150+162+163+164+165
color salmon, csv_05_agggagtgtggcaaac_e38_fu1_epitope_VH
select csv_05_agggagtgtggcaaac_e38_fu1_epitope_VL, csv_05_agggagtgtggcaaac_e38_fu1 and chain C and resi 38+39+40+41+56+57
color palegreen, csv_05_agggagtgtggcaaac_e38_fu1_epitope_VL

# csv_06_catgacacaaactgtc_e38_fu1
select csv_06_catgacacaaactgtc_e38_fu1_paratope_VH, csv_06_catgacacaaactgtc_e38_fu1 and chain A and resi 58+59+60+103+108
color red, csv_06_catgacacaaactgtc_e38_fu1_paratope_VH
select csv_06_catgacacaaactgtc_e38_fu1_paratope_VL, csv_06_catgacacaaactgtc_e38_fu1 and chain B and resi 1+93+94
color green, csv_06_catgacacaaactgtc_e38_fu1_paratope_VL
select csv_06_catgacacaaactgtc_e38_fu1_epitope_VH, csv_06_catgacacaaactgtc_e38_fu1 and chain C and resi 58+59+60+61+62+63+64+65+66+67
color salmon, csv_06_catgacacaaactgtc_e38_fu1_epitope_VH
select csv_06_catgacacaaactgtc_e38_fu1_epitope_VL, csv_06_catgacacaaactgtc_e38_fu1 and chain C and resi 41+42+43+54+55+56
color palegreen, csv_06_catgacacaaactgtc_e38_fu1_epitope_VL

# csv_07_ctacgtctcaccctca_e19_b
select csv_07_ctacgtctcaccctca_e19_b_paratope_VH, csv_07_ctacgtctcaccctca_e19_b and chain A and resi 26+27+28+29+30+31+55+56+57+58+59+74+75+100+101+102+103
color red, csv_07_ctacgtctcaccctca_e19_b_paratope_VH
select csv_07_ctacgtctcaccctca_e19_b_paratope_VL, csv_07_ctacgtctcaccctca_e19_b and chain B and resi 31+97+98
color green, csv_07_ctacgtctcaccctca_e19_b_paratope_VL
select csv_07_ctacgtctcaccctca_e19_b_epitope_VH, csv_07_ctacgtctcaccctca_e19_b and chain C and resi 33+34+35+40+41+42+43+51+52+56+57+66+67+68+69+70+71+72+73+149+150+151+152+153+162+163+164+165+166+167
color salmon, csv_07_ctacgtctcaccctca_e19_b_epitope_VH
select csv_07_ctacgtctcaccctca_e19_b_epitope_VL, csv_07_ctacgtctcaccctca_e19_b and chain C and resi 60+61+62+63+64+65
color palegreen, csv_07_ctacgtctcaccctca_e19_b_epitope_VL

# csv_08_ctcagaacacttctgc_e38_b
select csv_08_ctcagaacacttctgc_e38_b_paratope_VH, csv_08_ctcagaacacttctgc_e38_b and chain A and resi 32+57+58+59+60+101+102+103+104+105+106
color red, csv_08_ctcagaacacttctgc_e38_b_paratope_VH
select csv_08_ctcagaacacttctgc_e38_b_paratope_VL, csv_08_ctcagaacacttctgc_e38_b and chain B and resi 94
color green, csv_08_ctcagaacacttctgc_e38_b_paratope_VL
select csv_08_ctcagaacacttctgc_e38_b_epitope_VH, csv_08_ctcagaacacttctgc_e38_b and chain C and resi 43+44+45+54+60+61+62+63+64+65+66+68+69+70+71+72+73
color salmon, csv_08_ctcagaacacttctgc_e38_b_epitope_VH
select csv_08_ctcagaacacttctgc_e38_b_epitope_both, csv_08_ctcagaacacttctgc_e38_b and chain C and resi 67
color purple, csv_08_ctcagaacacttctgc_e38_b_epitope_both

# csv_09_cttaactcatcgggtc_e38_fu1
select csv_09_cttaactcatcgggtc_e38_fu1_paratope_VH, csv_09_cttaactcatcgggtc_e38_fu1 and chain A and resi 32+100+101
color red, csv_09_cttaactcatcgggtc_e38_fu1_paratope_VH
select csv_09_cttaactcatcgggtc_e38_fu1_paratope_VL, csv_09_cttaactcatcgggtc_e38_fu1 and chain B and resi 30+31+32+33+52+94+95+96+97
color green, csv_09_cttaactcatcgggtc_e38_fu1_paratope_VL
select csv_09_cttaactcatcgggtc_e38_fu1_epitope_VH, csv_09_cttaactcatcgggtc_e38_fu1 and chain C and resi 54+62+63+64
color salmon, csv_09_cttaactcatcgggtc_e38_fu1_epitope_VH
select csv_09_cttaactcatcgggtc_e38_fu1_epitope_VL, csv_09_cttaactcatcgggtc_e38_fu1 and chain C and resi 40+41+42+43+44+45+56+57+58
color palegreen, csv_09_cttaactcatcgggtc_e38_fu1_epitope_VL

# csv_10_gatgctagtaccatca_e38_fu1
select csv_10_gatgctagtaccatca_e38_fu1_paratope_VH, csv_10_gatgctagtaccatca_e38_fu1 and chain A and resi 1+2+26+27+28+56+57
color red, csv_10_gatgctagtaccatca_e38_fu1_paratope_VH
select csv_10_gatgctagtaccatca_e38_fu1_epitope_VH, csv_10_gatgctagtaccatca_e38_fu1 and chain C and resi 35+36+37+38+71+72+73+165+166+167
color salmon, csv_10_gatgctagtaccatca_e38_fu1_epitope_VH

# csv_11_gtagtcatcgtacggc_e38_fu1
select csv_11_gtagtcatcgtacggc_e38_fu1_paratope_VH, csv_11_gtagtcatcgtacggc_e38_fu1 and chain A and resi 31+32+100+101
color red, csv_11_gtagtcatcgtacggc_e38_fu1_paratope_VH
select csv_11_gtagtcatcgtacggc_e38_fu1_paratope_VL, csv_11_gtagtcatcgtacggc_e38_fu1 and chain B and resi 30+31+32+33+52+94+95+96+97
color green, csv_11_gtagtcatcgtacggc_e38_fu1_paratope_VL
select csv_11_gtagtcatcgtacggc_e38_fu1_epitope_VH, csv_11_gtagtcatcgtacggc_e38_fu1 and chain C and resi 54+62+63+64+65
color salmon, csv_11_gtagtcatcgtacggc_e38_fu1_epitope_VH
select csv_11_gtagtcatcgtacggc_e38_fu1_epitope_VL, csv_11_gtagtcatcgtacggc_e38_fu1 and chain C and resi 35+40+41+42+43+44+45+56+57+58
color palegreen, csv_11_gtagtcatcgtacggc_e38_fu1_epitope_VL

# csv_12_tcaacgacaccgctag_e38_b
select csv_12_tcaacgacaccgctag_e38_b_paratope_VH, csv_12_tcaacgacaccgctag_e38_b and chain A and resi 1+26+27+28+29+30+56+57+102+103+104+105+106+107+108
color red, csv_12_tcaacgacaccgctag_e38_b_paratope_VH
select csv_12_tcaacgacaccgctag_e38_b_paratope_VL, csv_12_tcaacgacaccgctag_e38_b and chain B and resi 55+56
color green, csv_12_tcaacgacaccgctag_e38_b_paratope_VL
select csv_12_tcaacgacaccgctag_e38_b_epitope_VH, csv_12_tcaacgacaccgctag_e38_b and chain C and resi 33+52+71+72+146+150+162+163+164+165+166+167
color salmon, csv_12_tcaacgacaccgctag_e38_b_epitope_VH
select csv_12_tcaacgacaccgctag_e38_b_epitope_VL, csv_12_tcaacgacaccgctag_e38_b and chain C and resi 38+39+40+41
color palegreen, csv_12_tcaacgacaccgctag_e38_b_epitope_VL

# csv_13_tcagatgagttgagat_e30_b
select csv_13_tcagatgagttgagat_e30_b_paratope_VH, csv_13_tcagatgagttgagat_e30_b and chain A and resi 59+108+109+110+111+112+113
color red, csv_13_tcagatgagttgagat_e30_b_paratope_VH
select csv_13_tcagatgagttgagat_e30_b_paratope_VL, csv_13_tcagatgagttgagat_e30_b and chain B and resi 93+94+95
color green, csv_13_tcagatgagttgagat_e30_b_paratope_VL
select csv_13_tcagatgagttgagat_e30_b_epitope_VH, csv_13_tcagatgagttgagat_e30_b and chain C and resi 60+61+62+63+64+65+66+71
color salmon, csv_13_tcagatgagttgagat_e30_b_epitope_VH
select csv_13_tcagatgagttgagat_e30_b_epitope_VL, csv_13_tcagatgagttgagat_e30_b and chain C and resi 68
color palegreen, csv_13_tcagatgagttgagat_e30_b_epitope_VL
select csv_13_tcagatgagttgagat_e30_b_epitope_both, csv_13_tcagatgagttgagat_e30_b and chain C and resi 67
color purple, csv_13_tcagatgagttgagat_e30_b_epitope_both

# csv_14_tcggtaaagcgtttac_e38_b
select csv_14_tcggtaaagcgtttac_e38_b_paratope_VH, csv_14_tcggtaaagcgtttac_e38_b and chain A and resi 25+26+27+28+54+75+76+77+100+101+102+103+104+105+106
color red, csv_14_tcggtaaagcgtttac_e38_b_paratope_VH
select csv_14_tcggtaaagcgtttac_e38_b_paratope_VL, csv_14_tcggtaaagcgtttac_e38_b and chain B and resi 31+50+51+52+53
color green, csv_14_tcggtaaagcgtttac_e38_b_paratope_VL
select csv_14_tcggtaaagcgtttac_e38_b_epitope_VH, csv_14_tcggtaaagcgtttac_e38_b and chain C and resi 33+34+35+36+37+54+67+68+69+70+71+72+73+74+146+147+165+166+167
color salmon, csv_14_tcggtaaagcgtttac_e38_b_epitope_VH
select csv_14_tcggtaaagcgtttac_e38_b_epitope_VL, csv_14_tcggtaaagcgtttac_e38_b and chain C and resi 150+151+152+153+154
color palegreen, csv_14_tcggtaaagcgtttac_e38_b_epitope_VL

# csv_15_tgcgtggcatgagcga_e38_b
select csv_15_tgcgtggcatgagcga_e38_b_paratope_VH, csv_15_tgcgtggcatgagcga_e38_b and chain A and resi 56+57+58+59+101
color red, csv_15_tgcgtggcatgagcga_e38_b_paratope_VH
select csv_15_tgcgtggcatgagcga_e38_b_paratope_VL, csv_15_tgcgtggcatgagcga_e38_b and chain B and resi 27+28+29+30+66+67+68+69+70+93+94
color green, csv_15_tgcgtggcatgagcga_e38_b_paratope_VL
select csv_15_tgcgtggcatgagcga_e38_b_epitope_VH, csv_15_tgcgtggcatgagcga_e38_b and chain C and resi 38+154+155+156+157
color salmon, csv_15_tgcgtggcatgagcga_e38_b_epitope_VH
select csv_15_tgcgtggcatgagcga_e38_b_epitope_VL, csv_15_tgcgtggcatgagcga_e38_b and chain C and resi 47+52+66+67+71+72+73+146+147+148+149+150+151+152
color palegreen, csv_15_tgcgtggcatgagcga_e38_b_epitope_VL
select csv_15_tgcgtggcatgagcga_e38_b_epitope_both, csv_15_tgcgtggcatgagcga_e38_b and chain C and resi 153
color purple, csv_15_tgcgtggcatgagcga_e38_b_epitope_both

# gsrs_omectatug
select gsrs_omectatug_paratope_VH, gsrs_omectatug and chain A and resi 1+27+28+29+30+31+32+33+55+56+57+99+100+101+102+103+104
color red, gsrs_omectatug_paratope_VH
select gsrs_omectatug_paratope_VL, gsrs_omectatug and chain B and resi 31+38+98+99
color green, gsrs_omectatug_paratope_VL
select gsrs_omectatug_epitope_VH, gsrs_omectatug and chain C and resi 38+39+40+41+42+43+52+64+65+66+67+162+163+164+165+166+167
color salmon, gsrs_omectatug_epitope_VH
select gsrs_omectatug_epitope_VL, gsrs_omectatug and chain C and resi 56+57+58
color palegreen, gsrs_omectatug_epitope_VL

# gsrs_osemitamab
select gsrs_osemitamab_paratope_VH, gsrs_osemitamab and chain A and resi 28+29+30+31+32+33+50+51+52+53+54+55+56+57+58+59+99+100+101+102+103
color red, gsrs_osemitamab_paratope_VH
select gsrs_osemitamab_paratope_VL, gsrs_osemitamab and chain B and resi 1+98+99+100+101
color green, gsrs_osemitamab_paratope_VL
select gsrs_osemitamab_epitope_VH, gsrs_osemitamab and chain C and resi 38+39+40+41+42+43+56+57+58
color salmon, gsrs_osemitamab_epitope_VH
select gsrs_osemitamab_epitope_VL, gsrs_osemitamab and chain C and resi 162+163+164+165+166
color palegreen, gsrs_osemitamab_epitope_VL

# gsrs_zolbetuximab
select gsrs_zolbetuximab_paratope_VH, gsrs_zolbetuximab and chain A and resi 27+28+29+30+31+32+54+55+103
color red, gsrs_zolbetuximab_paratope_VH
select gsrs_zolbetuximab_paratope_VL, gsrs_zolbetuximab and chain B and resi 32+33+34+35+58+59+97+98+99+100
color green, gsrs_zolbetuximab_paratope_VL
select gsrs_zolbetuximab_epitope_VH, gsrs_zolbetuximab and chain C and resi 40+41+42+43+44+56+57+58
color salmon, gsrs_zolbetuximab_epitope_VH
select gsrs_zolbetuximab_epitope_VL, gsrs_zolbetuximab and chain C and resi 71+72+73+142+143+144+145+146+147+148+149+150+162+163+164
color palegreen, gsrs_zolbetuximab_epitope_VL
select gsrs_zolbetuximab_epitope_both, gsrs_zolbetuximab and chain C and resi 165
color purple, gsrs_zolbetuximab_epitope_both

# ── Master selections ─────────────────────────────────────────
select all_epitopes, csv_01_aatcggtgtgcatcta_e38_b_epitope_VH or csv_01_aatcggtgtgcatcta_e38_b_epitope_VL or csv_02_acaccaatcgaatgct_e19_b_epitope_VH or csv_02_acaccaatcgaatgct_e19_b_epitope_VL or csv_02_acaccaatcgaatgct_e19_b_epitope_both or csv_03_acagctaagactacaa_e19_b_epitope_VH or csv_03_acagctaagactacaa_e19_b_epitope_VL or csv_04_agaataggttatgcgt_e19_b_epitope_VH or csv_04_agaataggttatgcgt_e19_b_epitope_VL or csv_04_agaataggttatgcgt_e19_b_epitope_both or csv_05_agggagtgtggcaaac_e38_fu1_epitope_VH or csv_05_agggagtgtggcaaac_e38_fu1_epitope_VL or csv_06_catgacacaaactgtc_e38_fu1_epitope_VH or csv_06_catgacacaaactgtc_e38_fu1_epitope_VL or csv_07_ctacgtctcaccctca_e19_b_epitope_VH or csv_07_ctacgtctcaccctca_e19_b_epitope_VL or csv_08_ctcagaacacttctgc_e38_b_epitope_VH or csv_08_ctcagaacacttctgc_e38_b_epitope_both or csv_09_cttaactcatcgggtc_e38_fu1_epitope_VH or csv_09_cttaactcatcgggtc_e38_fu1_epitope_VL or csv_10_gatgctagtaccatca_e38_fu1_epitope_VH or csv_11_gtagtcatcgtacggc_e38_fu1_epitope_VH or csv_11_gtagtcatcgtacggc_e38_fu1_epitope_VL or csv_12_tcaacgacaccgctag_e38_b_epitope_VH or csv_12_tcaacgacaccgctag_e38_b_epitope_VL or csv_13_tcagatgagttgagat_e30_b_epitope_VH or csv_13_tcagatgagttgagat_e30_b_epitope_VL or csv_13_tcagatgagttgagat_e30_b_epitope_both or csv_14_tcggtaaagcgtttac_e38_b_epitope_VH or csv_14_tcggtaaagcgtttac_e38_b_epitope_VL or csv_15_tgcgtggcatgagcga_e38_b_epitope_VH or csv_15_tgcgtggcatgagcga_e38_b_epitope_VL or csv_15_tgcgtggcatgagcga_e38_b_epitope_both or gsrs_omectatug_epitope_VH or gsrs_omectatug_epitope_VL or gsrs_osemitamab_epitope_VH or gsrs_osemitamab_epitope_VL or gsrs_zolbetuximab_epitope_VH or gsrs_zolbetuximab_epitope_VL or gsrs_zolbetuximab_epitope_both

# ── View ─────────────────────────────────────────────────────────
deselect
zoom all_epitopes
set cartoon_transparency, 0.5
set cartoon_transparency, 0.15, (chain C)

# Legend:
#   red       = VH paratope (chain A)
#   green     = VL paratope (chain B)
#   salmon    = epitope — VH contacts
#   palegreen = epitope — VL contacts
#   purple    = epitope — VH + VL contacts
#   grey80    = non-interface
