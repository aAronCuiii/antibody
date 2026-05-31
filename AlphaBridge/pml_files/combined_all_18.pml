# AlphaBridge — combined view: ab_01, ab_02, ab_03, ab_04, ab_05, ab_06, ab_07, ab_08, ab_09, ab_10, ab_11, ab_12, ab_13, ab_14, ab_15, ab_16, ab_17, ab_18
# Best WALLE model per antibody, aligned on antigen chain C
# Reference: ab_16 (Omectatug)
# Chains: A=VH  B=VL  C=antigen (CLDN18.2)

# Object mapping:
#   ab_01  =  AATCGGTGTGCATCTA_E38_B  (score: 0.1647)  VH=salmon  VL=palegreen
#   ab_02  =  ACACCAATCGAATGCT_E19_B  (score: -0.1657)  VH=salmon  VL=palegreen
#   ab_03  =  ACAGCTAAGACTACAA_E19_B  (score: 0.1022)  VH=yellow  VL=blue
#   ab_04  =  AGAATAGGTTATGCGT_E19_B  (score: -0.5067)  VH=salmon  VL=palegreen
#   ab_05  =  AGGGAGTGTGGCAAAC_E38_FU1  (score: -0.6044)  VH=salmon  VL=palegreen
#   ab_06  =  CATGACACAAACTGTC_E38_FU1  (score: -0.1720)  VH=salmon  VL=palegreen
#   ab_07  =  CTACGTCTCACCCTCA_E19_B  (score: 0.3501)  VH=salmon  VL=palegreen
#   ab_08  =  CTCAGAACACTTCTGC_E38_B  (score: -0.0525)  VH=salmon  VL=palegreen
#   ab_09  =  CTTAACTCATCGGGTC_E38_FU1  (score: 0.0503)  VH=salmon  VL=palegreen
#   ab_10  =  GATGCTAGTACCATCA_E38_FU1  (score: -0.6351)  VH=salmon  VL=palegreen
#   ab_11  =  GTAGTCATCGTACGGC_E38_FU1  (score: -0.0884)  VH=salmon  VL=palegreen
#   ab_12  =  TCAACGACACCGCTAG_E38_B  (score: -1.0562)  VH=orange  VL=cyan
#   ab_13  =  TCAGATGAGTTGAGAT_E30_B  (score: 0.1736)  VH=salmon  VL=palegreen
#   ab_14  =  TCGGTAAAGCGTTTAC_E38_B  (score: 0.1789)  VH=salmon  VL=palegreen
#   ab_15  =  TGCGTGGCATGAGCGA_E38_B  (score: -0.0601)  VH=salmon  VL=palegreen
#   ab_16  =  OMECTATUG  (score: 0.3270)  VH=salmon  VL=palegreen
#   ab_17  =  OSEMITAMAB  (score: 0.3437)  VH=salmon  VL=palegreen
#   ab_18  =  ZOLBETUXIMAB  (score: 0.1048)  VH=salmon  VL=palegreen

# ── Load (ab_16 first) ───────────────────────────────────────────────────
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/gsrs_omectatug/fold_omectatug_model_2.cif, ab_16
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/csv_01_aatcggtgtgcatcta_e38_b/fold_csv_01_aatcggtgtgcatcta_e38_b_model_3.cif, ab_01
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/csv_02_acaccaatcgaatgct_e19_b/fold_csv_02_acaccaatcgaatgct_e19_b_model_0.cif, ab_02
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/csv_03_acagctaagactacaa_e19_b/fold_csv_03_acagctaagactacaa_e19_b_model_2.cif, ab_03
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/csv_04_agaataggttatgcgt_e19_b/fold_csv_04_agaataggttatgcgt_e19_b_model_3.cif, ab_04
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/csv_05_agggagtgtggcaaac_e38_fu1/fold_csv_05_agggagtgtggcaaac_e38_fu1_model_1.cif, ab_05
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/csv_06_catgacacaaactgtc_e38_fu1/fold_csv_06_catgacacaaactgtc_e38_fu1_model_1.cif, ab_06
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/csv_07_ctacgtctcaccctca_e19_b/fold_csv_07_ctacgtctcaccctca_e19_b_model_2.cif, ab_07
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/csv_08_ctcagaacacttctgc_e38_b/fold_csv_08_ctcagaacacttctgc_e38_b_model_1.cif, ab_08
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/csv_09_cttaactcatcgggtc_e38_fu1/fold_csv_09_cttaactcatcgggtc_e38_fu1_model_4.cif, ab_09
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/csv_10_gatgctagtaccatca_e38_fu1/fold_csv_10_gatgctagtaccatca_e38_fu1_model_2.cif, ab_10
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/csv_11_gtagtcatcgtacggc_e38_fu1/fold_csv_11_gtagtcatcgtacggc_e38_fu1_model_3.cif, ab_11
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/csv_12_tcaacgacaccgctag_e38_b/fold_csv_12_tcaacgacaccgctag_e38_b_model_1.cif, ab_12
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/csv_13_tcagatgagttgagat_e30_b/fold_csv_13_tcagatgagttgagat_e30_b_model_4.cif, ab_13
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/csv_14_tcggtaaagcgtttac_e38_b/fold_csv_14_tcggtaaagcgtttac_e38_b_model_3.cif, ab_14
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/csv_15_tgcgtggcatgagcga_e38_b/fold_csv_15_tgcgtggcatgagcga_e38_b_model_2.cif, ab_15
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/gsrs_osemitamab/fold_osemitamab_model_2.cif, ab_17
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/gsrs_zolbetuximab/fold_zolbetuximab_model_2.cif, ab_18

# ── Global appearance ──────────────────────────────────────────────────────
hide everything
show cartoon, chain A or chain B or chain C
color grey70, all

# ── Align on chain C, reference = ab_16 ──────────────────────────────────
super ab_01 and chain C and (resi 28-76 or resi 141-159), ab_16 and chain C and (resi 28-76 or resi 141-159)
super ab_02 and chain C and (resi 28-76 or resi 141-159), ab_16 and chain C and (resi 28-76 or resi 141-159)
super ab_03 and chain C and (resi 28-76 or resi 141-159), ab_16 and chain C and (resi 28-76 or resi 141-159)
super ab_04 and chain C and (resi 28-76 or resi 141-159), ab_16 and chain C and (resi 28-76 or resi 141-159)
super ab_05 and chain C and (resi 28-76 or resi 141-159), ab_16 and chain C and (resi 28-76 or resi 141-159)
super ab_06 and chain C and (resi 28-76 or resi 141-159), ab_16 and chain C and (resi 28-76 or resi 141-159)
super ab_07 and chain C and (resi 28-76 or resi 141-159), ab_16 and chain C and (resi 28-76 or resi 141-159)
super ab_08 and chain C and (resi 28-76 or resi 141-159), ab_16 and chain C and (resi 28-76 or resi 141-159)
super ab_09 and chain C and (resi 28-76 or resi 141-159), ab_16 and chain C and (resi 28-76 or resi 141-159)
super ab_10 and chain C and (resi 28-76 or resi 141-159), ab_16 and chain C and (resi 28-76 or resi 141-159)
super ab_11 and chain C and (resi 28-76 or resi 141-159), ab_16 and chain C and (resi 28-76 or resi 141-159)
super ab_12 and chain C and (resi 28-76 or resi 141-159), ab_16 and chain C and (resi 28-76 or resi 141-159)
super ab_13 and chain C and (resi 28-76 or resi 141-159), ab_16 and chain C and (resi 28-76 or resi 141-159)
super ab_14 and chain C and (resi 28-76 or resi 141-159), ab_16 and chain C and (resi 28-76 or resi 141-159)
super ab_15 and chain C and (resi 28-76 or resi 141-159), ab_16 and chain C and (resi 28-76 or resi 141-159)
super ab_17 and chain C and (resi 28-76 or resi 141-159), ab_16 and chain C and (resi 28-76 or resi 141-159)
super ab_18 and chain C and (resi 28-76 or resi 141-159), ab_16 and chain C and (resi 28-76 or resi 141-159)

# ── Antigen: scaffold transparent, ECL opaque (all chain C shown) ───────────
set cartoon_transparency, 0.7, chain C
set cartoon_transparency, 0.0, chain C and resi 28-76
set cartoon_transparency, 0.0, chain C and resi 141-159

# ECL selections (per object)
select ab_01_ECL1, ab_01 and chain C and resi 28-76
select ab_01_ECL2, ab_01 and chain C and resi 141-159
select ab_02_ECL1, ab_02 and chain C and resi 28-76
select ab_02_ECL2, ab_02 and chain C and resi 141-159
select ab_03_ECL1, ab_03 and chain C and resi 28-76
select ab_03_ECL2, ab_03 and chain C and resi 141-159
select ab_04_ECL1, ab_04 and chain C and resi 28-76
select ab_04_ECL2, ab_04 and chain C and resi 141-159
select ab_05_ECL1, ab_05 and chain C and resi 28-76
select ab_05_ECL2, ab_05 and chain C and resi 141-159
select ab_06_ECL1, ab_06 and chain C and resi 28-76
select ab_06_ECL2, ab_06 and chain C and resi 141-159
select ab_07_ECL1, ab_07 and chain C and resi 28-76
select ab_07_ECL2, ab_07 and chain C and resi 141-159
select ab_08_ECL1, ab_08 and chain C and resi 28-76
select ab_08_ECL2, ab_08 and chain C and resi 141-159
select ab_09_ECL1, ab_09 and chain C and resi 28-76
select ab_09_ECL2, ab_09 and chain C and resi 141-159
select ab_10_ECL1, ab_10 and chain C and resi 28-76
select ab_10_ECL2, ab_10 and chain C and resi 141-159
select ab_11_ECL1, ab_11 and chain C and resi 28-76
select ab_11_ECL2, ab_11 and chain C and resi 141-159
select ab_12_ECL1, ab_12 and chain C and resi 28-76
select ab_12_ECL2, ab_12 and chain C and resi 141-159
select ab_13_ECL1, ab_13 and chain C and resi 28-76
select ab_13_ECL2, ab_13 and chain C and resi 141-159
select ab_14_ECL1, ab_14 and chain C and resi 28-76
select ab_14_ECL2, ab_14 and chain C and resi 141-159
select ab_15_ECL1, ab_15 and chain C and resi 28-76
select ab_15_ECL2, ab_15 and chain C and resi 141-159
select ab_16_ECL1, ab_16 and chain C and resi 28-76
select ab_16_ECL2, ab_16 and chain C and resi 141-159
select ab_17_ECL1, ab_17 and chain C and resi 28-76
select ab_17_ECL2, ab_17 and chain C and resi 141-159
select ab_18_ECL1, ab_18 and chain C and resi 28-76
select ab_18_ECL2, ab_18 and chain C and resi 141-159

# ── Interface per complex ───────────────────────────────────────────────────
# Interface — ab_01
select ab_01_VH_paratope,  byres (ab_01 and chain A within 8.0 of (ab_01 and chain C))
select ab_01_VL_paratope,  byres (ab_01 and chain B within 8.0 of (ab_01 and chain C))
select ab_01_VH_epitope, byres (ab_01 and chain C within 8.0 of (ab_01 and chain A))
select ab_01_VL_epitope, byres (ab_01 and chain C within 8.0 of (ab_01 and chain B))
color salmon, ab_01_VH_paratope
color palegreen, ab_01_VL_paratope
color salmon, ab_01_VH_epitope
color palegreen, ab_01_VL_epitope

# Interface — ab_02
select ab_02_VH_paratope,  byres (ab_02 and chain A within 8.0 of (ab_02 and chain C))
select ab_02_VL_paratope,  byres (ab_02 and chain B within 8.0 of (ab_02 and chain C))
select ab_02_VH_epitope, byres (ab_02 and chain C within 8.0 of (ab_02 and chain A))
select ab_02_VL_epitope, byres (ab_02 and chain C within 8.0 of (ab_02 and chain B))
color salmon, ab_02_VH_paratope
color palegreen, ab_02_VL_paratope
color salmon, ab_02_VH_epitope
color palegreen, ab_02_VL_epitope

# Interface — ab_03
select ab_03_VH_paratope,  byres (ab_03 and chain A within 8.0 of (ab_03 and chain C))
select ab_03_VL_paratope,  byres (ab_03 and chain B within 8.0 of (ab_03 and chain C))
select ab_03_VH_epitope, byres (ab_03 and chain C within 8.0 of (ab_03 and chain A))
select ab_03_VL_epitope, byres (ab_03 and chain C within 8.0 of (ab_03 and chain B))
color yellow, ab_03_VH_paratope
color blue, ab_03_VL_paratope
color yellow, ab_03_VH_epitope
color blue, ab_03_VL_epitope

# Interface — ab_04
select ab_04_VH_paratope,  byres (ab_04 and chain A within 8.0 of (ab_04 and chain C))
select ab_04_VL_paratope,  byres (ab_04 and chain B within 8.0 of (ab_04 and chain C))
select ab_04_VH_epitope, byres (ab_04 and chain C within 8.0 of (ab_04 and chain A))
select ab_04_VL_epitope, byres (ab_04 and chain C within 8.0 of (ab_04 and chain B))
color salmon, ab_04_VH_paratope
color palegreen, ab_04_VL_paratope
color salmon, ab_04_VH_epitope
color palegreen, ab_04_VL_epitope

# Interface — ab_05
select ab_05_VH_paratope,  byres (ab_05 and chain A within 8.0 of (ab_05 and chain C))
select ab_05_VL_paratope,  byres (ab_05 and chain B within 8.0 of (ab_05 and chain C))
select ab_05_VH_epitope, byres (ab_05 and chain C within 8.0 of (ab_05 and chain A))
select ab_05_VL_epitope, byres (ab_05 and chain C within 8.0 of (ab_05 and chain B))
color salmon, ab_05_VH_paratope
color palegreen, ab_05_VL_paratope
color salmon, ab_05_VH_epitope
color palegreen, ab_05_VL_epitope

# Interface — ab_06
select ab_06_VH_paratope,  byres (ab_06 and chain A within 8.0 of (ab_06 and chain C))
select ab_06_VL_paratope,  byres (ab_06 and chain B within 8.0 of (ab_06 and chain C))
select ab_06_VH_epitope, byres (ab_06 and chain C within 8.0 of (ab_06 and chain A))
select ab_06_VL_epitope, byres (ab_06 and chain C within 8.0 of (ab_06 and chain B))
color salmon, ab_06_VH_paratope
color palegreen, ab_06_VL_paratope
color salmon, ab_06_VH_epitope
color palegreen, ab_06_VL_epitope

# Interface — ab_07
select ab_07_VH_paratope,  byres (ab_07 and chain A within 8.0 of (ab_07 and chain C))
select ab_07_VL_paratope,  byres (ab_07 and chain B within 8.0 of (ab_07 and chain C))
select ab_07_VH_epitope, byres (ab_07 and chain C within 8.0 of (ab_07 and chain A))
select ab_07_VL_epitope, byres (ab_07 and chain C within 8.0 of (ab_07 and chain B))
color salmon, ab_07_VH_paratope
color palegreen, ab_07_VL_paratope
color salmon, ab_07_VH_epitope
color palegreen, ab_07_VL_epitope

# Interface — ab_08
select ab_08_VH_paratope,  byres (ab_08 and chain A within 8.0 of (ab_08 and chain C))
select ab_08_VL_paratope,  byres (ab_08 and chain B within 8.0 of (ab_08 and chain C))
select ab_08_VH_epitope, byres (ab_08 and chain C within 8.0 of (ab_08 and chain A))
select ab_08_VL_epitope, byres (ab_08 and chain C within 8.0 of (ab_08 and chain B))
color salmon, ab_08_VH_paratope
color palegreen, ab_08_VL_paratope
color salmon, ab_08_VH_epitope
color palegreen, ab_08_VL_epitope

# Interface — ab_09
select ab_09_VH_paratope,  byres (ab_09 and chain A within 8.0 of (ab_09 and chain C))
select ab_09_VL_paratope,  byres (ab_09 and chain B within 8.0 of (ab_09 and chain C))
select ab_09_VH_epitope, byres (ab_09 and chain C within 8.0 of (ab_09 and chain A))
select ab_09_VL_epitope, byres (ab_09 and chain C within 8.0 of (ab_09 and chain B))
color salmon, ab_09_VH_paratope
color palegreen, ab_09_VL_paratope
color salmon, ab_09_VH_epitope
color palegreen, ab_09_VL_epitope

# Interface — ab_10
select ab_10_VH_paratope,  byres (ab_10 and chain A within 8.0 of (ab_10 and chain C))
select ab_10_VL_paratope,  byres (ab_10 and chain B within 8.0 of (ab_10 and chain C))
select ab_10_VH_epitope, byres (ab_10 and chain C within 8.0 of (ab_10 and chain A))
select ab_10_VL_epitope, byres (ab_10 and chain C within 8.0 of (ab_10 and chain B))
color salmon, ab_10_VH_paratope
color palegreen, ab_10_VL_paratope
color salmon, ab_10_VH_epitope
color palegreen, ab_10_VL_epitope

# Interface — ab_11
select ab_11_VH_paratope,  byres (ab_11 and chain A within 8.0 of (ab_11 and chain C))
select ab_11_VL_paratope,  byres (ab_11 and chain B within 8.0 of (ab_11 and chain C))
select ab_11_VH_epitope, byres (ab_11 and chain C within 8.0 of (ab_11 and chain A))
select ab_11_VL_epitope, byres (ab_11 and chain C within 8.0 of (ab_11 and chain B))
color salmon, ab_11_VH_paratope
color palegreen, ab_11_VL_paratope
color salmon, ab_11_VH_epitope
color palegreen, ab_11_VL_epitope

# Interface — ab_12
select ab_12_VH_paratope,  byres (ab_12 and chain A within 8.0 of (ab_12 and chain C))
select ab_12_VL_paratope,  byres (ab_12 and chain B within 8.0 of (ab_12 and chain C))
select ab_12_VH_epitope, byres (ab_12 and chain C within 8.0 of (ab_12 and chain A))
select ab_12_VL_epitope, byres (ab_12 and chain C within 8.0 of (ab_12 and chain B))
color orange, ab_12_VH_paratope
color cyan, ab_12_VL_paratope
color orange, ab_12_VH_epitope
color cyan, ab_12_VL_epitope

# Interface — ab_13
select ab_13_VH_paratope,  byres (ab_13 and chain A within 8.0 of (ab_13 and chain C))
select ab_13_VL_paratope,  byres (ab_13 and chain B within 8.0 of (ab_13 and chain C))
select ab_13_VH_epitope, byres (ab_13 and chain C within 8.0 of (ab_13 and chain A))
select ab_13_VL_epitope, byres (ab_13 and chain C within 8.0 of (ab_13 and chain B))
color salmon, ab_13_VH_paratope
color palegreen, ab_13_VL_paratope
color salmon, ab_13_VH_epitope
color palegreen, ab_13_VL_epitope

# Interface — ab_14
select ab_14_VH_paratope,  byres (ab_14 and chain A within 8.0 of (ab_14 and chain C))
select ab_14_VL_paratope,  byres (ab_14 and chain B within 8.0 of (ab_14 and chain C))
select ab_14_VH_epitope, byres (ab_14 and chain C within 8.0 of (ab_14 and chain A))
select ab_14_VL_epitope, byres (ab_14 and chain C within 8.0 of (ab_14 and chain B))
color salmon, ab_14_VH_paratope
color palegreen, ab_14_VL_paratope
color salmon, ab_14_VH_epitope
color palegreen, ab_14_VL_epitope

# Interface — ab_15
select ab_15_VH_paratope,  byres (ab_15 and chain A within 8.0 of (ab_15 and chain C))
select ab_15_VL_paratope,  byres (ab_15 and chain B within 8.0 of (ab_15 and chain C))
select ab_15_VH_epitope, byres (ab_15 and chain C within 8.0 of (ab_15 and chain A))
select ab_15_VL_epitope, byres (ab_15 and chain C within 8.0 of (ab_15 and chain B))
color salmon, ab_15_VH_paratope
color palegreen, ab_15_VL_paratope
color salmon, ab_15_VH_epitope
color palegreen, ab_15_VL_epitope

# Interface — ab_16
select ab_16_VH_paratope,  byres (ab_16 and chain A within 8.0 of (ab_16 and chain C))
select ab_16_VL_paratope,  byres (ab_16 and chain B within 8.0 of (ab_16 and chain C))
select ab_16_VH_epitope, byres (ab_16 and chain C within 8.0 of (ab_16 and chain A))
select ab_16_VL_epitope, byres (ab_16 and chain C within 8.0 of (ab_16 and chain B))
color salmon, ab_16_VH_paratope
color palegreen, ab_16_VL_paratope
color salmon, ab_16_VH_epitope
color palegreen, ab_16_VL_epitope

# Interface — ab_17
select ab_17_VH_paratope,  byres (ab_17 and chain A within 8.0 of (ab_17 and chain C))
select ab_17_VL_paratope,  byres (ab_17 and chain B within 8.0 of (ab_17 and chain C))
select ab_17_VH_epitope, byres (ab_17 and chain C within 8.0 of (ab_17 and chain A))
select ab_17_VL_epitope, byres (ab_17 and chain C within 8.0 of (ab_17 and chain B))
color salmon, ab_17_VH_paratope
color palegreen, ab_17_VL_paratope
color salmon, ab_17_VH_epitope
color palegreen, ab_17_VL_epitope

# Interface — ab_18
select ab_18_VH_paratope,  byres (ab_18 and chain A within 8.0 of (ab_18 and chain C))
select ab_18_VL_paratope,  byres (ab_18 and chain B within 8.0 of (ab_18 and chain C))
select ab_18_VH_epitope, byres (ab_18 and chain C within 8.0 of (ab_18 and chain A))
select ab_18_VL_epitope, byres (ab_18 and chain C within 8.0 of (ab_18 and chain B))
color salmon, ab_18_VH_paratope
color palegreen, ab_18_VL_paratope
color salmon, ab_18_VH_epitope
color palegreen, ab_18_VL_epitope

# ── Antibody: framework transparent, CDR loops opaque ──────────────────────
set cartoon_transparency, 0.7, chain A or chain B

# ab_01 (AATCGGTGTGCATCTA_E38_B)
select ab_01_CDR_H1, ab_01 and chain A and resi 25-36
set cartoon_transparency, 0.0, ab_01 and chain A and resi 25-36
select ab_01_CDR_H2, ab_01 and chain A and resi 52-60
set cartoon_transparency, 0.0, ab_01 and chain A and resi 52-60
select ab_01_CDR_H3, ab_01 and chain A and resi 97-115
set cartoon_transparency, 0.0, ab_01 and chain A and resi 97-115
select ab_01_CDR_L1, ab_01 and chain B and resi 26-33
set cartoon_transparency, 0.0, ab_01 and chain B and resi 26-33
select ab_01_CDR_L2, ab_01 and chain B and resi 49-53
set cartoon_transparency, 0.0, ab_01 and chain B and resi 49-53
select ab_01_CDR_L3, ab_01 and chain B and resi 88-98
set cartoon_transparency, 0.0, ab_01 and chain B and resi 88-98

# ab_02 (ACACCAATCGAATGCT_E19_B)
select ab_02_CDR_H1, ab_02 and chain A and resi 25-34
set cartoon_transparency, 0.0, ab_02 and chain A and resi 25-34
select ab_02_CDR_H2, ab_02 and chain A and resi 50-59
set cartoon_transparency, 0.0, ab_02 and chain A and resi 50-59
select ab_02_CDR_H3, ab_02 and chain A and resi 96-109
set cartoon_transparency, 0.0, ab_02 and chain A and resi 96-109
select ab_02_CDR_L1, ab_02 and chain B and resi 25-33
set cartoon_transparency, 0.0, ab_02 and chain B and resi 25-33
select ab_02_CDR_L2, ab_02 and chain B and resi 49-57
set cartoon_transparency, 0.0, ab_02 and chain B and resi 49-57
select ab_02_CDR_L3, ab_02 and chain B and resi 92-102
set cartoon_transparency, 0.0, ab_02 and chain B and resi 92-102

# ab_03 (ACAGCTAAGACTACAA_E19_B)
select ab_03_CDR_H1, ab_03 and chain A and resi 25-34
set cartoon_transparency, 0.0, ab_03 and chain A and resi 25-34
select ab_03_CDR_H2, ab_03 and chain A and resi 50-59
set cartoon_transparency, 0.0, ab_03 and chain A and resi 50-59
select ab_03_CDR_H3, ab_03 and chain A and resi 96-109
set cartoon_transparency, 0.0, ab_03 and chain A and resi 96-109
select ab_03_CDR_L1, ab_03 and chain B and resi 26-33
set cartoon_transparency, 0.0, ab_03 and chain B and resi 26-33
select ab_03_CDR_L2, ab_03 and chain B and resi 49-53
set cartoon_transparency, 0.0, ab_03 and chain B and resi 49-53
select ab_03_CDR_L3, ab_03 and chain B and resi 88-99
set cartoon_transparency, 0.0, ab_03 and chain B and resi 88-99

# ab_04 (AGAATAGGTTATGCGT_E19_B)
select ab_04_CDR_H1, ab_04 and chain A and resi 25-34
set cartoon_transparency, 0.0, ab_04 and chain A and resi 25-34
select ab_04_CDR_H2, ab_04 and chain A and resi 50-59
set cartoon_transparency, 0.0, ab_04 and chain A and resi 50-59
select ab_04_CDR_H3, ab_04 and chain A and resi 96-109
set cartoon_transparency, 0.0, ab_04 and chain A and resi 96-109
select ab_04_CDR_L1, ab_04 and chain B and resi 25-33
set cartoon_transparency, 0.0, ab_04 and chain B and resi 25-33
select ab_04_CDR_L2, ab_04 and chain B and resi 49-57
set cartoon_transparency, 0.0, ab_04 and chain B and resi 49-57
select ab_04_CDR_L3, ab_04 and chain B and resi 92-102
set cartoon_transparency, 0.0, ab_04 and chain B and resi 92-102

# ab_05 (AGGGAGTGTGGCAAAC_E38_FU1)
select ab_05_CDR_H1, ab_05 and chain A and resi 25-34
set cartoon_transparency, 0.0, ab_05 and chain A and resi 25-34
select ab_05_CDR_H2, ab_05 and chain A and resi 50-59
set cartoon_transparency, 0.0, ab_05 and chain A and resi 50-59
select ab_05_CDR_H3, ab_05 and chain A and resi 96-111
set cartoon_transparency, 0.0, ab_05 and chain A and resi 96-111
select ab_05_CDR_L1, ab_05 and chain B and resi 26-33
set cartoon_transparency, 0.0, ab_05 and chain B and resi 26-33
select ab_05_CDR_L2, ab_05 and chain B and resi 49-53
set cartoon_transparency, 0.0, ab_05 and chain B and resi 49-53
select ab_05_CDR_L3, ab_05 and chain B and resi 88-98
set cartoon_transparency, 0.0, ab_05 and chain B and resi 88-98

# ab_06 (CATGACACAAACTGTC_E38_FU1)
select ab_06_CDR_H1, ab_06 and chain A and resi 25-36
set cartoon_transparency, 0.0, ab_06 and chain A and resi 25-36
select ab_06_CDR_H2, ab_06 and chain A and resi 52-60
set cartoon_transparency, 0.0, ab_06 and chain A and resi 52-60
select ab_06_CDR_H3, ab_06 and chain A and resi 97-115
set cartoon_transparency, 0.0, ab_06 and chain A and resi 97-115
select ab_06_CDR_L1, ab_06 and chain B and resi 26-33
set cartoon_transparency, 0.0, ab_06 and chain B and resi 26-33
select ab_06_CDR_L2, ab_06 and chain B and resi 49-53
set cartoon_transparency, 0.0, ab_06 and chain B and resi 49-53
select ab_06_CDR_L3, ab_06 and chain B and resi 88-98
set cartoon_transparency, 0.0, ab_06 and chain B and resi 88-98

# ab_07 (CTACGTCTCACCCTCA_E19_B)
select ab_07_CDR_H1, ab_07 and chain A and resi 25-34
set cartoon_transparency, 0.0, ab_07 and chain A and resi 25-34
select ab_07_CDR_H2, ab_07 and chain A and resi 50-59
set cartoon_transparency, 0.0, ab_07 and chain A and resi 50-59
select ab_07_CDR_H3, ab_07 and chain A and resi 96-109
set cartoon_transparency, 0.0, ab_07 and chain A and resi 96-109
select ab_07_CDR_L1, ab_07 and chain B and resi 25-33
set cartoon_transparency, 0.0, ab_07 and chain B and resi 25-33
select ab_07_CDR_L2, ab_07 and chain B and resi 49-57
set cartoon_transparency, 0.0, ab_07 and chain B and resi 49-57
select ab_07_CDR_L3, ab_07 and chain B and resi 92-102
set cartoon_transparency, 0.0, ab_07 and chain B and resi 92-102

# ab_08 (CTCAGAACACTTCTGC_E38_B)
select ab_08_CDR_H1, ab_08 and chain A and resi 25-35
set cartoon_transparency, 0.0, ab_08 and chain A and resi 25-35
select ab_08_CDR_H2, ab_08 and chain A and resi 51-59
set cartoon_transparency, 0.0, ab_08 and chain A and resi 51-59
select ab_08_CDR_H3, ab_08 and chain A and resi 96-112
set cartoon_transparency, 0.0, ab_08 and chain A and resi 96-112
select ab_08_CDR_L1, ab_08 and chain B and resi 26-33
set cartoon_transparency, 0.0, ab_08 and chain B and resi 26-33
select ab_08_CDR_L2, ab_08 and chain B and resi 49-53
set cartoon_transparency, 0.0, ab_08 and chain B and resi 49-53
select ab_08_CDR_L3, ab_08 and chain B and resi 88-98
set cartoon_transparency, 0.0, ab_08 and chain B and resi 88-98

# ab_09 (CTTAACTCATCGGGTC_E38_FU1)
select ab_09_CDR_H1, ab_09 and chain A and resi 25-34
set cartoon_transparency, 0.0, ab_09 and chain A and resi 25-34
select ab_09_CDR_H2, ab_09 and chain A and resi 50-59
set cartoon_transparency, 0.0, ab_09 and chain A and resi 50-59
select ab_09_CDR_H3, ab_09 and chain A and resi 96-106
set cartoon_transparency, 0.0, ab_09 and chain A and resi 96-106
select ab_09_CDR_L1, ab_09 and chain B and resi 25-34
set cartoon_transparency, 0.0, ab_09 and chain B and resi 25-34
select ab_09_CDR_L2, ab_09 and chain B and resi 50-54
set cartoon_transparency, 0.0, ab_09 and chain B and resi 50-54
select ab_09_CDR_L3, ab_09 and chain B and resi 89-101
set cartoon_transparency, 0.0, ab_09 and chain B and resi 89-101

# ab_10 (GATGCTAGTACCATCA_E38_FU1)
select ab_10_CDR_H1, ab_10 and chain A and resi 25-34
set cartoon_transparency, 0.0, ab_10 and chain A and resi 25-34
select ab_10_CDR_H2, ab_10 and chain A and resi 50-59
set cartoon_transparency, 0.0, ab_10 and chain A and resi 50-59
select ab_10_CDR_H3, ab_10 and chain A and resi 96-111
set cartoon_transparency, 0.0, ab_10 and chain A and resi 96-111
select ab_10_CDR_L1, ab_10 and chain B and resi 26-33
set cartoon_transparency, 0.0, ab_10 and chain B and resi 26-33
select ab_10_CDR_L2, ab_10 and chain B and resi 49-53
set cartoon_transparency, 0.0, ab_10 and chain B and resi 49-53
select ab_10_CDR_L3, ab_10 and chain B and resi 88-98
set cartoon_transparency, 0.0, ab_10 and chain B and resi 88-98

# ab_11 (GTAGTCATCGTACGGC_E38_FU1)
select ab_11_CDR_H1, ab_11 and chain A and resi 25-34
set cartoon_transparency, 0.0, ab_11 and chain A and resi 25-34
select ab_11_CDR_H2, ab_11 and chain A and resi 50-59
set cartoon_transparency, 0.0, ab_11 and chain A and resi 50-59
select ab_11_CDR_H3, ab_11 and chain A and resi 96-106
set cartoon_transparency, 0.0, ab_11 and chain A and resi 96-106
select ab_11_CDR_L1, ab_11 and chain B and resi 25-34
set cartoon_transparency, 0.0, ab_11 and chain B and resi 25-34
select ab_11_CDR_L2, ab_11 and chain B and resi 50-54
set cartoon_transparency, 0.0, ab_11 and chain B and resi 50-54
select ab_11_CDR_L3, ab_11 and chain B and resi 89-101
set cartoon_transparency, 0.0, ab_11 and chain B and resi 89-101

# ab_12 (TCAACGACACCGCTAG_E38_B)
select ab_12_CDR_H1, ab_12 and chain A and resi 25-34
set cartoon_transparency, 0.0, ab_12 and chain A and resi 25-34
select ab_12_CDR_H2, ab_12 and chain A and resi 50-59
set cartoon_transparency, 0.0, ab_12 and chain A and resi 50-59
select ab_12_CDR_H3, ab_12 and chain A and resi 96-117
set cartoon_transparency, 0.0, ab_12 and chain A and resi 96-117
select ab_12_CDR_L1, ab_12 and chain B and resi 26-33
set cartoon_transparency, 0.0, ab_12 and chain B and resi 26-33
select ab_12_CDR_L2, ab_12 and chain B and resi 49-53
set cartoon_transparency, 0.0, ab_12 and chain B and resi 49-53
select ab_12_CDR_L3, ab_12 and chain B and resi 88-98
set cartoon_transparency, 0.0, ab_12 and chain B and resi 88-98

# ab_13 (TCAGATGAGTTGAGAT_E30_B)
select ab_13_CDR_H1, ab_13 and chain A and resi 25-34
set cartoon_transparency, 0.0, ab_13 and chain A and resi 25-34
select ab_13_CDR_H2, ab_13 and chain A and resi 50-59
set cartoon_transparency, 0.0, ab_13 and chain A and resi 50-59
select ab_13_CDR_H3, ab_13 and chain A and resi 96-119
set cartoon_transparency, 0.0, ab_13 and chain A and resi 96-119
select ab_13_CDR_L1, ab_13 and chain B and resi 26-33
set cartoon_transparency, 0.0, ab_13 and chain B and resi 26-33
select ab_13_CDR_L2, ab_13 and chain B and resi 49-53
set cartoon_transparency, 0.0, ab_13 and chain B and resi 49-53
select ab_13_CDR_L3, ab_13 and chain B and resi 88-98
set cartoon_transparency, 0.0, ab_13 and chain B and resi 88-98

# ab_14 (TCGGTAAAGCGTTTAC_E38_B)
select ab_14_CDR_H1, ab_14 and chain A and resi 25-34
set cartoon_transparency, 0.0, ab_14 and chain A and resi 25-34
select ab_14_CDR_H2, ab_14 and chain A and resi 50-59
set cartoon_transparency, 0.0, ab_14 and chain A and resi 50-59
select ab_14_CDR_H3, ab_14 and chain A and resi 96-111
set cartoon_transparency, 0.0, ab_14 and chain A and resi 96-111
select ab_14_CDR_L1, ab_14 and chain B and resi 26-33
set cartoon_transparency, 0.0, ab_14 and chain B and resi 26-33
select ab_14_CDR_L2, ab_14 and chain B and resi 49-53
set cartoon_transparency, 0.0, ab_14 and chain B and resi 49-53
select ab_14_CDR_L3, ab_14 and chain B and resi 88-98
set cartoon_transparency, 0.0, ab_14 and chain B and resi 88-98

# ab_15 (TGCGTGGCATGAGCGA_E38_B)
select ab_15_CDR_H1, ab_15 and chain A and resi 25-34
set cartoon_transparency, 0.0, ab_15 and chain A and resi 25-34
select ab_15_CDR_H2, ab_15 and chain A and resi 50-59
set cartoon_transparency, 0.0, ab_15 and chain A and resi 50-59
select ab_15_CDR_H3, ab_15 and chain A and resi 96-111
set cartoon_transparency, 0.0, ab_15 and chain A and resi 96-111
select ab_15_CDR_L1, ab_15 and chain B and resi 26-33
set cartoon_transparency, 0.0, ab_15 and chain B and resi 26-33
select ab_15_CDR_L2, ab_15 and chain B and resi 49-53
set cartoon_transparency, 0.0, ab_15 and chain B and resi 49-53
select ab_15_CDR_L3, ab_15 and chain B and resi 88-98
set cartoon_transparency, 0.0, ab_15 and chain B and resi 88-98

# ab_16 (OMECTATUG)
select ab_16_CDR_H1, ab_16 and chain A and resi 26-33
set cartoon_transparency, 0.0, ab_16 and chain A and resi 26-33
select ab_16_CDR_H2, ab_16 and chain A and resi 51-58
set cartoon_transparency, 0.0, ab_16 and chain A and resi 51-58
select ab_16_CDR_H3, ab_16 and chain A and resi 97-107
set cartoon_transparency, 0.0, ab_16 and chain A and resi 97-107
select ab_16_CDR_L1, ab_16 and chain B and resi 27-38
set cartoon_transparency, 0.0, ab_16 and chain B and resi 27-38
select ab_16_CDR_L2, ab_16 and chain B and resi 56-58
set cartoon_transparency, 0.0, ab_16 and chain B and resi 56-58
select ab_16_CDR_L3, ab_16 and chain B and resi 95-103
set cartoon_transparency, 0.0, ab_16 and chain B and resi 95-103

# ab_17 (OSEMITAMAB)
select ab_17_CDR_H1, ab_17 and chain A and resi 26-33
set cartoon_transparency, 0.0, ab_17 and chain A and resi 26-33
select ab_17_CDR_H2, ab_17 and chain A and resi 51-58
set cartoon_transparency, 0.0, ab_17 and chain A and resi 51-58
select ab_17_CDR_H3, ab_17 and chain A and resi 97-107
set cartoon_transparency, 0.0, ab_17 and chain A and resi 97-107
select ab_17_CDR_L1, ab_17 and chain B and resi 27-38
set cartoon_transparency, 0.0, ab_17 and chain B and resi 27-38
select ab_17_CDR_L2, ab_17 and chain B and resi 56-58
set cartoon_transparency, 0.0, ab_17 and chain B and resi 56-58
select ab_17_CDR_L3, ab_17 and chain B and resi 95-103
set cartoon_transparency, 0.0, ab_17 and chain B and resi 95-103

# ab_18 (ZOLBETUXIMAB)
select ab_18_CDR_H1, ab_18 and chain A and resi 26-33
set cartoon_transparency, 0.0, ab_18 and chain A and resi 26-33
select ab_18_CDR_H2, ab_18 and chain A and resi 51-58
set cartoon_transparency, 0.0, ab_18 and chain A and resi 51-58
select ab_18_CDR_H3, ab_18 and chain A and resi 97-107
set cartoon_transparency, 0.0, ab_18 and chain A and resi 97-107
select ab_18_CDR_L1, ab_18 and chain B and resi 27-38
set cartoon_transparency, 0.0, ab_18 and chain B and resi 27-38
select ab_18_CDR_L2, ab_18 and chain B and resi 56-58
set cartoon_transparency, 0.0, ab_18 and chain B and resi 56-58
select ab_18_CDR_L3, ab_18 and chain B and resi 95-103
set cartoon_transparency, 0.0, ab_18 and chain B and resi 95-103

# ── Finalise ───────────────────────────────────────────────────────────────
deselect
zoom all