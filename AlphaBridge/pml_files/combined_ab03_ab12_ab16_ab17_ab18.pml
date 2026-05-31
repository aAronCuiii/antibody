# AlphaBridge — combined view: ab_03, ab_12, ab_16, ab_17, ab_18
# Best WALLE model per antibody, aligned on antigen chain C
# Reference: ab_16 (Omectatug)
# Chains: A=VH  B=VL  C=antigen (CLDN18.2)

# Object mapping:
#   ab_03  =  ACAGCTAAGACTACAA_E19_B  (score: 0.1022)  VH=yellow  VL=blue
#   ab_12  =  TCAACGACACCGCTAG_E38_B  (score: -1.0562)  VH=orange  VL=cyan
#   ab_16  =  OMECTATUG  (score: 0.3270)  VH=salmon  VL=palegreen
#   ab_17  =  OSEMITAMAB  (score: 0.3437)  VH=salmon  VL=palegreen
#   ab_18  =  ZOLBETUXIMAB  (score: 0.1048)  VH=salmon  VL=palegreen

# ── Load (ab_16 first) ───────────────────────────────────────────────────
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/gsrs_omectatug/fold_omectatug_model_2.cif, ab_16
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/csv_03_acagctaagactacaa_e19_b/fold_csv_03_acagctaagactacaa_e19_b_model_2.cif, ab_03
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/csv_12_tcaacgacaccgctag_e38_b/fold_csv_12_tcaacgacaccgctag_e38_b_model_1.cif, ab_12
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/gsrs_osemitamab/fold_osemitamab_model_2.cif, ab_17
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/gsrs_zolbetuximab/fold_zolbetuximab_model_2.cif, ab_18

# ── Global appearance ──────────────────────────────────────────────────────
hide everything
show cartoon, chain A or chain B or chain C
color grey70, all

# ── Align on chain C, reference = ab_16 ──────────────────────────────────
super ab_03 and chain C and (resi 28-76 or resi 141-159), ab_16 and chain C and (resi 28-76 or resi 141-159)
super ab_12 and chain C and (resi 28-76 or resi 141-159), ab_16 and chain C and (resi 28-76 or resi 141-159)
super ab_17 and chain C and (resi 28-76 or resi 141-159), ab_16 and chain C and (resi 28-76 or resi 141-159)
super ab_18 and chain C and (resi 28-76 or resi 141-159), ab_16 and chain C and (resi 28-76 or resi 141-159)

# ── Antigen: scaffold transparent, ECL opaque (all chain C shown) ───────────
set cartoon_transparency, 0.7, chain C
set cartoon_transparency, 0.0, chain C and resi 28-76
set cartoon_transparency, 0.0, chain C and resi 141-159

# ECL selections (per object)
select ab_03_ECL1, ab_03 and chain C and resi 28-76
select ab_03_ECL2, ab_03 and chain C and resi 141-159
select ab_12_ECL1, ab_12 and chain C and resi 28-76
select ab_12_ECL2, ab_12 and chain C and resi 141-159
select ab_16_ECL1, ab_16 and chain C and resi 28-76
select ab_16_ECL2, ab_16 and chain C and resi 141-159
select ab_17_ECL1, ab_17 and chain C and resi 28-76
select ab_17_ECL2, ab_17 and chain C and resi 141-159
select ab_18_ECL1, ab_18 and chain C and resi 28-76
select ab_18_ECL2, ab_18 and chain C and resi 141-159

# ── Interface per complex ───────────────────────────────────────────────────
# Interface — ab_03
select ab_03_VH_paratope,  byres (ab_03 and chain A within 8.0 of (ab_03 and chain C))
select ab_03_VL_paratope,  byres (ab_03 and chain B within 8.0 of (ab_03 and chain C))
select ab_03_VH_epitope, byres (ab_03 and chain C within 8.0 of (ab_03 and chain A))
select ab_03_VL_epitope, byres (ab_03 and chain C within 8.0 of (ab_03 and chain B))
color yellow, ab_03_VH_paratope
color blue, ab_03_VL_paratope
color yellow, ab_03_VH_epitope
color blue, ab_03_VL_epitope

# Interface — ab_12
select ab_12_VH_paratope,  byres (ab_12 and chain A within 8.0 of (ab_12 and chain C))
select ab_12_VL_paratope,  byres (ab_12 and chain B within 8.0 of (ab_12 and chain C))
select ab_12_VH_epitope, byres (ab_12 and chain C within 8.0 of (ab_12 and chain A))
select ab_12_VL_epitope, byres (ab_12 and chain C within 8.0 of (ab_12 and chain B))
color orange, ab_12_VH_paratope
color cyan, ab_12_VL_paratope
color orange, ab_12_VH_epitope
color cyan, ab_12_VL_epitope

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