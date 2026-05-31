# Multi-complex AlphaBridge view — cutoff 8.0Å
# 5 complexes loaded: ab_03 (highest WALLE), ab_12 (lowest WALLE), ab_16/17/18 (therapeutics)
# Superimposed on antigen chain C (reference: ab_16)

# Object name mapping:
#   ab_03  =  csv_03_acagctaagactacaa_e19_b   [highest WALLE-affinity]
#   ab_12  =  csv_12_tcaacgacaccgctag_e38_b   [lowest  WALLE-affinity]
#   ab_16  =  gsrs_omectatug                  [therapeutic, alignment reference]
#   ab_17  =  gsrs_osemitamab                 [therapeutic]
#   ab_18  =  gsrs_zolbetuximab               [therapeutic]

# Commented-out objects (uncomment load + super + colour blocks together):
#   ab_01  =  csv_01_aatcggtgtgcatcta_e38_b
#   ab_02  =  csv_02_acaccaatcgaatgct_e19_b
#   ab_04  =  csv_04_agaataggttatgcgt_e19_b
#   ab_05  =  csv_05_agggagtgtggcaaac_e38_fu1
#   ab_06  =  csv_06_catgacacaaactgtc_e38_fu1
#   ab_07  =  csv_07_ctacgtctcaccctca_e19_b
#   ab_08  =  csv_08_ctcagaacacttctgc_e38_b
#   ab_09  =  csv_09_cttaactcatcgggtc_e38_fu1
#   ab_10  =  csv_10_gatgctagtaccatca_e38_fu1
#   ab_11  =  csv_11_gtagtcatcgtacggc_e38_fu1
#   ab_13  =  csv_13_tcagatgagttgagat_e30_b
#   ab_14  =  csv_14_tcggtaaagcgtttac_e38_b
#   ab_15  =  csv_15_tgcgtggcatgagcga_e38_b

# ── Load structures ────────────────────────────────────────────────────────────
# Set working directory first — avoids absolute path issues:
# cd /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1

load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/gsrs_omectatug/fold_omectatug_model_0.cif, ab_16
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/gsrs_osemitamab/fold_osemitamab_model_0.cif, ab_17
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/gsrs_zolbetuximab/fold_zolbetuximab_model_0.cif, ab_18
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/csv_03_acagctaagactacaa_e19_b/fold_csv_03_acagctaagactacaa_e19_b_model_0.cif, ab_03
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/csv_12_tcaacgacaccgctag_e38_b/fold_csv_12_tcaacgacaccgctag_e38_b_model_0.cif, ab_12

# Unloaded — uncomment if needed:
# load .../csv_01_.../fold_..._model_0.cif, ab_01
# load .../csv_02_.../fold_..._model_0.cif, ab_02
# load .../csv_04_.../fold_..._model_0.cif, ab_04
# load .../csv_05_.../fold_..._model_0.cif, ab_05
# load .../csv_06_.../fold_..._model_0.cif, ab_06
# load .../csv_07_.../fold_..._model_0.cif, ab_07
# load .../csv_08_.../fold_..._model_0.cif, ab_08
# load .../csv_09_.../fold_..._model_0.cif, ab_09
# load .../csv_10_.../fold_..._model_0.cif, ab_10
# load .../csv_11_.../fold_..._model_0.cif, ab_11
# load .../csv_13_.../fold_..._model_0.cif, ab_13
# load .../csv_14_.../fold_..._model_0.cif, ab_14
# load .../csv_15_.../fold_..._model_0.cif, ab_15

# ── Global appearance ──────────────────────────────────────────────────────────
hide everything

# Antigen: cartoon, trim disordered tail (chain C only), semi-transparent grey
show cartoon, chain C
hide cartoon, chain C and resi 200-999
color grey70, chain C
set cartoon_transparency, 0.2, chain C

# ── Align all loaded complexes on antigen (chain C), reference = ab_16 ────────
super ab_03 and chain C, ab_16 and chain C
super ab_12 and chain C, ab_16 and chain C
super ab_17 and chain C, ab_16 and chain C
super ab_18 and chain C, ab_16 and chain C

# Unloaded — uncomment together with load lines above:
# super ab_01 and chain C, ab_16 and chain C
# super ab_02 and chain C, ab_16 and chain C
# super ab_04 and chain C, ab_16 and chain C
# super ab_05 and chain C, ab_16 and chain C
# super ab_06 and chain C, ab_16 and chain C
# super ab_07 and chain C, ab_16 and chain C
# super ab_08 and chain C, ab_16 and chain C
# super ab_09 and chain C, ab_16 and chain C
# super ab_10 and chain C, ab_16 and chain C
# super ab_11 and chain C, ab_16 and chain C
# super ab_13 and chain C, ab_16 and chain C
# super ab_14 and chain C, ab_16 and chain C
# super ab_15 and chain C, ab_16 and chain C

# ── Interface colouring ────────────────────────────────────────────────────────
# Legend:
#   red       = VH paratope (chain A)
#   green     = VL paratope (chain B)
#   salmon    = epitope contacted by VH only
#   palegreen = epitope contacted by VL only
#   purple    = epitope contacted by both VH + VL
#   yellow    = epitope (ab_03 VH, distinct colour for highest-affinity highlight)
#   blue      = epitope (ab_03 VL)
#   orange    = epitope (ab_12 VH, distinct colour for lowest-affinity highlight)
#   cyan      = epitope (ab_12 VL)

# csv_03_acagctaagactacaa_e19_b  [highest WALLE-affinity]
select ab_03_paratope_VH, ab_03 and chain A and resi 27+28+29+30+31+57+75+101+102+103
color red, ab_03_paratope_VH
select ab_03_paratope_VL, ab_03 and chain B and resi 92+93+94
color green, ab_03_paratope_VL
select ab_03_epitope_VH, ab_03 and chain C and resi 35+36+37+45+52+53+54+62+63+64+71+72+73+153+165+166+167
color yellow, ab_03_epitope_VH
select ab_03_epitope_VL, ab_03 and chain C and resi 67+68
color blue, ab_03_epitope_VL

# csv_12_tcaacgacaccgctag_e38_b  [lowest WALLE-affinity]
select ab_12_paratope_VH, ab_12 and chain A and resi 1+26+27+28+29+30+56+57+102+103+104+105+106+107+108
color red, ab_12_paratope_VH
select ab_12_paratope_VL, ab_12 and chain B and resi 55+56
color green, ab_12_paratope_VL
select ab_12_epitope_VH, ab_12 and chain C and resi 33+52+71+72+146+150+162+163+164+165+166+167
color orange, ab_12_epitope_VH
select ab_12_epitope_VL, ab_12 and chain C and resi 38+39+40+41
color cyan, ab_12_epitope_VL

# gsrs_omectatug  [therapeutic, alignment reference]
select ab_16_paratope_VH, ab_16 and chain A and resi 1+27+28+29+30+31+32+33+55+56+57+99+100+101+102+103+104
color red, ab_16_paratope_VH
select ab_16_paratope_VL, ab_16 and chain B and resi 31+38+98+99
color green, ab_16_paratope_VL
select ab_16_epitope_VH, ab_16 and chain C and resi 38+39+40+41+42+43+52+64+65+66+67+162+163+164+165+166+167
color salmon, ab_16_epitope_VH
select ab_16_epitope_VL, ab_16 and chain C and resi 56+57+58
color palegreen, ab_16_epitope_VL

# gsrs_osemitamab  [therapeutic]
select ab_17_paratope_VH, ab_17 and chain A and resi 28+29+30+31+32+33+50+51+52+53+54+55+56+57+58+59+99+100+101+102+103
color red, ab_17_paratope_VH
select ab_17_paratope_VL, ab_17 and chain B and resi 1+98+99+100+101
color green, ab_17_paratope_VL
select ab_17_epitope_VH, ab_17 and chain C and resi 38+39+40+41+42+43+56+57+58
color salmon, ab_17_epitope_VH
select ab_17_epitope_VL, ab_17 and chain C and resi 162+163+164+165+166
color palegreen, ab_17_epitope_VL

# gsrs_zolbetuximab  [therapeutic]
select ab_18_paratope_VH, ab_18 and chain A and resi 27+28+29+30+31+32+54+55+103
color red, ab_18_paratope_VH
select ab_18_paratope_VL, ab_18 and chain B and resi 32+33+34+35+58+59+97+98+99+100
color green, ab_18_paratope_VL
select ab_18_epitope_VH, ab_18 and chain C and resi 40+41+42+43+44+56+57+58
color salmon, ab_18_epitope_VH
select ab_18_epitope_VL, ab_18 and chain C and resi 71+72+73+142+143+144+145+146+147+148+149+150+162+163+164
color palegreen, ab_18_epitope_VL
select ab_18_epitope_both, ab_18 and chain C and resi 165
color purple, ab_18_epitope_both

# Unloaded — uncomment together with load + super lines above:
# csv_01
# select ab_01_paratope_VH, ab_01 and chain A and resi 32+56+57+58+104+105
# color red, ab_01_paratope_VH
# select ab_01_paratope_VL, ab_01 and chain B and resi 30+31+52+92+93+94
# color green, ab_01_paratope_VL
# select ab_01_epitope_VH, ab_01 and chain C and resi 45+52+53+54+58+59+60+61+62
# color salmon, ab_01_epitope_VH
# select ab_01_epitope_VL, ab_01 and chain C and resi 36+37+38+39+40+41+162+163+164+165
# color palegreen, ab_01_epitope_VL
#
# csv_02
# select ab_02_paratope_VH, ab_02 and chain A and resi 28+29+30+31+52+53+54+55+56+57+58+59+60+73+74+75+76+101+102+103
# color red, ab_02_paratope_VH
# select ab_02_paratope_VL, ab_02 and chain B and resi 97+98+99
# color green, ab_02_paratope_VL
# select ab_02_epitope_VH, ab_02 and chain C and resi 33+34+35+36+37+38+39+40+41+42+43+44+45+52+53+54+55+56+62+63+69+70+71+72+73+74+75+76+150+151+152+153+154+164+165+166+167+168+169
# color salmon, ab_02_epitope_VH
# select ab_02_epitope_VL, ab_02 and chain C and resi 64+65+66+67
# color palegreen, ab_02_epitope_VL
# select ab_02_epitope_both, ab_02 and chain C and resi 68
# color purple, ab_02_epitope_both
#
# csv_04
# select ab_04_paratope_VH, ab_04 and chain A and resi 31+54+55+56+57+58+71+72+73+74+100+101+102+103
# color red, ab_04_paratope_VH
# select ab_04_paratope_VL, ab_04 and chain B and resi 31+97
# color green, ab_04_paratope_VL
# select ab_04_epitope_VH, ab_04 and chain C and resi 35+36+37+47+51+52+53+63+64+65+66+71+72+73+150+165+166+167
# color salmon, ab_04_epitope_VH
# select ab_04_epitope_VL, ab_04 and chain C and resi 39+40+41+42+43+56
# color palegreen, ab_04_epitope_VL
# select ab_04_epitope_both, ab_04 and chain C and resi 38
# color purple, ab_04_epitope_both
#
# csv_05
# select ab_05_paratope_VH, ab_05 and chain A and resi 1+26+27+28+54+55+56+57
# color red, ab_05_paratope_VH
# select ab_05_paratope_VL, ab_05 and chain B and resi 53+54+55+56
# color green, ab_05_paratope_VL
# select ab_05_epitope_VH, ab_05 and chain C and resi 71+72+73+150+162+163+164+165
# color salmon, ab_05_epitope_VH
# select ab_05_epitope_VL, ab_05 and chain C and resi 38+39+40+41+56+57
# color palegreen, ab_05_epitope_VL
#
# csv_06
# select ab_06_paratope_VH, ab_06 and chain A and resi 58+59+60+103+108
# color red, ab_06_paratope_VH
# select ab_06_paratope_VL, ab_06 and chain B and resi 1+93+94
# color green, ab_06_paratope_VL
# select ab_06_epitope_VH, ab_06 and chain C and resi 58+59+60+61+62+63+64+65+66+67
# color salmon, ab_06_epitope_VH
# select ab_06_epitope_VL, ab_06 and chain C and resi 41+42+43+54+55+56
# color palegreen, ab_06_epitope_VL
#
# csv_07
# select ab_07_paratope_VH, ab_07 and chain A and resi 26+27+28+29+30+31+55+56+57+58+59+74+75+100+101+102+103
# color red, ab_07_paratope_VH
# select ab_07_paratope_VL, ab_07 and chain B and resi 31+97+98
# color green, ab_07_paratope_VL
# select ab_07_epitope_VH, ab_07 and chain C and resi 33+34+35+40+41+42+43+51+52+56+57+66+67+68+69+70+71+72+73+149+150+151+152+153+162+163+164+165+166+167
# color salmon, ab_07_epitope_VH
# select ab_07_epitope_VL, ab_07 and chain C and resi 60+61+62+63+64+65
# color palegreen, ab_07_epitope_VL
#
# csv_08  [note: no VL epitope contacts detected]
# select ab_08_paratope_VH, ab_08 and chain A and resi 32+57+58+59+60+101+102+103+104+105+106
# color red, ab_08_paratope_VH
# select ab_08_paratope_VL, ab_08 and chain B and resi 94
# color green, ab_08_paratope_VL
# select ab_08_epitope_VH, ab_08 and chain C and resi 43+44+45+54+60+61+62+63+64+65+66+68+69+70+71+72+73
# color salmon, ab_08_epitope_VH
# select ab_08_epitope_both, ab_08 and chain C and resi 67
# color purple, ab_08_epitope_both
#
# csv_09
# select ab_09_paratope_VH, ab_09 and chain A and resi 32+100+101
# color red, ab_09_paratope_VH
# select ab_09_paratope_VL, ab_09 and chain B and resi 30+31+32+33+52+94+95+96+97
# color green, ab_09_paratope_VL
# select ab_09_epitope_VH, ab_09 and chain C and resi 54+62+63+64
# color salmon, ab_09_epitope_VH
# select ab_09_epitope_VL, ab_09 and chain C and resi 40+41+42+43+44+45+56+57+58
# color palegreen, ab_09_epitope_VL
#
# csv_10  [note: VH-only contacts, no VL paratope or epitope detected]
# select ab_10_paratope_VH, ab_10 and chain A and resi 1+2+26+27+28+56+57
# color red, ab_10_paratope_VH
# select ab_10_epitope_VH, ab_10 and chain C and resi 35+36+37+38+71+72+73+165+166+167
# color salmon, ab_10_epitope_VH
#
# csv_11
# select ab_11_paratope_VH, ab_11 and chain A and resi 31+32+100+101
# color red, ab_11_paratope_VH
# select ab_11_paratope_VL, ab_11 and chain B and resi 30+31+32+33+52+94+95+96+97
# color green, ab_11_paratope_VL
# select ab_11_epitope_VH, ab_11 and chain C and resi 54+62+63+64+65
# color salmon, ab_11_epitope_VH
# select ab_11_epitope_VL, ab_11 and chain C and resi 35+40+41+42+43+44+45+56+57+58
# color palegreen, ab_11_epitope_VL
#
# csv_13
# select ab_13_paratope_VH, ab_13 and chain A and resi 59+108+109+110+111+112+113
# color red, ab_13_paratope_VH
# select ab_13_paratope_VL, ab_13 and chain B and resi 93+94+95
# color green, ab_13_paratope_VL
# select ab_13_epitope_VH, ab_13 and chain C and resi 60+61+62+63+64+65+66+71
# color salmon, ab_13_epitope_VH
# select ab_13_epitope_VL, ab_13 and chain C and resi 68
# color palegreen, ab_13_epitope_VL
# select ab_13_epitope_both, ab_13 and chain C and resi 67
# color purple, ab_13_epitope_both
#
# csv_14
# select ab_14_paratope_VH, ab_14 and chain A and resi 25+26+27+28+54+75+76+77+100+101+102+103+104+105+106
# color red, ab_14_paratope_VH
# select ab_14_paratope_VL, ab_14 and chain B and resi 31+50+51+52+53
# color green, ab_14_paratope_VL
# select ab_14_epitope_VH, ab_14 and chain C and resi 33+34+35+36+37+54+67+68+69+70+71+72+73+74+146+147+165+166+167
# color salmon, ab_14_epitope_VH
# select ab_14_epitope_VL, ab_14 and chain C and resi 150+151+152+153+154
# color palegreen, ab_14_epitope_VL
#
# csv_15
# select ab_15_paratope_VH, ab_15 and chain A and resi 56+57+58+59+101
# color red, ab_15_paratope_VH
# select ab_15_paratope_VL, ab_15 and chain B and resi 27+28+29+30+66+67+68+69+70+93+94
# color green, ab_15_paratope_VL
# select ab_15_epitope_VH, ab_15 and chain C and resi 38+154+155+156+157
# color salmon, ab_15_epitope_VH
# select ab_15_epitope_VL, ab_15 and chain C and resi 47+52+66+67+71+72+73+146+147+148+149+150+151+152
# color palegreen, ab_15_epitope_VL
# select ab_15_epitope_both, ab_15 and chain C and resi 153
# color purple, ab_15_epitope_both

# ── Master epitope selection (loaded complexes only) ──────────────────────────
select all_epitopes, \
    ab_03_epitope_VH or ab_03_epitope_VL or \
    ab_12_epitope_VH or ab_12_epitope_VL or \
    ab_16_epitope_VH or ab_16_epitope_VL or \
    ab_17_epitope_VH or ab_17_epitope_VL or \
    ab_18_epitope_VH or ab_18_epitope_VL or ab_18_epitope_both

# ── Final view ────────────────────────────────────────────────────────────────
# Hide antibody chains — antigen + epitope highlights only
hide everything, chain A or chain B

deselect
zoom all_epitopes
