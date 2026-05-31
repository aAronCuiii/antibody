# AlphaBridge — ab_18 (ZOLBETUXIMAB)
# Best WALLE model: fold_gsrs_zolbetuximab_model_2.cif  (score: 0.1048)
# Chains: A=VH  B=VL  C=antigen (CLDN18.2)

# ── Load ab_16 as alignment reference, then target antibody ────────────────
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/gsrs_omectatug/fold_omectatug_model_2.cif, ab_16
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/gsrs_zolbetuximab/fold_zolbetuximab_model_2.cif, ab_18

# ── Align target chain C onto ab_16 chain C, then remove reference ─────────
super ab_18 and chain C, ab_16 and chain C
delete ab_16

# ── Global appearance ──────────────────────────────────────────────────────
hide everything
show cartoon, ab_18
color grey70, ab_18

# ── Antigen: scaffold transparent, ECL1/ECL2 opaque ────────────────────────
set cartoon_transparency, 0.7, ab_18 and chain C
set cartoon_transparency, 0.0, ab_18 and chain C and resi 28-76
set cartoon_transparency, 0.0, ab_18 and chain C and resi 141-159

# ECL selections
select ECL1, ab_18 and chain C and resi 28-76
select ECL2, ab_18 and chain C and resi 141-159

# Interface — ab_18
select VH_paratope,  byres (ab_18 and chain A within 8.0 of (ab_18 and chain C))
select VL_paratope,  byres (ab_18 and chain B within 8.0 of (ab_18 and chain C))
select VH_epitope, byres (ab_18 and chain C within 8.0 of (ab_18 and chain A))
select VL_epitope, byres (ab_18 and chain C within 8.0 of (ab_18 and chain B))
color salmon, VH_paratope
color palegreen, VL_paratope
color salmon, VH_epitope
color palegreen, VL_epitope

# ── Antibody: framework transparent, CDR loops opaque ──────────────────────
set cartoon_transparency, 0.7, ab_18 and (chain A or chain B)

# CDR selections (no colour change)
select CDR_H1, ab_18 and chain A and resi 26-33
set cartoon_transparency, 0.0, ab_18 and chain A and resi 26-33
select CDR_H2, ab_18 and chain A and resi 51-58
set cartoon_transparency, 0.0, ab_18 and chain A and resi 51-58
select CDR_H3, ab_18 and chain A and resi 97-107
set cartoon_transparency, 0.0, ab_18 and chain A and resi 97-107
select CDR_L1, ab_18 and chain B and resi 27-38
set cartoon_transparency, 0.0, ab_18 and chain B and resi 27-38
select CDR_L2, ab_18 and chain B and resi 56-58
set cartoon_transparency, 0.0, ab_18 and chain B and resi 56-58
select CDR_L3, ab_18 and chain B and resi 95-103
set cartoon_transparency, 0.0, ab_18 and chain B and resi 95-103

# ── Finalise ───────────────────────────────────────────────────────────────
deselect
zoom all