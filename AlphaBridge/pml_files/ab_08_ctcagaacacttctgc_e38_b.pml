# AlphaBridge — ab_08 (CTCAGAACACTTCTGC_E38_B)
# Best WALLE model: fold_csv_08_ctcagaacacttctgc_e38_b_model_1.cif  (score: -0.0525)
# Chains: A=VH  B=VL  C=antigen (CLDN18.2)

# ── Load ab_16 as alignment reference, then target antibody ────────────────
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/gsrs_omectatug/fold_omectatug_model_2.cif, ab_16
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/csv_08_ctcagaacacttctgc_e38_b/fold_csv_08_ctcagaacacttctgc_e38_b_model_1.cif, ab_08

# ── Align target chain C onto ab_16 chain C, then remove reference ─────────
super ab_08 and chain C, ab_16 and chain C
delete ab_16

# ── Global appearance ──────────────────────────────────────────────────────
hide everything
show cartoon, ab_08
color grey70, ab_08

# ── Antigen: scaffold transparent, ECL1/ECL2 opaque ────────────────────────
set cartoon_transparency, 0.7, ab_08 and chain C
set cartoon_transparency, 0.0, ab_08 and chain C and resi 28-76
set cartoon_transparency, 0.0, ab_08 and chain C and resi 141-159

# ECL selections
select ECL1, ab_08 and chain C and resi 28-76
select ECL2, ab_08 and chain C and resi 141-159

# Interface — ab_08
select VH_paratope,  byres (ab_08 and chain A within 8.0 of (ab_08 and chain C))
select VL_paratope,  byres (ab_08 and chain B within 8.0 of (ab_08 and chain C))
select VH_epitope, byres (ab_08 and chain C within 8.0 of (ab_08 and chain A))
select VL_epitope, byres (ab_08 and chain C within 8.0 of (ab_08 and chain B))
color salmon, VH_paratope
color palegreen, VL_paratope
color salmon, VH_epitope
color palegreen, VL_epitope

# ── Antibody: framework transparent, CDR loops opaque ──────────────────────
set cartoon_transparency, 0.7, ab_08 and (chain A or chain B)

# CDR selections (no colour change)
select CDR_H1, ab_08 and chain A and resi 25-35
set cartoon_transparency, 0.0, ab_08 and chain A and resi 25-35
select CDR_H2, ab_08 and chain A and resi 51-59
set cartoon_transparency, 0.0, ab_08 and chain A and resi 51-59
select CDR_H3, ab_08 and chain A and resi 96-112
set cartoon_transparency, 0.0, ab_08 and chain A and resi 96-112
select CDR_L1, ab_08 and chain B and resi 26-33
set cartoon_transparency, 0.0, ab_08 and chain B and resi 26-33
select CDR_L2, ab_08 and chain B and resi 49-53
set cartoon_transparency, 0.0, ab_08 and chain B and resi 49-53
select CDR_L3, ab_08 and chain B and resi 88-98
set cartoon_transparency, 0.0, ab_08 and chain B and resi 88-98

# ── Finalise ───────────────────────────────────────────────────────────────
deselect
zoom all