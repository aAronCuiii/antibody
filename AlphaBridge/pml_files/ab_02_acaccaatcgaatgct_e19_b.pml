# AlphaBridge — ab_02 (ACACCAATCGAATGCT_E19_B)
# Best WALLE model: fold_csv_02_acaccaatcgaatgct_e19_b_model_0.cif  (score: -0.1657)
# Chains: A=VH  B=VL  C=antigen (CLDN18.2)

# ── Load ab_16 as alignment reference, then target antibody ────────────────
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/gsrs_omectatug/fold_omectatug_model_2.cif, ab_16
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/csv_02_acaccaatcgaatgct_e19_b/fold_csv_02_acaccaatcgaatgct_e19_b_model_0.cif, ab_02

# ── Align target chain C onto ab_16 chain C, then remove reference ─────────
super ab_02 and chain C, ab_16 and chain C
delete ab_16

# ── Global appearance ──────────────────────────────────────────────────────
hide everything
show cartoon, ab_02
color grey70, ab_02

# ── Antigen: scaffold transparent, ECL1/ECL2 opaque ────────────────────────
set cartoon_transparency, 0.7, ab_02 and chain C
set cartoon_transparency, 0.0, ab_02 and chain C and resi 28-76
set cartoon_transparency, 0.0, ab_02 and chain C and resi 141-159

# ECL selections
select ECL1, ab_02 and chain C and resi 28-76
select ECL2, ab_02 and chain C and resi 141-159

# Interface — ab_02
select VH_paratope,  byres (ab_02 and chain A within 8.0 of (ab_02 and chain C))
select VL_paratope,  byres (ab_02 and chain B within 8.0 of (ab_02 and chain C))
select VH_epitope, byres (ab_02 and chain C within 8.0 of (ab_02 and chain A))
select VL_epitope, byres (ab_02 and chain C within 8.0 of (ab_02 and chain B))
color salmon, VH_paratope
color palegreen, VL_paratope
color salmon, VH_epitope
color palegreen, VL_epitope

# ── Antibody: framework transparent, CDR loops opaque ──────────────────────
set cartoon_transparency, 0.7, ab_02 and (chain A or chain B)

# CDR selections (no colour change)
select CDR_H1, ab_02 and chain A and resi 25-34
set cartoon_transparency, 0.0, ab_02 and chain A and resi 25-34
select CDR_H2, ab_02 and chain A and resi 50-59
set cartoon_transparency, 0.0, ab_02 and chain A and resi 50-59
select CDR_H3, ab_02 and chain A and resi 96-109
set cartoon_transparency, 0.0, ab_02 and chain A and resi 96-109
select CDR_L1, ab_02 and chain B and resi 25-33
set cartoon_transparency, 0.0, ab_02 and chain B and resi 25-33
select CDR_L2, ab_02 and chain B and resi 49-57
set cartoon_transparency, 0.0, ab_02 and chain B and resi 49-57
select CDR_L3, ab_02 and chain B and resi 92-102
set cartoon_transparency, 0.0, ab_02 and chain B and resi 92-102

# ── Finalise ───────────────────────────────────────────────────────────────
deselect
zoom all