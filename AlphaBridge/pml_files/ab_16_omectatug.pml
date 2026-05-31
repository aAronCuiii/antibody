# AlphaBridge — ab_16 (OMECTATUG)
# Best WALLE model: fold_gsrs_omectatug_model_2.cif  (score: 0.3270)
# Chains: A=VH  B=VL  C=antigen (CLDN18.2)

# ── Load ──────────────────────────────────────────────────────────────────
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/gsrs_omectatug/fold_omectatug_model_2.cif, ab_16

# ── Global appearance ──────────────────────────────────────────────────────
hide everything
show cartoon, ab_16
color grey70, ab_16

# ── Antigen: scaffold transparent, ECL1/ECL2 opaque ────────────────────────
set cartoon_transparency, 0.7, ab_16 and chain C
set cartoon_transparency, 0.0, ab_16 and chain C and resi 28-76
set cartoon_transparency, 0.0, ab_16 and chain C and resi 141-159

# ECL selections
select ECL1, ab_16 and chain C and resi 28-76
select ECL2, ab_16 and chain C and resi 141-159

# Interface — ab_16
select VH_paratope,  byres (ab_16 and chain A within 8.0 of (ab_16 and chain C))
select VL_paratope,  byres (ab_16 and chain B within 8.0 of (ab_16 and chain C))
select VH_epitope, byres (ab_16 and chain C within 8.0 of (ab_16 and chain A))
select VL_epitope, byres (ab_16 and chain C within 8.0 of (ab_16 and chain B))
color salmon, VH_paratope
color palegreen, VL_paratope
color salmon, VH_epitope
color palegreen, VL_epitope

# ── Antibody: framework transparent, CDR loops opaque ──────────────────────
set cartoon_transparency, 0.7, ab_16 and (chain A or chain B)

# CDR selections (no colour change)
select CDR_H1, ab_16 and chain A and resi 26-33
set cartoon_transparency, 0.0, ab_16 and chain A and resi 26-33
select CDR_H2, ab_16 and chain A and resi 51-58
set cartoon_transparency, 0.0, ab_16 and chain A and resi 51-58
select CDR_H3, ab_16 and chain A and resi 97-107
set cartoon_transparency, 0.0, ab_16 and chain A and resi 97-107
select CDR_L1, ab_16 and chain B and resi 27-38
set cartoon_transparency, 0.0, ab_16 and chain B and resi 27-38
select CDR_L2, ab_16 and chain B and resi 56-58
set cartoon_transparency, 0.0, ab_16 and chain B and resi 56-58
select CDR_L3, ab_16 and chain B and resi 95-103
set cartoon_transparency, 0.0, ab_16 and chain B and resi 95-103

# ── Finalise ───────────────────────────────────────────────────────────────
deselect
zoom all