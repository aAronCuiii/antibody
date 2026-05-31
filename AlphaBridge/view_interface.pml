# ── AlphaBridge interface visualisation ───────────────────────────────
# Sample  : csv_01_AATCGGTGTGCATCTA_E38_B
# Cutoff  : 8.0 Å
# VH chain: A   VL chain: B   Antigen: C

# Load structure
load /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/csv_01_aatcggtgtgcatcta_e38_b/fold_csv_01_aatcggtgtgcatcta_e38_b_model_0.cif, complex
create /Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1/csv_02_acaccaatcgaatgct_e19_b/fold_csv_02_acaccaatcgaatgct_e19_b_model_0.cif, complex


# Global appearance
hide everything, complex
show cartoon, complex
color grey80, complex

# ── Antibody paratope ─────────────────────────────────────────────────
select paratope_VH, chain A and resi 32+56+57+58+104+105
color red, paratope_VH
show sticks, paratope_VH

select paratope_VL, chain B and resi 30+31+52+92+93+94
color green, paratope_VL
show sticks, paratope_VL

# ── Antigen epitope ───────────────────────────────────────────────────
select epitope_VH_only, chain C and resi 45+52+53+54+58+59+60+61+62
color salmon, epitope_VH_only
show sticks, epitope_VH_only
select epitope_VL_only, chain C and resi 36+37+38+39+40+41+162+163+164+165
color palegreen, epitope_VL_only
show sticks, epitope_VL_only

# ── Convenience selections ────────────────────────────────────────────
select antibody, chain A or chain B
select antigen,  chain C
select all_paratope, paratope_VH or paratope_VL
select all_epitope,  epitope_VH_only or epitope_VL_only or epitope_both

# ── View ──────────────────────────────────────────────────────────────
deselect
zoom all_epitope
set cartoon_transparency, 0.4, antibody
set cartoon_transparency, 0.2, antigen

# Colour legend:
#   red      = VH paratope (chain A contacts)
#   green    = VL paratope (chain B contacts)
#   salmon   = antigen epitope touched by VH only
#   palegreen= antigen epitope touched by VL only
#   purple   = antigen epitope touched by both VH and VL
#   grey80   = non-interface regions
