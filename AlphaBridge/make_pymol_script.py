"""
generate_pml.py
---------------
Generates:
  - 18 individual PML files (one per antibody, best WALLE model)
      Each loads ab_16 first as alignment reference, aligns, then deletes ab_16.
  - combined_5.pml  — ab_03, ab_12, ab_16, ab_17, ab_18
  - combined_all.pml — all 18 antibodies

Interface coloring (antibody + antigen sides, split by chain):
  VH contacts (chain A) → VH colour per object
  VL contacts (chain B) → VL colour per object

ECL1/ECL2 and CDR1-3: transparency only, no colour change.
"""

import pandas as pd
import os

# ── Config ────────────────────────────────────────────────────────────────────
WALLE_FILE = "walle_scores_seed1.xlsx"
CDR_FILE   = "bcr_cdr_vj_summary_filtered.csv"
OUTPUT_DIR = "pml_files"
BASE       = "/Users/aaroncui/Desktop/antibody/AlphaBridge/af3_outputs/seed1"
CUTOFF     = 8.0
ECL1       = (28, 76)
ECL2       = (141, 159)
REF_OBJ    = "ab_16"
COMBINED_5 = ["ab_03", "ab_12", "ab_16", "ab_17", "ab_18"]

# Per-object interface colour scheme (VH colour, VL colour)
# Default for BCR antibodies not listed: salmon / palegreen
COLOURS = {
    "ab_03": ("yellow",  "blue"),
    "ab_12": ("orange",  "cyan"),
    "ab_16": ("salmon",  "palegreen"),
    "ab_17": ("salmon",  "palegreen"),
    "ab_18": ("salmon",  "palegreen"),
}
DEFAULT_COLOURS = ("salmon", "palegreen")

def get_colours(obj):
    return COLOURS.get(obj, DEFAULT_COLOURS)

# ── Helpers ───────────────────────────────────────────────────────────────────
def obj_name(row):
    d = row["complex_dir"]
    if d.startswith("csv_"):
        return f"ab_{int(d.split('_')[1]):02d}"
    return {"gsrs_omectatug": "ab_16",
            "gsrs_osemitamab": "ab_17",
            "gsrs_zolbetuximab": "ab_18"}[d]

def fix_cif(cif):
    """The gsrs_ prefix appears in the directory but not the actual CIF filename."""
    return cif.replace("fold_gsrs_", "fold_")

def find_pos(cdr_seq, var_seq):
    p = var_seq.find(cdr_seq)
    return (p + 1, p + len(cdr_seq)) if p != -1 else None

CDR_DEFS = [
    ("H_CDR1", "A", "CDR_H1"),
    ("H_CDR2", "A", "CDR_H2"),
    ("H_CDR3", "A", "CDR_H3"),
    ("L_CDR1", "B", "CDR_L1"),
    ("L_CDR2", "B", "CDR_L2"),
    ("L_CDR3", "B", "CDR_L3"),
]

def cdr_lines(obj, ab_id, cdr_idx, sel_prefix=""):
    """PML lines: select CDRs + set opaque. No colour change."""
    L = []
    if ab_id not in cdr_idx.index:
        return [f"# WARNING: {ab_id} not found in CDR CSV"]
    row = cdr_idx.loc[ab_id]
    hvar, lvar = row["H_variable"], row["L_variable"]
    for col, chain, label in CDR_DEFS:
        pos = find_pos(row[col], hvar if chain == "A" else lvar)
        if pos is None:
            L.append(f"# WARNING: {label} not found for {ab_id}")
            continue
        s, e = pos
        sel = f"{sel_prefix}{label}" if sel_prefix else label
        L.append(f"select {sel}, {obj} and chain {chain} and resi {s}-{e}")
        L.append(f"set cartoon_transparency, 0.0, {obj} and chain {chain} and resi {s}-{e}")
    return L

def interface_lines(obj, vh_col, vl_col, sel_prefix=""):
    """
    PML lines: select VH/VL interface residues (both antibody and antigen sides)
    and colour by VH/VL scheme. Residues that overlap VH+VL contacts are
    covered by the last colour command (VL), which is acceptable.
    """
    p = sel_prefix
    # Antibody side
    vh_ab  = f"{p}VH_paratope" if p else "VH_paratope"
    vl_ab  = f"{p}VL_paratope" if p else "VL_paratope"
    # Antigen side
    vh_epi = f"{p}VH_epitope"  if p else "VH_epitope"
    vl_epi = f"{p}VL_epitope"  if p else "VL_epitope"

    return [
        f"# Interface — {obj}",
        f"select {vh_ab},  byres ({obj} and chain A within {CUTOFF} of ({obj} and chain C))",
        f"select {vl_ab},  byres ({obj} and chain B within {CUTOFF} of ({obj} and chain C))",
        f"select {vh_epi}, byres ({obj} and chain C within {CUTOFF} of ({obj} and chain A))",
        f"select {vl_epi}, byres ({obj} and chain C within {CUTOFF} of ({obj} and chain B))",
        f"color {vh_col}, {vh_ab}",
        f"color {vl_col}, {vl_ab}",
        f"color {vh_col}, {vh_epi}",
        f"color {vl_col}, {vl_epi}",
    ]

# ── Load data ─────────────────────────────────────────────────────────────────
df_walle = pd.read_excel(WALLE_FILE)
df_cdr   = pd.read_csv(CDR_FILE)

best = (df_walle[df_walle["status"] == "ok"]
        .loc[df_walle.groupby("antibody_id")["score"].idxmax()]
        .reset_index(drop=True))
best["obj"] = best.apply(obj_name, axis=1)
best = best.sort_values("obj").reset_index(drop=True)
cdr_idx = df_cdr.set_index("Id")
os.makedirs(OUTPUT_DIR, exist_ok=True)

ref_row = best[best["obj"] == REF_OBJ].iloc[0]

# ── Individual file generator ─────────────────────────────────────────────────
def make_individual(row):
    obj    = row["obj"]
    ab_id  = row["antibody_id"]
    cif    = row["cif"]
    d      = row["complex_dir"]
    score  = row["score"]
    vh_col, vl_col = get_colours(obj)

    L = [
        f"# AlphaBridge — {obj} ({ab_id})",
        f"# Best WALLE model: {cif}  (score: {score:.4f})",
        f"# Chains: A=VH  B=VL  C=antigen (CLDN18.2)",
        "",
    ]

    # If this IS ab_16, no need to load reference
    if obj == REF_OBJ:
        L += [
            "# ── Load ──────────────────────────────────────────────────────────────────",
            f"load {BASE}/{d}/{fix_cif(cif)}, {obj}",
        ]
    else:
        L += [
            "# ── Load ab_16 as alignment reference, then target antibody ────────────────",
            f"load {BASE}/{ref_row['complex_dir']}/{fix_cif(ref_row['cif'])}, {REF_OBJ}",
            f"load {BASE}/{d}/{fix_cif(cif)}, {obj}",
            "",
            "# ── Align target chain C onto ab_16 chain C, then remove reference ─────────",
            f"super {obj} and chain C, {REF_OBJ} and chain C",
            f"delete {REF_OBJ}",
        ]

    L += [
        "",
        "# ── Global appearance ──────────────────────────────────────────────────────",
        "hide everything",
        f"show cartoon, {obj}",
        f"color grey70, {obj}",
        "",
        "# ── Antigen: scaffold transparent, ECL1/ECL2 opaque ────────────────────────",
        f"set cartoon_transparency, 0.7, {obj} and chain C",
        f"set cartoon_transparency, 0.0, {obj} and chain C and resi {ECL1[0]}-{ECL1[1]}",
        f"set cartoon_transparency, 0.0, {obj} and chain C and resi {ECL2[0]}-{ECL2[1]}",
        "",
        "# ECL selections",
        f"select ECL1, {obj} and chain C and resi {ECL1[0]}-{ECL1[1]}",
        f"select ECL2, {obj} and chain C and resi {ECL2[0]}-{ECL2[1]}",
        "",
    ]

    L += interface_lines(obj, vh_col, vl_col)

    L += [
        "",
        "# ── Antibody: framework transparent, CDR loops opaque ──────────────────────",
        f"set cartoon_transparency, 0.7, {obj} and (chain A or chain B)",
        "",
        "# CDR selections (no colour change)",
    ]
    L += cdr_lines(obj, ab_id, cdr_idx)

    L += [
        "",
        "# ── Finalise ───────────────────────────────────────────────────────────────",
        "deselect",
        "zoom all",
    ]
    return "\n".join(L)


# ── Combined file generator ───────────────────────────────────────────────────
def make_combined(rows, filename_label):
    obj_list = list(rows["obj"])
    ref = rows[rows["obj"] == REF_OBJ].iloc[0]

    L = [
        f"# AlphaBridge — combined view: {', '.join(obj_list)}",
        "# Best WALLE model per antibody, aligned on antigen chain C",
        f"# Reference: {REF_OBJ} (Omectatug)",
        "# Chains: A=VH  B=VL  C=antigen (CLDN18.2)",
        "",
        "# Object mapping:",
    ]
    for _, r in rows.iterrows():
        vh_col, vl_col = get_colours(r["obj"])
        L.append(f"#   {r['obj']}  =  {r['antibody_id']}  "
                 f"(score: {r['score']:.4f})  VH={vh_col}  VL={vl_col}")

    # Load ref first
    L += [
        "",
        f"# ── Load ({REF_OBJ} first) ───────────────────────────────────────────────────",
        f"load {BASE}/{ref['complex_dir']}/{fix_cif(ref['cif'])}, {REF_OBJ}",
    ]
    for _, r in rows.iterrows():
        if r["obj"] != REF_OBJ:
            L.append(f"load {BASE}/{r['complex_dir']}/{fix_cif(r['cif'])}, {r['obj']}")

    L += [
        "",
        "# ── Global appearance ──────────────────────────────────────────────────────",
        "hide everything",
        "show cartoon, chain A or chain B or chain C",
        "color grey70, all",
        "",
        f"# ── Align on chain C, reference = {REF_OBJ} ──────────────────────────────────",
    ]
    ecl_sel = f"chain C and (resi {ECL1[0]}-{ECL1[1]} or resi {ECL2[0]}-{ECL2[1]})"
    for _, r in rows.iterrows():
        if r["obj"] != REF_OBJ:
            L.append(f"super {r['obj']} and {ecl_sel}, {REF_OBJ} and {ecl_sel}")

    L += [
        "",
        "# ── Antigen: scaffold transparent, ECL opaque (all chain C shown) ───────────",
    ]
    L += [
        "set cartoon_transparency, 0.7, chain C",
        f"set cartoon_transparency, 0.0, chain C and resi {ECL1[0]}-{ECL1[1]}",
        f"set cartoon_transparency, 0.0, chain C and resi {ECL2[0]}-{ECL2[1]}",
        "",
        "# ECL selections (per object)",
    ]
    for _, r in rows.iterrows():
        obj = r["obj"]
        L.append(f"select {obj}_ECL1, {obj} and chain C and resi {ECL1[0]}-{ECL1[1]}")
        L.append(f"select {obj}_ECL2, {obj} and chain C and resi {ECL2[0]}-{ECL2[1]}")

    L += [
        "",
        "# ── Interface per complex ───────────────────────────────────────────────────",
    ]
    for _, r in rows.iterrows():
        vh_col, vl_col = get_colours(r["obj"])
        L += interface_lines(r["obj"], vh_col, vl_col, sel_prefix=f"{r['obj']}_")
        L.append("")

    L += [
        "# ── Antibody: framework transparent, CDR loops opaque ──────────────────────",
        "set cartoon_transparency, 0.7, chain A or chain B",
        "",
    ]
    for _, r in rows.iterrows():
        L.append(f"# {r['obj']} ({r['antibody_id']})")
        L += cdr_lines(r["obj"], r["antibody_id"], cdr_idx, sel_prefix=f"{r['obj']}_")
        L.append("")

    L += [
        "# ── Finalise ───────────────────────────────────────────────────────────────",
        "deselect",
        "zoom all",
    ]
    return "\n".join(L)


# ── Write all files ───────────────────────────────────────────────────────────
for _, row in best.iterrows():
    name = f"{row['obj']}_{row['antibody_id'].lower()}.pml"
    path = os.path.join(OUTPUT_DIR, name)
    with open(path, "w") as f:
        f.write(make_individual(row))
    print(f"Written: {path}")

combined5 = best[best["obj"].isin(COMBINED_5)].copy()
path5 = os.path.join(OUTPUT_DIR, "combined_ab03_ab12_ab16_ab17_ab18.pml")
with open(path5, "w") as f:
    f.write(make_combined(combined5, "5"))
print(f"Written: {path5}")

path_all = os.path.join(OUTPUT_DIR, "combined_all_18.pml")
with open(path_all, "w") as f:
    f.write(make_combined(best, "all18"))
print(f"Written: {path_all}")

print(f"\nDone — {len(best) + 2} files written to '{OUTPUT_DIR}/'")