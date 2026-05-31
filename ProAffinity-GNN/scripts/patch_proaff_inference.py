from pathlib import Path
import re

INFER_PY = Path("ProAffinity-GNN_inference/ProAffinity-GNN_inference.py")
txt = INFER_PY.read_text()

# ---- (A) print device once (idempotent) ----
if "USING DEVICE:" not in txt:
    m = re.search(r"^\s*import\s+torch\s*$", txt, flags=re.M)
    if not m:
        raise RuntimeError("Could not find a standalone `import torch` line to patch.")
    insert = (
        "\n# ---- patched: device print ----\n"
        "device = torch.device('cuda:0' if torch.cuda.is_available() else 'cpu')\n"
        "print('USING DEVICE:', device, flush=True)\n"
        "# ------------------------------\n"
    )
    txt = txt[:m.end()] + insert + txt[m.end():]

# ---- (B) make model.pkl path robust (idempotent) ----
# Replace any torch.load('...model.pkl') with Path(__file__).parent/'model.pkl'
pattern = r"torch\.load\(\s*['\"]([^'\"]*model\.pkl)['\"]\s*\)"
if re.search(pattern, txt):
    txt = re.sub(
        pattern,
        "torch.load((__import__('pathlib').Path(__file__).resolve().parent / 'model.pkl'), map_location='cpu')",
        txt
    )

INFER_PY.write_text(txt)
print("Patched:", INFER_PY)
