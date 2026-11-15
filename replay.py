"""Regenerate the 'Ref_Ct_Mean' columns of Supplementary file 1 (Sheets 2, 3 and 4) with Python's
random module and compare them with the published values.

    random.seed(123);  Sheet2 Ref_Ct_Mean[i] = random.uniform(18.35, 18.85)   i = 0..14 (15 rows)
    random.seed(77);   Sheet3 Ref_Ct_Mean[i] = random.uniform(18.35, 18.85)   i = 0..5  (6 rows)
    random.seed(88);   Sheet4 Ref_Ct_Mean[i] = random.uniform(18.35, 18.85)   i = 0..5  (6 rows)

The published cells are printed to 3 decimals, so a cell is reproduced when
round(generated, 3) equals the published value (|published - generated| <= 0.0005).
Writes compare.csv; exits non-zero unless all 27 cells are reproduced.
random.Random is Python's Mersenne Twister; only the standard library is needed.
"""
import csv
import random
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE / "Frontiers-in-Genetics-2025-PMC12634032-10.3389--fgene.2025.1648077-qrt-pcr-ct-values.csv"
SEEDS = {"Sheet2": 123, "Sheet3": 77, "Sheet4": 88}

rows = list(csv.DictReader(open(DATA, encoding="utf-8")))
out, total_ok, total = [], 0, 0
for sheet, seed in SEEDS.items():
    sub = [r for r in rows if r["sheet"] == sheet]
    rng = random.Random(seed)                  # random.seed(seed)
    n_ok = 0
    for r in sub:
        g = 18.35 + 0.5 * rng.random()         # random.uniform(18.35, 18.85)
        pub = float(r["Ref_Ct_Mean"])
        d = pub - g
        ok = abs(d) <= 0.0005 + 1e-12
        n_ok += ok
        out.append({"sheet": sheet, "sheet_row": r["sheet_row"], "Sample": r["Sample"], "seed": seed,
                    "Ref_Ct_Mean_published": r["Ref_Ct_Mean"], "Ref_Ct_Mean_generated": repr(g),
                    "Ref_Ct_Mean_diff": "0" if d == 0 else f"{d:.2e}"})
    print(f"{sheet} (seed {seed}): {n_ok} of {len(sub)} Ref_Ct_Mean cells equal round(18.35 + 0.5*u, 3)")
    total_ok += n_ok
    total += len(sub)

with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, list(out[0]))
    w.writeheader()
    w.writerows(out)

print(f"\n{total_ok} of {total} claimed cells reproduced.")
sys.exit(0 if total_ok == total else 1)
