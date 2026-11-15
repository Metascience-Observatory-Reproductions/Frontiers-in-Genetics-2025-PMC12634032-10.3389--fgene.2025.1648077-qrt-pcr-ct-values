"""Consistency checks on Supplementary file 1 that need no generator (except check 6, which
scans other seeds with Python's random module). Run: python checks.py
"""
import csv
import math
import random
from pathlib import Path

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
rows = list(csv.DictReader(open(HERE / "Frontiers-in-Genetics-2025-PMC12634032-10.3389--fgene.2025.1648077-qrt-pcr-ct-values.csv", encoding="utf-8")))
for r in rows:
    for k in ("Ct_Mean", "Ref_Ct_Mean", "Ct_Mean_minus_Ref", "F_2^-Ct", "F_div_G"):
        r[k] = float(r[k])
sheets = {s: [r for r in rows if r["sheet"] == s] for s in ("Sheet2", "Sheet3", "Sheet4")}
arr = lambda s, k: np.array([r[k] for r in sheets[s]])
groups = {  # (sheet, first row index, last row index + 1): group label as printed
    "Sheet2": [(i, i + 3) for i in range(0, 15, 3)], "Sheet3": [(0, 3), (3, 6)], "Sheet4": [(0, 3), (3, 6)]}

print("1. Row arithmetic (all 27 rows of Sheets 2-4)")
for s in sheets:
    ct, ref, d, F = (arr(s, k) for k in ("Ct_Mean", "Ref_Ct_Mean", "Ct_Mean_minus_Ref", "F_2^-Ct"))
    print(f"   {s}: max|Ct_Mean - Ref_Ct_Mean - Ct_Mean_minus_Ref| = {np.abs(ct - ref - d).max():.1e};"
          f" max|F_2^-Ct - 2^-(Ct_Mean_minus_Ref)| = {np.abs(F - 2.0 ** -d).max():.1e}")

print("2. Group summaries recomputed (F_div_G = F / mean F of the first group of the sheet; Mean, SD = group mean and sample SD)")
worst = 0.0
for s in sheets:
    F, G = arr(s, "F_2^-Ct"), arr(s, "F_div_G")
    worst = max(worst, np.abs(G - F / F[:3].mean()).max())
    for a, b in groups[s]:
        m, sd = float(sheets[s][a]["Mean"]), float(sheets[s][a]["SD"])
        worst = max(worst, abs(G[a:b].mean() - m), abs(G[a:b].std(ddof=1) - sd))
        print(f"   {s} {sheets[s][a]['Sample']:<16} Mean {m:.4f} (recomputed {G[a:b].mean():.4f})  SD {sd:.4f} (recomputed {G[a:b].std(ddof=1):.4f})")
print(f"   largest difference over all of these: {worst:.1e}")

print("3. The 27 F_div_G values are two-decimal fold changes passed through a 3-decimal Ct difference")
hit, chance = 0, []
for s in sheets:
    for r in sheets[s]:
        t = round(r["F_div_G"], 2)
        d = r["Ct_Mean_minus_Ref"]
        hit += round(-math.log2(0.00095 * t), 3) == d
        # chance for this row: among 3-decimal differences within +-0.05 of the published one, the share
        # whose F_div_G (computed the same way) lies within the same rounding of a two-decimal number
        cand = [d + k / 1000 for k in range(-50, 51)]
        ok = [c for c in cand if round(-math.log2(0.00095 * round(2 ** -c / 0.00095, 2)), 3) == c]
        chance.append(len(ok) / len(cand))
print(f"   diff == round(-log2(0.00095 * round(F_div_G, 2)), 3): {hit} of 27 rows")
print(f"   share of 3-decimal differences near each row's that would pass: min {min(chance):.2f}, max {max(chance):.2f},"
      f" product over 27 rows {np.prod(chance):.1e}")
print("   fold targets by group:")
for s in sheets:
    for a, b in groups[s]:
        print(f"     {s} {sheets[s][a]['Sample']:<16}", [round(r['F_div_G'], 2) for r in sheets[s][a:b]])

print("4. Repeated values across sheets")
for s in sheets:
    a = groups[s][0]
    print(f"   {s} first group {sheets[s][a[0]]['Sample']}: Ct_Mean_minus_Ref", [r['Ct_Mean_minus_Ref'] for r in sheets[s][a[0]:a[1]]])
s3 = sorted(r["Ct_Mean_minus_Ref"] for r in sheets["Sheet3"][:3]); s4 = sorted(r["Ct_Mean_minus_Ref"] for r in sheets["Sheet4"][:3])
print("   Sheet3 'Scramble' and Sheet4 'NC' hold the same three differences (same multiset):", s3 == s4,
      "; their Ref_Ct_Mean values differ:", [r["Ref_Ct_Mean"] for r in sheets["Sheet3"][:3]], [r["Ref_Ct_Mean"] for r in sheets["Sheet4"][:3]])
print("   Sheet2 'RWPE-1' shares one difference (10.04) with them; SD of Sheet3 and Sheet4 control groups:",
      sheets["Sheet3"][0]["SD"], sheets["Sheet4"][0]["SD"])

print("5. Ref_Ct_Mean range and the Primer column")
allref = np.concatenate([arr(s, "Ref_Ct_Mean") for s in sheets])
print(f"   all 27 Ref_Ct_Mean values lie in [{allref.min()}, {allref.max()}] (the Sheet2 recipe covers [18.35, 18.85))")
print("   Sheet2 'Primer' runs", sheets["Sheet2"][0]["Primer"], "...", sheets["Sheet2"][-1]["Primer"], "(a different label per well);",
      "Sheets 3-4 repeat", sheets["Sheet3"][0]["Primer"], "; 'Reference' is spelled", sheets["Sheet2"][0]["Reference"], "throughout")

print("6. Sheet3 / Sheet4 Ref_Ct_Mean (6 values each, below the detector's 8-value minimum): scan of other seeds, same recipe 18.35 + 0.5*u")
targets = {"Sheet3": arr("Sheet3", "Ref_Ct_Mean"), "Sheet4": arr("Sheet4", "Ref_Ct_Mean")}
found = {k: [] for k in targets}
for seed in range(0, 3000):
    r = random.Random(seed)
    u = np.array([r.random() for _ in range(300)])
    g = 18.35 + 0.5 * u
    for k, t in targets.items():
        for off in range(0, 300 - 6 + 1):
            if np.all(np.abs(g[off:off + 6] - t) <= 0.0005 + 1e-12):
                found[k].append((seed, off))
for k in targets:
    print(f"   {k}: windows of 6 matching 18.35 + 0.5*u, seeds 0-2999, offsets 0-294: {found[k] or 'none'}")
r123 = random.Random(123)
g123 = 18.35 + 0.5 * np.array([r123.random() for _ in range(300)])
print("   (seed 123 positions 15-20, i.e. the draws right after Sheet2:", np.round(g123[15:21], 3), "-- not Sheet3 or Sheet4)")
p1 = 0.001 / 0.5   # chance that one draw falls within +-0.0005 of a given 3-decimal value
print(f"   chance expectation: 6 values at +-0.0005 over a 0.5 range -> p = {p1 ** 6:.1e} per window; x {3000 * 295} windows per sheet = {p1 ** 6 * 3000 * 295:.1e} expected false windows")

print("7. The paper's own statistics (Figure 5C, Figure 6A and 6F, Figure 5B)")
ctrl = arr("Sheet2", "F_div_G")[:3]
for a, b in groups["Sheet2"][1:]:
    x = arr("Sheet2", "F_div_G")[a:b]
    print(f"   Sheet2 {sheets['Sheet2'][a]['Sample']:<6} vs RWPE-1: mean {x.mean():.2f}; Student t-test p = {stats.ttest_ind(x, ctrl).pvalue:.1e}; n per group = {len(x)}")
for s, lab in (("Sheet3", "si"), ("Sheet4", "sh")):
    G = arr(s, "F_div_G")
    print(f"   {s} ({lab}) knockdown: mean relative expression {G[3:].mean():.3f} -> reduction {100 * (1 - G[3:].mean()):.1f}% (text: 'approximately 80% reduction'); t-test p = {stats.ttest_ind(G[3:], G[:3]).pvalue:.1e}")
s1 = list(csv.DictReader(open(HERE / "Frontiers-in-Genetics-2025-PMC12634032-10.3389--fgene.2025.1648077-qrt-pcr-ct-values_sheet1.csv", encoding="utf-8")))
pairs = [(float(r["tumor"]), float(r["normal"])) for r in s1 if r["tumor"] != "" and r["normal"] != ""]
tm, nm = np.array(pairs).T
print(f"   Sheet1: {len(s1)} sample rows, {len(pairs)} complete tumor/normal pairs (Figure 5B legend: 49 PCa samples);"
      f" mean tumor {tm.mean():.2f}, normal {nm.mean():.2f}; paired t-test p = {stats.ttest_rel(tm, nm).pvalue:.1e}")
vals = np.concatenate([tm, nm])
print(f"   Sheet1: values equal to log2(k + 1) for an integer k: {int(np.sum(np.abs(2 ** vals - 1 - np.round(2 ** vals - 1)) < 1e-6))} of {len(vals)}"
      " (a log2(x + 1) transform of counts, as the Methods describe for the TCGA data)")
