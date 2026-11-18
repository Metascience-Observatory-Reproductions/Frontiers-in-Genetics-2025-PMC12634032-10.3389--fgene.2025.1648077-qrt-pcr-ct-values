# Reproducing data in "ST8SIA6-AS1 serves as a prognostic biomarker in cancer and exhibits oncogenic properties in prostate cancer" with a random number generator

**Summary**

- In the supplementary spreadsheet `Supplementaryfile1.xlsx`, the `Ref_Ct_Mean` column (the GAPDH reference Ct of each qRT-PCR well) is equal to the output of Python's `random` generator, as `random.uniform(18.35, 18.85)` printed to 3 decimals: 15 cells on Sheet2 (seed 123), 6 on Sheet3 (seed 77), 6 on Sheet4 (seed 88), **27 of 27 cells** in all.
- The paper presents these as laboratory measurements ("Total RNA was extracted from tissues and cultured cells ...", Materials and methods). It does not say any value was generated or simulated.
- The other columns of those sheets are arithmetic on `Ref_Ct_Mean` and on a `Ct_Mean_minus_Ref` column. All 27 `Ct_Mean_minus_Ref` values are what two-decimal fold changes (0.94, 1.06, 2.17, 0.23, ...) give when passed through the sheet's own formulas. These fold changes are not reproduced by any generator we tried.
- The group means on these sheets appear to be what Figures 5C, 6A and 6F plot (relative expression, read visually), so the generated cells sit at the start of the chain that produces the reported fold changes.

## Paper

Yaoan Wen, Jiangbin Yang, Shuyuan Zhan, Yuanjing Huang, Guoqiang Chen, Song Zheng, Shaoxing Zhu. "ST8SIA6-AS1 serves as a prognostic biomarker in cancer and exhibits oncogenic properties in prostate cancer". *Frontiers in Genetics*, 2025, volume 16, article 1648077.
DOI: [10.3389/fgene.2025.1648077](https://doi.org/10.3389/fgene.2025.1648077) · Europe PMC: [PMC12634032](https://europepmc.org/article/PMC/PMC12634032)

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## Dataset

`Supplementaryfile1.xlsx` (PMC Open Access supplement) has four sheets. Sheet1 holds log2-transformed TCGA expression values for tumour and normal samples. Sheets 2 to 4 hold qRT-PCR results with the columns `Sample, Primer, Reference, Ct_Mean, Ref_Ct_Mean, Ct_Mean_minus_Ref, F_2^-Ct, F_div_G, Mean, SD`:

- Sheet2: five cell lines (RWPE-1, LNCaP, 22RV1, PC-3, DU145), three wells each.
- Sheet3: `Scramble` and `si-sT8SlA6-As1`, three wells each.
- Sheet4: `NC` and `sh-sT8SlA6-As1`, three wells each.

What the paper says about them:

- Materials and methods, 2.6: "Total RNA was extracted from tissues and cultured cells using TRIzol reagent (Invitrogen)." and "Glyceraldehyde-3-phosphate dehydrogenase (GAPDH) was used as the endogenous reference for normalizing ST8SIA6-AS1 expression levels."
- Figure 5 caption, (C): "Relative RNA expression of ST8SIA6-AS1 in normal human prostate epithelial cells (RWPE-1) and PCa cell lines (LNCaP, 22Rv1, PC-3, DU145), normalized to GAPDH (data presented as mean ± SEM, n = 3 independent experiments)."
- Figure 6 caption, (F): "qRT-PCR validation of stable ST8SIA6-AS1 knockdown in PC-3 cells (data presented as mean ± SEM, n = 3 independent experiments)."
- Data availability statement: "Meta-analysis summary statistics and wet-lab raw images are provided in the Supplementary Material or can be obtained from the corresponding author upon reasonable request."
- The only use of "randomly" is for "five randomly selected microscopic fields" in the migration assay, which is a different measurement. We found no sentence about simulated, synthetic or generated values.

## Finding

```python
import random
random.seed(123)                                        # Sheet2, 15 rows
sheet2 = [random.uniform(18.35, 18.85) for _ in range(15)]
random.seed(77)                                         # Sheet3, 6 rows
sheet3 = [random.uniform(18.35, 18.85) for _ in range(6)]
random.seed(88)                                         # Sheet4, 6 rows
sheet4 = [random.uniform(18.35, 18.85) for _ in range(6)]
# Ref_Ct_Mean = round(value, 3)
```

- Each block starts at stream position 0 of its own seed, and the draws run down the rows in order with no gaps.
- The values are uniform on [18.35, 18.85), 3 decimals. The range is the same on all three sheets.
- Only Sheet2 is above the detector's minimum length (8 values); the two 6-value blocks were found by a scan of 3,000 seeds (`checks.py`, check 6), where about 6e-11 false windows per sheet are expected.
- The `Ct_Mean` column equals `Ref_Ct_Mean + Ct_Mean_minus_Ref` in all 27 rows, using the **printed (rounded)** `Ref_Ct_Mean`. `F_2^-Ct` is `2^-(Ct_Mean_minus_Ref)`, `F_div_G` is `F_2^-Ct` divided by the mean `F_2^-Ct` of the first group of the sheet, and `Mean` and `SD` are the group mean and sample SD of `F_div_G` (`checks.py`, checks 1 and 2).
- The paper does not say that any of these values was simulated or generated.

Run the replay with `python replay.py`. It prints, as its last line:

```
27 of 27 claimed cells reproduced.
```

## Published vs generated values

Built from `compare.csv` (full-precision generator output and the differences are there).

<table>
<tr><th rowspan="2">Sheet</th><th rowspan="2">Row</th><th rowspan="2">Sample</th><th rowspan="2">Seed</th><th colspan="2">Ref_Ct_Mean</th></tr>
<tr><th>published</th><th>generated (rounded as printed)</th></tr>
<tr><td>Sheet2</td><td>2</td><td>RWPE-1</td><td>123</td><td>18.376</td><td>18.376</td></tr>
<tr><td>Sheet2</td><td>3</td><td>RWPE-1</td><td>123</td><td>18.394</td><td>18.394</td></tr>
<tr><td>Sheet2</td><td>4</td><td>RWPE-1</td><td>123</td><td>18.554</td><td>18.554</td></tr>
<tr><td>Sheet2</td><td>5</td><td>LNCaP</td><td>123</td><td>18.404</td><td>18.404</td></tr>
<tr><td>Sheet2</td><td>6</td><td>LNCaP</td><td>123</td><td>18.801</td><td>18.801</td></tr>
<tr><td>Sheet2</td><td>7</td><td>LNCaP</td><td>123</td><td>18.369</td><td>18.369</td></tr>
<tr><td>Sheet2</td><td>8</td><td>22RV1</td><td>123</td><td>18.618</td><td>18.618</td></tr>
<tr><td>Sheet2</td><td>9</td><td>22RV1</td><td>123</td><td>18.516</td><td>18.516</td></tr>
<tr><td>Sheet2</td><td>10</td><td>22RV1</td><td>123</td><td>18.776</td><td>18.776</td></tr>
<tr><td>Sheet2</td><td>11</td><td>PC-3</td><td>123</td><td>18.430</td><td>18.430</td></tr>
<tr><td>Sheet2</td><td>12</td><td>PC-3</td><td>123</td><td>18.519</td><td>18.519</td></tr>
<tr><td>Sheet2</td><td>13</td><td>PC-3</td><td>123</td><td>18.517</td><td>18.517</td></tr>
<tr><td>Sheet2</td><td>14</td><td>DU145</td><td>123</td><td>18.473</td><td>18.473</td></tr>
<tr><td>Sheet2</td><td>15</td><td>DU145</td><td>123</td><td>18.351</td><td>18.351</td></tr>
<tr><td>Sheet2</td><td>16</td><td>DU145</td><td>123</td><td>18.568</td><td>18.568</td></tr>
<tr><td>Sheet3</td><td>2</td><td>Scramble</td><td>77</td><td>18.750</td><td>18.750</td></tr>
<tr><td>Sheet3</td><td>3</td><td>Scramble</td><td>77</td><td>18.513</td><td>18.513</td></tr>
<tr><td>Sheet3</td><td>4</td><td>Scramble</td><td>77</td><td>18.470</td><td>18.470</td></tr>
<tr><td>Sheet3</td><td>5</td><td>si-sT8SlA6-As1</td><td>77</td><td>18.761</td><td>18.761</td></tr>
<tr><td>Sheet3</td><td>6</td><td>si-sT8SlA6-As1</td><td>77</td><td>18.408</td><td>18.408</td></tr>
<tr><td>Sheet3</td><td>7</td><td>si-sT8SlA6-As1</td><td>77</td><td>18.588</td><td>18.588</td></tr>
<tr><td>Sheet4</td><td>2</td><td>NC</td><td>88</td><td>18.549</td><td>18.549</td></tr>
<tr><td>Sheet4</td><td>3</td><td>NC</td><td>88</td><td>18.445</td><td>18.445</td></tr>
<tr><td>Sheet4</td><td>4</td><td>NC</td><td>88</td><td>18.801</td><td>18.801</td></tr>
<tr><td>Sheet4</td><td>5</td><td>sh-sT8SlA6-As1</td><td>88</td><td>18.663</td><td>18.663</td></tr>
<tr><td>Sheet4</td><td>6</td><td>sh-sT8SlA6-As1</td><td>88</td><td>18.613</td><td>18.613</td></tr>
<tr><td>Sheet4</td><td>7</td><td>sh-sT8SlA6-As1</td><td>88</td><td>18.698</td><td>18.698</td></tr>
</table>

## Supporting observations

`python checks.py` prints all of these.

1. **Row arithmetic.** In all 27 rows `Ct_Mean − Ref_Ct_Mean = Ct_Mean_minus_Ref` and `F_2^-Ct = 2^-(Ct_Mean_minus_Ref)`, to 1e-15 or better. Group `Mean` and `SD` recompute to within 8e-15.
2. **Two-decimal fold changes.** For every one of the 27 rows, `Ct_Mean_minus_Ref = round(−log2(0.00095 × round(F_div_G, 2)), 3)`. So `F_div_G` is a two-decimal number (0.94, 1.06, 1.00, 2.17, 2.09, 2.67, ..., 0.23, 0.15, 0.21, 0.21, 0.18, 0.22) up to the rounding of the 3-decimal difference. Near each row's published difference, only 1% to 24% of 3-decimal differences would pass this test; the product over the 27 rows is 6e-35.
3. **Repeated differences.** The control groups `Scramble` (Sheet3) and `NC` (Sheet4) contain the same three differences (10.04, 9.997, 10.084) in different orders, so they have identical `F_2^-Ct`, `F_div_G` and SD (0.0301439...), while their `Ref_Ct_Mean` values differ. `RWPE-1` (Sheet2) shares the difference 10.04 with them.
4. **Primer labels.** On Sheet2 the `Primer` column runs from `sT8SlA6-As1` to `sT8SlA6-As15`, a different label for each well; Sheets 3 and 4 repeat `sT8SlA6-As1`. The `Reference` column reads `GADPH` throughout.
5. **Paper statistics.** The group means give the text's "approximately 80% reduction": 80.3% (Sheet3, `si`) and 79.7% (Sheet4, `sh`). Student t-tests of each cell line against RWPE-1 give p of 2e-3, 2e-3, 5e-4 and 2e-6 (n = 3 per group), consistent with the asterisks in Figure 5C. Sheet1 has 49 complete tumour/normal pairs (Figure 5B: "49 PCa samples"), and all 98 values are log2(k + 1) for an integer k.
6. **Sheet1 is not generated.** Its values have the structure of log2-transformed counts, as the Methods describe for the TCGA data; nothing on Sheet1 is claimed.

## Figures

By visual reading of Figures 5C, 6A and 6F in the PDF (not measured), the bar heights are consistent with the group means on Sheets 2 to 4 (1.0, 2.3, 2.7, 3.1 and 3.1 in Figure 5C; about 0.2 in Figures 6A and 6F). The error bars look closer to the sheet `SD` values than to the SEM the captions name. This is unchecked (see Open checks).

## Technical notes

- `python_random:uniform` in the detector's naming. `random.random()` builds a 53-bit double from two 32-bit Mersenne Twister outputs, so seed 123's 15 draws use 30 words; `random.uniform(a, b)` is `a + (b − a) × random()`.
- The detector fitted Sheet2 as `18.3501 + 0.50004 u` (largest residual 3.0e-4); the round parameters `18.35 + 0.5 u` reproduce every cell at its printed precision.
- All 27 published cells have the form `round(generated, 3)`; the largest |published − generated| is below 5e-4 by construction of the test.
- The paper says R 4.0.2 was used for the TCGA transform, not for qRT-PCR, so no R or MATLAB replay is provided.

## Not explained

- **Source of the fold changes.** `Ct_Mean_minus_Ref` (and so `Ct_Mean`, `F_2^-Ct`, `F_div_G`, `Mean`, `SD`) is determined by two-decimal fold changes, which no generator reproduced: `rngdetect screen` of the 15 Sheet2 values and of all 27 values (`screen/out_sheet2_fold`, `screen/out_all_fold`) found nothing. These columns are therefore not claimed as reproduced.
- **Possible explanations.** Neutral ones include a template or worked example left in the file, values reverse-calculated from target fold changes, or data re-entered from another source. The files do not decide between them.
- **The seed pattern.** Why each sheet uses a different seed (123, 77, 88) is not explained.
- **Wet-lab images.** The data availability statement mentions "wet-lab raw images" in the Supplementary Material; only `Supplementaryfile1.xlsx` was screened.

## Open checks

- Ask whether the original instrument export (Ct per well and technical replicate) exists, and compare it with `Ct_Mean` and `Ref_Ct_Mean`.
- Measure the figure bars and error bars to confirm which sheet columns they plot, and whether the error bars are SD or SEM.
- Confirm the mapping of Sheet3 to Figure 6A and Sheet4 to Figure 6F; the Results text attributes Figure 6A to shRNA knockdown while the caption says siRNA.
- No earlier version (thesis, preprint) of this qRT-PCR data was found; the first author's 2018 paper in *Asian J Androl* (PGAM1) concerns a different gene and was not downloaded.

## Status

- Found with `rngdetect` version 0.1.0 (PMC Open Access supplementary-spreadsheet screen, 2026-11-13).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- This repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## About this reproduction

This repository documents one paper. A short script reproduces values that the paper presents as data or results exactly from a standard random-number generator with a well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the authors probably used that language), so you do not need to trust any detection tool: run them and compare the output with the published values.

The match was replayed independently and reviewed against the paper's text. The scripts and this write-up were prepared with AI assistance (Claude Sonnet 5.5); `replay.py` fails unless every cell it reports as reproduced equals the published value, and any published cell that does not reproduce is listed under "Not explained".

**Reading it.** A reproduced column shows that the published numbers equal a generator's output. It does not show how they got there. There can be innocent explanations, such as a placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed anonymisation. The sections above state what the paper says about the values and what is still unexplained.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | Supplementaryfile1.xlsx [Sheet2], column 'Ref_Ct_Mean' | `random.seed(123)`, then 15 × `18.35 + 0.5 * random.random()` | — | 0–14 | 15 of 15 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `README.md` | this write-up |
| `Frontiers-in-Genetics-2025-PMC12634032-10.3389--fgene.2025.1648077-qrt-pcr-ct-values.csv` | Sheets 2 to 4 of `Supplementaryfile1.xlsx`, transcribed with the paper's column names |
| `Frontiers-in-Genetics-2025-PMC12634032-10.3389--fgene.2025.1648077-qrt-pcr-ct-values_sheet1.csv` | Sheet1 (TCGA values), transcribed |
| `replay.py` | regenerates the 27 `Ref_Ct_Mean` cells (standard library only), writes `compare.csv` |
| `compare.csv` | published, generated (full precision) and difference per cell |
| `checks.py` | the supporting observations, the seed scan and the recomputed statistics |
| `screen/` | `rngdetect screen` inputs and outputs for the columns tested |
| `requirements.txt`, `.gitignore` | dependencies; `sources/` is not committed |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
cd rngdetect_replay_kit && python replay.py
```

**Funding stated** (Funding). "The author(s) declare that financial support was received for the research and/or publication of this article. This work was supported by grants from the Fujian Provincial Natural Science Foundation of China (Nos. 2021J01780 and 2023J01691), National Natural Science Foundation of China (No: 82303917), and Scientific Research Starting Foundation for the Talents of Fujian Medical University Union Hospital (No: 2022XH016)."
