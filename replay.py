"""Regenerate published values of Colosio et al., PeerJ 2026 (10.7717/peerj.20909), Supplemental
Information 4 (peerj-14-20909-s004.xlsx), with NumPy only, and compare them cell by cell.

Every block seeds NumPy's legacy generator with 42 (np.random.seed(42)) and restarts at stream position 0.

  uniform blocks   value = a + b * u,  u = np.random.random_sample(n)
      F1  sheet VLmax, column F (header SUBJ 12, 10% 1RM), xlsx rows 3-72
      F2  sheet VMmax, column B (header SUBJ 4, 10% 1RM),  xlsx rows 425-453
  trend blocks     value_i = a + slope * i + s * z_i  for i = 0..n-2,  z = np.random.standard_normal(...)
                   last cell = a + slope * (n-1)       (the trend's end point; no noise term)
      T1-T3  columns AH (header SUBJ 5, 50% 1RM) in VLmax, RFmax, VMmax: one stream, z offsets 0, 32, 64
      T4-T6  columns AK (second header SUBJ 11, 50% 1RM): one stream, z offsets 0, 25, 50
      T7-T8  columns AE (first header SUBJ 11, 50% 1RM) in RFmax and VMmax: both start at z offset 0

Writes compare.csv (published, generated, diff = published - generated). Exits non-zero unless every
claimed cell equals the generated value rounded to 5 decimals. Cells listed in NOT_CLAIMED are shown in
compare.csv but not counted.
"""
import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
NAME = "PeerJ-2026-PMC12989152-10.7717--peerj.20909-leg-extension-emg"
SHEET_FILE = {"VLmax": f"{NAME}.csv", "VMmax": f"{NAME}-VMmax.csv", "RFmax": f"{NAME}-RFmax.csv"}
DECIMALS = 5

# (block, sheet, column, first xlsx row, n cells, kind, parameters)
#   uniform: (a, b)                       trend: (z offset, a, slope, s)
BLOCKS = [
    ("F1", "VLmax", "10pct_SUBJ12_F", 3, 70, "uniform", (6.15941, 1.73525)),
    ("F2", "VMmax", "10pct_SUBJ4_B", 425, 29, "uniform", (8.0, 5.0)),
    ("T1", "VLmax", "50pct_SUBJ5_AH", 3, 32, "trend", (0, 63.172539, 0.72, 0.837565)),
    ("T2", "RFmax", "50pct_SUBJ5_AH", 3, 32, "trend", (32, 60.592341, 0.4999999, 0.8375653)),
    ("T3", "VMmax", "50pct_SUBJ5_AH", 3, 32, "trend", (64, 68.82193937, 0.59000004, 0.83756608)),
    ("T4", "VLmax", "50pct_SUBJ11_AK", 3, 25, "trend", (0, 69.3000001, 0.76, 2.1572485)),
    ("T5", "RFmax", "50pct_SUBJ11_AK", 3, 25, "trend", (25, 60.2099988, 0.5600001, 2.1572489)),
    ("T6", "VMmax", "50pct_SUBJ11_AK", 3, 25, "trend", (50, 73.58, 0.55, 2.15725)),
    ("T7", "RFmax", "50pct_SUBJ11_AE", 3, 26, "trend", (0, 61.4200009, 1.8299999, 5.9606587)),
    ("T8", "VMmax", "50pct_SUBJ11_AE", 3, 26, "trend", (0, 62.2300009, 1.7199999, 5.9606587)),
]
# cells whose published value differs from the generated one (xlsx rows); set aside, not counted
NOT_CLAIMED = {
    "F2": {426, 432, 436, 437, 445},          # differ by -3.23, -1.97, -3.00, -3.12, -2.00
    "T4": {27}, "T5": {27}, "T6": {27},       # last cell differs from the trend end by 6.3e-3, 1.1e-3, 6.0e-3
}

tables = {}
def table(sheet):
    if sheet not in tables:
        tables[sheet] = {int(r["xlsx_row"]): r for r in csv.DictReader(open(HERE / SHEET_FILE[sheet], encoding="utf-8"))}
    return tables[sheet]

out, ok_total, n_total = [], 0, 0
for block, sheet, column, first_row, n, kind, par in BLOCKS:
    np.random.seed(42)
    if kind == "uniform":
        a, b = par
        gen = a + b * np.random.random_sample(n)
        pos = list(range(n))
    else:
        off, a, slope, s = par
        z = np.random.standard_normal(off + n)[off:]
        gen = a + slope * np.arange(n) + s * z
        gen[-1] = a + slope * (n - 1)                     # last cell: trend end point, no noise term
        pos = list(range(off, off + n - 1)) + [None]
    ok = claimed = 0
    for k in range(n):
        row = first_row + k
        r = table(sheet)[row]
        g = float(gen[k])
        pub = float(r[column])
        d = pub - g
        is_claimed = row not in NOT_CLAIMED.get(block, set())
        hit = abs(round(g, DECIMALS) - pub) < 1e-9
        claimed += is_claimed
        ok += is_claimed and hit
        out.append({"block": block, "sheet": sheet, "column": column, "xlsx_row": row, "time_s": r["4sec"],
                    "stream_position": "" if pos[k] is None else pos[k], "published": r[column], "generated": repr(g),
                    "diff": "0" if d == 0 else f"{d:.2e}", "claimed": int(is_claimed)})
    set_aside = n - claimed
    print(f"{block} {sheet} {column}, xlsx rows {first_row}-{first_row + n - 1}: {ok} of {claimed} claimed cells equal "
          f"round(generated, {DECIMALS})" + (f"; {set_aside} further cell(s) set aside" if set_aside else ""))
    ok_total += ok
    n_total += claimed

with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, list(out[0]))
    w.writeheader()
    w.writerows(out)

print(f"\n{ok_total} of {n_total} claimed values reproduced.")
sys.exit(0 if ok_total == n_total else 1)
