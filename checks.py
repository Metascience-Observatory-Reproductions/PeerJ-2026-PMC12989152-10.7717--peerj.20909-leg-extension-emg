"""Consistency checks that need no random-number generator.

Reads the two transcriptions of the supplementary workbook (peerj-14-20909-s004.xlsx):
  <name>.csv          sheet VLmax (time series, one column per participant and load)
  <name>-alldata.csv  sheet AllData (one row per participant and load: peaks, slopes, ...)
"""
import csv
import math
from pathlib import Path

import numpy as np
from numpy.lib.stride_tricks import sliding_window_view as swv

HERE = Path(__file__).resolve().parent
NAME = "PeerJ-2026-PMC12989152-10.7717--peerj.20909-leg-extension-emg"


def num(x):
    return float(x) if x not in ("", None) else math.nan


vl = list(csv.DictReader(open(HERE / f"{NAME}.csv", encoding="utf-8")))
ad_rows = list(csv.reader(open(HERE / f"{NAME}-alldata.csv", encoding="utf-8")))
ad_hdr = ad_rows[0]
ad = [dict(zip(ad_hdr, r)) for r in ad_rows[2:] if r[1] != ""]   # row 2 holds the units
col = lambda name: np.array([num(r[name]) for r in vl])
F = col("10pct_SUBJ12_F")
time_s = col("4sec")

print("1. Where the matched block sits in the column")
print(f"   column F (header SUBJ 12, 10% 1RM) holds {np.sum(~np.isnan(F))} values, xlsx rows 3-{3 + np.sum(~np.isnan(F)) - 1}")
print(f"   the 70 reproduced values are xlsx rows 3-72 = {time_s[0]:.0f}-{time_s[69]:.0f} s (first 70 of 450 repetitions, 4 s each)")
first, rest = F[:70], F[70:450]
print(f"   first 70: min {first.min():.5f} max {first.max():.5f} mean {first.mean():.4f} SD {first.std(ddof=1):.4f}")
print(f"   rows 73-452 (380 values): min {rest.min():.5f} max {rest.max():.5f} mean {rest.mean():.4f} SD {rest.std(ddof=1):.4f}")
inside = np.sum((rest >= 6.15941) & (rest <= 7.89466))
print(f"   of the 380 later values, {inside} lie inside [6.15941, 7.89466], the range of the generated block; "
      f"{380 - inside} lie outside it")
print(f"   no value of the first 70 lies outside it: {np.sum((first < 6.15941) | (first > 7.89466))} outside")
print(f"   naive chance that one value lands within +-5e-6 of a given draw: {1e-5 / 1.73525:.1e} "
      f"(70 cells: about 10^{70 * math.log10(1e-5 / 1.73525):.0f}, ignoring the two fitted parameters)")

print("\n2. Repetitions: the paper reports 10%: 450.0 +- 0.0, 30%: 291.8 +- 175.6, 50%: 42.9 +- 32.1, 70%: 13.2 +- 3.8, 90%: 5.6 +- 2.2")
paper = {10: (450.0, 0.0), 30: (291.8, 175.6), 50: (42.9, 32.1), 70: (13.2, 3.8), 90: (5.6, 2.2)}
for pct, (pm, ps) in paper.items():
    reps = np.array([num(r["Reps performed"]) for r in ad if int(float(r["Trial"])) == pct])
    print(f"   {pct}%: AllData 'Reps performed' n={len(reps)} mean {reps.mean():.1f} SD {reps.std(ddof=1):.1f}   (paper {pm} +- {ps})")
n450 = [int(np.sum(~np.isnan(col(c)))) for c in vl[0] if c.startswith("10pct_")]
print(f"   VLmax 10% columns: values per column = {n450}")

print("\n3. Is the generated block used in the AllData peaks? (peak = maximum of the last minute = last 15 repetitions)")
ad10 = {int(float(r["Subject"])): r for r in ad if int(float(r["Trial"])) == 10}
t = np.arange(450)
for c in [c for c in vl[0] if c.startswith("10pct_")]:
    x = col(c)[:450]
    peak = x[-15:].max()
    who = [s for s, r in ad10.items() if abs(num(r["vlMAX"]) - peak) < 1e-4]
    slope_per_s = np.polyfit(t, x, 1)[0] / 4
    s_alld = [num(ad10[s]["vlSlope"]) for s in who]
    extra = ""
    if c.endswith("_F"):
        s70 = np.polyfit(t[70:], x[70:], 1)[0] / 4
        extra = f"  [without rows 3-72: slope/s {s70:.5f}, rounds to {round(s70, 3):.3f}]"
    print(f"   {c:16s} last-15 max {peak:9.5f} -> AllData subject {who or '-'}; slope/s {slope_per_s:+.5f} (3 dp {round(slope_per_s, 3):+.3f}), "
          f"AllData vlSlope {s_alld or '-'}{extra}")
print("   -> column F's peak (9.20014, xlsx row 452) is in the last minute, not in the generated block; "
      "its header says SUBJ 12 but its peak is AllData subject 11's vlMAX (and column G, header SUBJ 11, matches subject 12).")

print("\n4. Do the generated rows change any published summary?")
x = F[:450]
for label, y, tt in [("with rows 3-72", x, t), ("without rows 3-72", x[70:], t[70:])]:
    print(f"   {label}: last-15 max {y[-15:].max():.5f}, slope per s {np.polyfit(tt, y, 1)[0] / 4:+.5f}")
print(f"   AllData subject 11, 10%: vlMAX {ad10[11]['vlMAX']}, vlSlope {ad10[11]['vlSlope']} (3 dp)")
print("   -> peak and (3-decimal) slope are the same with or without the generated rows.")


print("\n5. VMmax column B (SUBJ 4, 10%): the last 29 rows against 8 + 5 * u, seed 42, stream positions 0-28")
vm = list(csv.DictReader(open(HERE / f"{NAME}-VMmax.csv", encoding="utf-8")))
u42 = np.random.RandomState(42).random_sample(5000)
B = {int(r["xlsx_row"]): num(r["10pct_SUBJ4_B"]) for r in vm}
diffs = {row: B[row] - (8 + 5 * u42[row - 425]) for row in range(425, 454)}
same = [r for r, d in diffs.items() if abs(round(8 + 5 * u42[r - 425], 5) - B[r]) < 1e-9]
other = [r for r in diffs if r not in same]
print(f"   {len(same)} of 29 cells equal round(8 + 5 u, 5); the other {len(other)}: " +
      ", ".join(f"row {r} ({B[r]} vs {8 + 5 * u42[r - 425]:.5f}, diff {diffs[r]:+.5f})" for r in other))
print(f"   the column has values in rows 3-{max(r for r, v in B.items() if not math.isnan(v))}; rows 425-453 are its last 29 cells (1688-1800 s)")
g3000 = 8 + 5 * np.random.RandomState(42).random_sample(3000)
single = [(r, p) for r, v in sorted(B.items()) if not math.isnan(v) and not 425 <= r <= 453
          for p in map(int, np.where(np.abs(g3000 - v) < 6e-6)[0])]
print(f"   single cells above the block equal to some draw of 8 + 5 u at positions 0-2999: {len(single)} (rows, positions: {single}); "
      f"about {450 * 3000 * 1.2e-5 / 5:.1f} such coincidences are expected by chance, so these are not claimed")
print("   (row 410 = position 29 is the draw right after the block's last one, position 28; not claimed)")

print("\n6. VMmax column J (SUBJ 5, 10%): the last five cells against the same seed-42 stream")
J_raw = {int(r["xlsx_row"]): r["10pct_SUBJ5_J"] for r in vm}
print(f"   row 449 holds one cell with five numbers: {J_raw[449]!r}; rows 450-453 hold the last four of them separately")
y = np.array([float(t) for t in J_raw[449].split()])
X = swv(u42[:20000], 5)
xm = X.mean(1, keepdims=True)
sxx = ((X - xm) ** 2).sum(1)
bb = ((X - xm) * (y - y.mean())).sum(1) / sxx
aa = y.mean() - bb * xm[:, 0]
res = np.abs(y[None, :] - (aa[:, None] + bb[:, None] * X)).max(1)
hits = np.where((res < 6e-6) & (sxx > 0.08))[0]
print(f"   best straight-line fits of the five values to 5 consecutive draws, positions 0-20000: {len(hits)} within 6e-6: " +
      ", ".join(f"positions {p}-{p + 4} (a={aa[p]:.5f}, b={bb[p]:.5f}, max residual {res[p]:.1e})" for p in hits))
print("   (a, b are not round numbers here; the earlier cells of this column, rows 391-448, do not fit the same map)")
print(f"   AllData vmMAX of subject 5 at 10%: {ad10[5]['vmMAX']}; it occurs in rows: " +
      str([r for r, v in J_raw.items() if v and abs(float(v.split()[0]) - float(ad10[5]['vmMAX'])) < 1e-9]) + " (not in the last five)")

print("\n7. AllData links to the generated cells")
vm_peak_row = [r for r in range(425, 454) if abs(B[r] - float(ad10[4]["vmMAX"])) < 1e-9]
print(f"   AllData vmMAX, subject 4, 10% = {ad10[4]['vmMAX']} = VMmax column B row {vm_peak_row} = generated stream position {[r - 425 for r in vm_peak_row]} "
      f"(max of the last 15 rows = {max(B[r] for r in range(439, 454))})")
print(f"   AllData vlMAX, subject 11, 10% = {ad10[11]['vlMAX']} comes from VLmax column F row 452, outside the generated block (rows 3-72)")

print("\n8. Windows of 5 consecutive cells that fit a straight line of the seed-42 stream (positions 0-1500), all four sheets, 10-90% blocks")
total_hits = []
for tag, fname in [("VLmax", f"{NAME}.csv"), ("VMmax", f"{NAME}-VMmax.csv"), ("RFmax", f"{NAME}-RFmax.csv"), ("HHBmax", f"{NAME}-HHBmax.csv")]:
    rows = list(csv.DictReader(open(HERE / fname, encoding="utf-8")))
    for c in [c for c in rows[0] if c[:2].isdigit() and "pct_" in c]:
        v = np.array([float(r[c].split()[0]) if r[c] else np.nan for r in rows])   # first number of the 5-number cell
        V = swv(v, 5)
        okw = ~np.isnan(V).any(1)
        found = set()
        for d in range(-1495, len(v) - 4):                # row index i uses stream position i - d
            i0, i1 = max(0, d), min(len(v) - 5, 1495 + d)
            if i1 < i0:
                continue
            idx = np.arange(i0, i1 + 1)
            idx = idx[okw[idx]]
            if not len(idx):
                continue
            Xw, Yw = swv(u42[:1500], 5)[idx - d], V[idx]
            xm_, ym_ = Xw.mean(1, keepdims=True), Yw.mean(1, keepdims=True)
            sx = ((Xw - xm_) ** 2).sum(1)
            b_ = ((Xw - xm_) * (Yw - ym_)).sum(1) / np.where(sx > 0, sx, 1)
            r_ = np.abs(Yw - (ym_ - b_[:, None] * xm_ + b_[:, None] * Xw)).max(1)
            for j in np.where((sx > 0.15) & (r_ < 1.2e-5) & (np.abs(b_) > 1e-3))[0]:
                found.add((int(idx[j]) + 3, int(idx[j]) - d))
        if found:
            rr = sorted(f[0] for f in found)
            total_hits.append(f"{tag} {c}: windows starting at xlsx rows {rr[0]}-{rr[-1]} ({len(found)} windows)")
print("   " + ("\n   ".join(total_hits) if total_hits else "none"))
print("   (windows are matched with free a and b, so cells that differ from the stream break a run; see 5 and 6)")

print("\n9. 50% 1RM block: straight line + seed-42 normal noise (columns AH, AK, AE)")
SHEETS = {"VLmax": f"{NAME}.csv", "VMmax": f"{NAME}-VMmax.csv", "RFmax": f"{NAME}-RFmax.csv", "HHBmax": f"{NAME}-HHBmax.csv"}
data = {sh: list(csv.DictReader(open(HERE / f, encoding="utf-8"))) for sh, f in SHEETS.items()}
z42 = np.random.RandomState(42).standard_normal(3000)
ad50 = {int(float(r["Subject"])): r for r in ad if int(float(r["Trial"])) == 50}
CASES = [("VLmax", "50pct_SUBJ5_AH", 0, 5, "vlMAX"), ("RFmax", "50pct_SUBJ5_AH", 32, 5, "rfMAX"), ("VMmax", "50pct_SUBJ5_AH", 64, 5, "vmMAX"),
         ("VLmax", "50pct_SUBJ11_AK", 0, 10, "vlMAX"), ("RFmax", "50pct_SUBJ11_AK", 25, 10, "rfMAX"), ("VMmax", "50pct_SUBJ11_AK", 50, 10, "vmMAX"),
         ("RFmax", "50pct_SUBJ11_AE", 0, 12, "rfMAX"), ("VMmax", "50pct_SUBJ11_AE", 0, 12, "vmMAX")]
peaks = []
for sh, c, off, subj, key in CASES:
    y = np.array([num(r[c]) for r in data[sh] if r[c]])
    n = len(y)
    A = np.c_[np.ones(n - 1), np.arange(n - 1), z42[off:off + n - 1]]
    coef, *_ = np.linalg.lstsq(A, y[:-1], rcond=None)
    res = y[:-1] - A @ coef
    end = coef[0] + coef[1] * (n - 1)
    pk = float(ad50[subj][key])
    where = "last cell" if abs(pk - y[-1]) < 1e-9 else ("the column maximum (row %d)" % (3 + int(np.argmax(y))) if abs(pk - y.max()) < 1e-9 else "no cell of the column")
    peaks.append(where)
    print(f"   {sh} {c} (n={n}, z offset {off}): a={coef[0]:.5f} slope={coef[1]:.5f} noise sd={coef[2]:.5f}; "
          f"first {n - 1} cells max |residual| {np.abs(res).max():.1e}; last cell {y[-1]} vs trend end {end:.5f} "
          f"(diff {y[-1] - end:+.1e}); AllData {key} of subject {subj} at 50% = {pk} = {where}")
print("   -> within each column the first n-1 cells equal a + slope*i + sd*z_i to the printed 5 decimals (replay.py), "
      "the noise sd is the same in the three columns of one participant (0.837566, 2.15725, 5.96066) and the z offsets are "
      "0, n, 2n (one stream drawn for VL, RF, VM in turn); in AE the RF and VM columns both start at z offset 0.")
print(f"   -> AllData peak equals the column's last cell in {sum(p == 'last cell' for p in peaks)} of 8 columns and its maximum (a noise cell) in "
      f"{sum(p.startswith('the column maximum') for p in peaks)}; in {sum(p == 'no cell of the column' for p in peaks)} it equals no cell. "
      "For AK the last cell differs from the trend end by 1e-3 to 6e-3.")

print("\n10. How the 50% columns were identified: best correlation with a seed-42 normal stream (offsets 0-2999, 'even' and 'odd' streams), "
      "after removing a straight line, last cell left out")
z_odd = (lambda rs: (rs.random_sample(1), rs.standard_normal(3000))[1])(np.random.RandomState(42))
scores = []
for sh in SHEETS:
    for c in [c for c in data[sh][0] if "_SUBJ" in c]:
        y = np.array([num(r[c].split()[0]) if r[c] else math.nan for r in data[sh]])
        y = y[~np.isnan(y)]
        if not 12 <= len(y) <= 200:
            continue
        y = y[:-1]
        n = len(y)
        t = np.arange(n, dtype=float)
        Q, _ = np.linalg.qr(np.c_[np.ones(n), t])
        r = y - Q @ (Q.T @ y)
        best = (0.0, "", 0)
        for sname, w in (("even", z42), ("odd", z_odd)):
            num_ = np.correlate(w, r, "valid")
            qs = np.stack([np.correlate(w, Q[:, k], "valid") for k in range(2)], 1)
            w2 = np.convolve(w * w, np.ones(n), "valid")
            rho = num_ / (np.sqrt(np.maximum(w2 - (qs ** 2).sum(1), 1e-12)) * np.linalg.norm(r))
            p = int(np.argmax(np.abs(rho)))
            if abs(rho[p]) > best[0]:
                best = (float(abs(rho[p])), sname, p)
        scores.append((best[0], sh, c, n, best[1], best[2]))
scores.sort(reverse=True)
hits = [s for s in scores if s[0] > 0.99]
rest = [s for s in scores if s[0] <= 0.99]
print(f"   {len(scores)} columns of 12-200 cells searched; {len(hits)} with correlation > 0.99: " +
      "; ".join(f"{sh} {c} (n-1={n}, {k}, offset {o}, r={r:.4f})" for r, sh, c, n, k, o in hits))
print(f"   best correlation among the other {len(rest)} columns: {rest[0][0]:.3f} ({rest[0][1]} {rest[0][2]}, n-1={rest[0][3]}); "
      "short columns (n < 20) can reach 0.95 by chance")
