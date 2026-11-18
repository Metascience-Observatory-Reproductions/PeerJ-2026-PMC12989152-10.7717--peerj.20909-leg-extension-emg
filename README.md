# Reproducing data in "Minimum load threshold in resistance training: insights into muscle metabolism, excitation, and fatigue across the repetition continuum" with a random number generator

**Summary**

- 314 cells of the supplementary workbook (Supplemental Information 4, `peerj-14-20909-s004.xlsx`) equal the output of NumPy's legacy generator seeded with 42: two uniform blocks in the 10% 1RM time series (70 cells in `VLmax`, 24 in `VMmax`) and eight 50% 1RM columns (220 cells) that equal a straight line plus standard-normal noise.
- The paper presents the workbook as "All the data from the articles and additional supplementary data on the NIRS and EMG signals" and the values as electromyography measurements. It does not say any value was simulated or generated.
- Several generated cells are published summary values: for six of the eight 50% columns (the line's end point or a noise cell) and for the 10% `VMmax` block (11.92588, subject 4), the `AllData` peak equals a generated cell.
- Only parts of the 10% columns match (the first 70 of 450 cells, or the last 29); the other columns were not matched.

## Paper

Alessandro L. Colosio, Brecht D’hoe, Jan G. Bourgois, Jan Boone. "Minimum load threshold in resistance training: insights into muscle metabolism, excitation, and fatigue across the repetition continuum". *PeerJ* 14 (2026), e20909. DOI: [10.7717/peerj.20909](https://doi.org/10.7717/peerj.20909). Europe PMC: [PMC12989152](https://europepmc.org/article/PMC/PMC12989152).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## Dataset

Twelve participants performed unilateral leg extensions at 10–90% of 1RM. The workbook has an `AllData` sheet (per participant and load: peaks and slopes, heart rate, lactate, MVC) and four time-series sheets (`VLmax`, `RFmax`, `VMmax`, `HHBmax`) with one value per 4 s repetition and one column per participant and load.

- Supplemental Information 4 caption: "All the data from the articles and additional supplementary data on the NIRS and EMG signals."
- Data availability: "The raw data is available in the Supplemental Files."
- Methods: "For a given repetition cycle of 4 s, RMS and HHB were respectively considered as the peak RMS and the mean HHB values recorded."
- Methods: "The peak response in muscle metabolism and excitation was defined as the maximum values of HHB and RMS reached during the last minute of exercise of the leg extension".
- Results: "Participants performed respectively 10%: 450.0 ± 0.0 repetitions, 30%: 291.8 ± 175.6 repetitions, 50%: 42.9 ± 32.1 repetitions, 70%: 13.2 ± 3.8 repetitions, 90%: 5.6 ± 2.2 repetitions."

Randomisation is mentioned only for session order; simulated, synthetic or interpolated values are not mentioned.

## Finding

```python
import numpy as np
# 10% 1RM: uniform draws, each block seeded separately
np.random.seed(42); VL_F = 6.15941 + 1.73525 * np.random.random_sample(70)   # VLmax column F, rows 3-72
np.random.seed(42); VM_B = 8 + 5 * np.random.random_sample(29)               # VMmax column B, rows 425-453
# 50% 1RM: a straight line plus noise; VL, RF, VM of one participant are drawn from one stream in turn
np.random.seed(42); z = np.random.standard_normal(96); i = np.arange(32)
VL_AH = 63.172539 + 0.72 * i + 0.837565 * z[0:32]    # RF_AH uses z[32:64], VM_AH z[64:96]
VL_AH[-1] = 63.172539 + 0.72 * 31                     # last cell: the line's end point, no noise
```

- **F1** (`VLmax` column F, header `SUBJ 12`, 10%): the first 70 of 450 cells (0–276 s) equal `6.15941 + 1.73525·u`; 70 of 70 match.
- **F2** (`VMmax` column B, header `SUBJ 4`, 10%): the last 29 of 451 cells (1688–1800 s) against `8 + 5·u`; 24 match. Rows 426, 432, 436, 437 and 445 differ by −3.23, −1.97, −3.00, −3.12 and −2.00 and are not claimed.
- **T1–T8** (50%, columns AH, AK, AE): cell *i* equals `a + slope·i + s·z`, with `z` the seed-42 standard-normal draws, and the last cell equals the line's end point. The constants are fitted (shown rounded); the slopes are round numbers and `s` is shared by the columns of a participant.

| block | sheet, column | cells | z offset | a | slope | s | claimed |
|---|---|---|---|---|---|---|---|
| T1 | `VLmax` `50pct_SUBJ5_AH` | 32 (rows 3–34) | 0 | 63.172539 | 0.72 | 0.837565 | 32 of 32 |
| T2 | `RFmax` `50pct_SUBJ5_AH` | 32 (rows 3–34) | 32 | 60.592341 | 0.4999999 | 0.8375653 | 32 of 32 |
| T3 | `VMmax` `50pct_SUBJ5_AH` | 32 (rows 3–34) | 64 | 68.821939 | 0.59000004 | 0.83756608 | 32 of 32 |
| T4 | `VLmax` `50pct_SUBJ11_AK` | 25 (rows 3–27) | 0 | 69.3 | 0.76 | 2.1572485 | 24 of 25 |
| T5 | `RFmax` `50pct_SUBJ11_AK` | 25 (rows 3–27) | 25 | 60.209999 | 0.5600001 | 2.1572489 | 24 of 25 |
| T6 | `VMmax` `50pct_SUBJ11_AK` | 25 (rows 3–27) | 50 | 73.58 | 0.55 | 2.15725 | 24 of 25 |
| T7 | `RFmax` `50pct_SUBJ11_AE` | 26 (rows 3–28) | 0 | 61.420001 | 1.8299999 | 5.9606587 | 26 of 26 |
| T8 | `VMmax` `50pct_SUBJ11_AE` | 26 (rows 3–28) | 0 | 62.230001 | 1.7199999 | 5.9606587 | 26 of 26 |

- The paper does not say that any of these cells were generated.

`python replay.py` (NumPy only) writes `compare.csv` and ends with:

`314 of 314 claimed values reproduced.`

Columns of the transcribed sheets are named `<load>pct_SUBJ<header>_<Excel column>`.

## Published vs generated values

<table>
<tr><th colspan="6">F1: VLmax, column F (SUBJ 12, 10%): 6.15941 + 1.73525 × u</th></tr>
<tr><th>xlsx row</th><th>4sec (s)</th><th>stream position</th><th>published</th><th>generated (5 dp)</th><th>published − generated</th></tr>
<tr><td>3</td><td>0</td><td>0</td><td>6.80933</td><td>6.80933</td><td>-7.41e-07</td></tr>
<tr><td>4</td><td>4</td><td>1</td><td>7.80914</td><td>7.80914</td><td>3.00e-06</td></tr>
<tr><td>5</td><td>8</td><td>2</td><td>7.4296</td><td>7.42960</td><td>-2.49e-06</td></tr>
<tr><td>6</td><td>12</td><td>3</td><td>7.19823</td><td>7.19823</td><td>-2.13e-06</td></tr>
<tr><td>7</td><td>16</td><td>4</td><td>6.43014</td><td>6.43014</td><td>-1.35e-06</td></tr>
<tr><td colspan="6">… 60 rows in <code>compare.csv</code> …</td></tr>
<tr><td>68</td><td>260</td><td>65</td><td>7.10112</td><td>7.10112</td><td>-3.38e-06</td></tr>
<tr><td>69</td><td>264</td><td>66</td><td>6.40395</td><td>6.40395</td><td>1.24e-06</td></tr>
<tr><td>70</td><td>268</td><td>67</td><td>7.55142</td><td>7.55142</td><td>-2.31e-06</td></tr>
<tr><td>71</td><td>272</td><td>68</td><td>6.28877</td><td>6.28877</td><td>-4.00e-06</td></tr>
<tr><td>72</td><td>276</td><td>69</td><td>7.87191</td><td>7.87191</td><td>4.44e-06</td></tr>
</table>

<table>
<tr><th colspan="6">F2: VMmax, column B (SUBJ 4, 10%): 8 + 5 × u</th></tr>
<tr><th>xlsx row</th><th>4sec (s)</th><th>stream position</th><th>published</th><th>generated (5 dp)</th><th>published − generated</th></tr>
<tr><td>425</td><td>1688</td><td>0</td><td>9.8727</td><td>9.87270</td><td>-5.94e-07</td></tr>
<tr><td>426</td><td>1692</td><td>1</td><td>9.52381</td><td>12.75357</td><td>-3.23e+00 (not claimed)</td></tr>
<tr><td>427</td><td>1696</td><td>2</td><td>11.65997</td><td>11.65997</td><td>2.91e-07</td></tr>
<tr><td>428</td><td>1700</td><td>3</td><td>10.99329</td><td>10.99329</td><td>-2.42e-06</td></tr>
<tr><td>429</td><td>1704</td><td>4</td><td>8.78009</td><td>8.78009</td><td>-3.20e-06</td></tr>
<tr><td>430</td><td>1708</td><td>5</td><td>8.77997</td><td>8.77997</td><td>-2.60e-06</td></tr>
<tr><td>431</td><td>1712</td><td>6</td><td>8.29042</td><td>8.29042</td><td>1.94e-06</td></tr>
<tr><td>432</td><td>1716</td><td>7</td><td>10.36507</td><td>12.33088</td><td>-1.97e+00 (not claimed)</td></tr>
<tr><td>433</td><td>1720</td><td>8</td><td>11.00558</td><td>11.00558</td><td>4.94e-06</td></tr>
<tr><td>434</td><td>1724</td><td>9</td><td>11.54036</td><td>11.54036</td><td>-2.89e-06</td></tr>
<tr><td>435</td><td>1728</td><td>10</td><td>8.10292</td><td>8.10292</td><td>-2.47e-06</td></tr>
<tr><td>436</td><td>1732</td><td>11</td><td>9.84955</td><td>12.84955</td><td>-3.00e+00 (not claimed)</td></tr>
<tr><td>437</td><td>1736</td><td>12</td><td>9.04362</td><td>12.16221</td><td>-3.12e+00 (not claimed)</td></tr>
<tr><td>438</td><td>1740</td><td>13</td><td>9.0617</td><td>9.06170</td><td>4.45e-06</td></tr>
<tr><td>439</td><td>1744</td><td>14</td><td>8.90912</td><td>8.90912</td><td>-4.84e-06</td></tr>
<tr><td>440</td><td>1748</td><td>15</td><td>8.91702</td><td>8.91702</td><td>-2.55e-06</td></tr>
<tr><td>441</td><td>1752</td><td>16</td><td>9.52121</td><td>9.52121</td><td>-1.21e-06</td></tr>
<tr><td>442</td><td>1756</td><td>17</td><td>10.62378</td><td>10.62378</td><td>-2.16e-06</td></tr>
<tr><td>443</td><td>1760</td><td>18</td><td>10.15973</td><td>10.15973</td><td>4.91e-06</td></tr>
<tr><td>444</td><td>1764</td><td>19</td><td>9.45615</td><td>9.45615</td><td>4.30e-06</td></tr>
<tr><td>445</td><td>1768</td><td>20</td><td>9.05926</td><td>11.05926</td><td>-2.00e+00 (not claimed)</td></tr>
<tr><td>446</td><td>1772</td><td>21</td><td>8.69747</td><td>8.69747</td><td>6.97e-07</td></tr>
<tr><td>447</td><td>1776</td><td>22</td><td>9.46072</td><td>9.46072</td><td>-3.24e-06</td></tr>
<tr><td>448</td><td>1780</td><td>23</td><td>9.83181</td><td>9.83181</td><td>7.84e-07</td></tr>
<tr><td>449</td><td>1784</td><td>24</td><td>10.28035</td><td>10.28035</td><td>7.89e-08</td></tr>
<tr><td>450</td><td>1788</td><td>25</td><td>11.92588</td><td>11.92588</td><td>1.93e-07</td></tr>
<tr><td>451</td><td>1792</td><td>26</td><td>8.99837</td><td>8.99837</td><td>1.09e-06</td></tr>
<tr><td>452</td><td>1796</td><td>27</td><td>10.57117</td><td>10.57117</td><td>-2.19e-06</td></tr>
<tr><td>453</td><td>1800</td><td>28</td><td>10.96207</td><td>10.96207</td><td>-2.84e-06</td></tr>
</table>

<table>
<tr><th colspan="6">T1: VLmax, column AH (SUBJ 5, 50%): 63.172539 + 0.72 × i + 0.837565 × z</th></tr>
<tr><th>xlsx row</th><th>4sec (s)</th><th>stream position</th><th>published</th><th>generated (5 dp)</th><th>published − generated</th></tr>
<tr><td>3</td><td>0</td><td>0</td><td>63.58857</td><td>63.58857</td><td>6.10e-07</td></tr>
<tr><td>4</td><td>4</td><td>1</td><td>63.77673</td><td>63.77673</td><td>-3.66e-06</td></tr>
<tr><td>5</td><td>8</td><td>2</td><td>65.15502</td><td>65.15502</td><td>-2.50e-07</td></tr>
<tr><td>6</td><td>12</td><td>3</td><td>66.60818</td><td>66.60818</td><td>4.50e-06</td></tr>
<tr><td>7</td><td>16</td><td>4</td><td>65.85642</td><td>65.85642</td><td>-3.29e-07</td></tr>
<tr><td colspan="6">… 24 rows in <code>compare.csv</code> …</td></tr>
<tr><td>32</td><td>116</td><td>29</td><td>83.80823</td><td>83.80823</td><td>3.48e-06</td></tr>
<tr><td>33</td><td>120</td><td>30</td><td>84.26857</td><td>84.26857</td><td>-6.01e-07</td></tr>
<tr><td>34</td><td>124</td><td></td><td>85.49254</td><td>85.49254</td><td>1.00e-06</td></tr>
</table>


## Supporting observations (`python checks.py`)

1. **F1 changes no summary.** It is the first 70 of 450 cells; 300 of the 380 later cells lie inside its range and 80 outside. In 9 of 12 `VLmax` 10% columns the `AllData` vlMAX equals the maximum of the last 15 cells (the paper's "last minute"); column F's (9.20014, row 452) lies outside F1, and its slope per second is 0.00032 with F1, 0.00027 without, both 0.000 at 3 decimals.
2. **F2 reaches a summary.** `AllData` vmMAX of subject 4 at 10% (11.92588) equals column B row 450 (stream position 25), the maximum of the last 15 cells (14 of rows 439–453 match the stream).
3. **50% peaks.** The `AllData` peak equals the last cell in six of the eight columns (the line's end point in five; in AK the last cell differs from it by 1e-3 to 6e-3) and the largest noise cell for `VMmax` AK (row 26); `RFmax` AK's peak (73.83127) equals no cell.
4. **Repetitions.** `AllData` "Reps performed" gives 450.0 ± 0.0, 291.8 ± 175.6, 42.9 ± 32.1, 13.2 ± 3.8, 5.6 ± 2.2, as quoted in the Results.
5. **Chance level.** One cell within ±5e-6 of a given draw: about 5.8e-6, so about 10^-367 for 70 cells (naive). For the 50% columns the correlation of the de-trended cells with the stream is 1.0000 at the stated offsets; the best of 104 other columns of 12–200 cells is 0.961 (11 cells).
6. **A third column, not claimed.** `VMmax` column J (`SUBJ 5`, 10%): row 449 holds one cell with five numbers (`4.97435 5.95899 6.18168 5.76924 7.72861`); rows 450–453 hold the last four separately. The five values fit a straight line of seed-42 uniform draws at positions 58–62 (a = 4.81537, b = 3.51528, residual 5.4e-6), the only such alignment in positions 0–20,000. A scan of the first and last five cells of every column against seeds 0–1,000, and of all five-cell windows against seed 42, finds only this, F1 and F2 (`screen/`, `checks.py` section 8). The constants are not round and the cells above it do not follow the map, so it is a lead.

## Not explained

- The five differing F2 cells (two are whole-number shifts, −3 and −2) and the last cell of the three AK columns.
- Rows 73–452 of `VLmax` column F, rows 3–424 of `VMmax` column B, the other 10% columns, the 30%, 70% and 90% columns, `HHBmax` and `VLmax` column AE (its last cell equals subject 12's `AllData` peak): no seed-42 alignment tested reproduces them (`screen/`, `checks.py` section 8). The 70% and 90% columns have 3–20 cells, too few for the search to be informative.
- Why the generated stretches sit where they do, and why each block starts at position 0.
- Column J and the five-number cell `VMmax` J449.
- The header labels: columns AK and AE both read `SUBJ 11`; column F (`SUBJ 12`) carries subject 11's peak and column G (`SUBJ 11`) subject 12's.

## Open checks

- Whether Figure 2 ("Max responses to failure") plots the `AllData` peaks; the published image is too small to read the points.
- The original recordings, which this repository lacks, would show which cells are measured.
- A full CPU re-screen of every column with every generator and seed was not finished (`screen/cpu_rescreen_partial/`, 4 of 9 chunks); the scans in `screen/` and `checks.py` cover seed 42 and, for uniform head/tail and normal trend searches, other seeds.

## Status

- Found with `rngdetect` version 0.1.0 (PMC Open Access supplementary-spreadsheet screen, 2026-11-13).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.

The repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## Technical notes

- NumPy legacy `RandomState` (MT19937): `random_sample` for the uniform blocks, `standard_normal` (polar method, no draw consumed before the first) for the trend blocks. MATLAB's `rand` after `rng(42)` equals the uniform blocks, but MATLAB's `randn` differs, so there is no MATLAB replay.
- Uniform blocks use positions 0–69 (F1) and 0–28 (F2); trend blocks `z` positions 0–95 (T1–T3), 0–74 (T4–T6), 0–25 (T7, T8). Every block restarts with seed 42.

## About this reproduction

> This repository documents one paper. A short script reproduces values that the paper
> presents as data or results exactly from a standard random-number generator with a
> well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
> authors probably used that language), so you do not need to trust any detection tool: run
> them and compare the output with the published values.
>
> The match was replayed independently and reviewed against the paper's text. The scripts and
> this write-up were prepared with AI assistance (Claude Sonnet 5.5); `replay.py` fails unless every
> cell it reports as reproduced equals the published value, and any published cell that does
> not reproduce is listed under "Not explained".
>
> **Reading it.** A reproduced column shows that the published numbers equal a generator's
> output. It does not show how they got there. There can be innocent explanations, such as a
> placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
> anonymisation. The sections above state what the paper says about the values and what is
> still unexplained.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | peerj-14-20909-s004.xlsx [VLmax], column '12.0' | `np.random.seed(42)`, then `6.15941 + 1.73525 * np.random.random_sample(70)` | `rng(42)`, then `6.15941 + 1.73525 * rand(70, 1)` | 0–69 | 70 of 70 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
- **MATLAB.** `rng(seed); rand` gives the same stream as NumPy's `RandomState(seed).random_sample`;
  `rng('default')` is seed 5489. `replay.m` runs in MATLAB and in GNU Octave (Octave loads the
  MT19937 state file).
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `<name>.csv`, `<name>-VMmax.csv`, `-RFmax.csv`, `-HHBmax.csv` | the four time-series sheets, transcribed (`<name>` is the repository name) |
| `<name>-alldata.csv` | sheet `AllData`, columns 1–25 |
| `replay.py` | regenerates the 10 blocks with NumPy, writes `compare.csv`, exits non-zero on any mismatch |
| `compare.csv` | published, generated, diff for every cell of the 10 blocks |
| `checks.py` | the supporting observations |
| `screen/` | scan logs and scripts (the scripts import `rngdetect`), original screen output |
| `requirements.txt`, `.gitignore` | `numpy`; `sources/` is not committed |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.m` (MATLAB/Octave), and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
cd rngdetect_replay_kit && python replay.py && octave --no-gui --quiet replay.m
```

**Funding stated** (Funding statement). "The authors received no funding for this work."
