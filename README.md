# Reproducing data in "Correlation analysis of lipid accumulation index, triglyceride-glucose index and H-type hypertension and coronary artery disease" with a random number generator

**Summary**

- All 14 numeric columns of both data sheets of the paper's supplementary "Raw Data" workbook (73 and 113 rows, 2,604 cells) equal the output of one stream of MATLAB's default generator (`rng(0); randn`), rounded to the printed precision.
- Each column is `mean + SD × randn`, with the mean and SD the paper prints in Tables 1-4. Four columns (332 cells) hold the draws in sheet row order; the other 2,272 cells hold the same values as consecutive stream blocks in a different row order.
- The paper presents the sheets as data from 186 hospital patients and does not mention generated or simulated values.
- The sheets' own means and SDs equal the printed ones in 0 of 28 group columns; the printed t values are those of the printed means and SDs.
- Not explained: the categorical columns, the row order, 864 unidentified stream values.

## Paper

Wenwen Yuan, Yan Shao, Dong Zhao, Bin Zhang. "Correlation analysis of lipid accumulation index, triglyceride-glucose index and H-type hypertension and coronary artery disease". *PeerJ* 11:e16069 (2023). DOI: [10.7717/peerj.16069](https://doi.org/10.7717/peerj.16069). Europe PMC: [PMC10506588](https://europepmc.org/article/PMC/PMC10506588).

## Dataset

`peerj-11-16069-s001.xlsx` has two data sheets, `non-H-type` (73 rows) and `H-type` (113 rows), with 19 columns: `Num`, four categorical columns (gender, smoking, stenosed vessels, degree of stenosis) and 14 numeric ones (age, BMI, blood pressures, laboratory values, Gensini score, LAP, TyG). They are transcribed in `non-H-type.csv` and `H-type.csv`. What the paper says:

- Methods: "From June 2021 to January 2022, our hospital’s information management system collected data on 186 patients with essential hypertension." The Materials section gives "between June 2020 and January 2021".
- Data availability: "The raw data are available in the Supplemental File." (listed as "Supplemental Information 1 Raw Data").
- Table 1, "Comparison of general data between the two groups.", prints each group's mean ± SD per variable; Tables 2-4 do the same for LAP, TyG and the Gensini score.

## Finding

The recipe in MATLAB (`z(k)` is stream position `k-1`, the numbering used below):

```matlab
rng(0);  z = randn(16000, 1);                       % MATLAB's default generator, one stream
% non-H-type group, 73 rows
age = round(63.38 + 13.46*z(3156:3228));            % row i = draw i
bmi = round(100*(22.58 + 3.67*z(3229:3301)))/100;   % the same values, in another row order
sbp = round(10*(163.22 + 5.28*z(3302:3374)))/10;    % idem
%   z(3375:3487): 113 values, not identified
% H-type group, 113 rows
age = round(64.21 + 12.81*z(3488:3600));            % row i = draw i
bmi = round(100*(23.25 + 3.87*z(3601:3713)))/100;   % another row order
...                                                 % 30 blocks in all: replay.m
lap = round(10*(17.81 + 6.14*z(6478:6550)))/10;     % non-H LAP: row i = draw i
tyg = round(10*(6.12 + 0.37*z(6551:6623)))/10;      % non-H TyG: row i = draw i
```

| stream positions | blocks | rows each | row order |
|---|---|---|---|
| 3155-3373 | non-H Age, BMI, systolic BP | 73 | Age: stream order |
| 3374-3486 | not identified | 113 | |
| 3487-3825 | H Age, BMI, systolic BP | 113 | Age: stream order |
| 3826-4503 | not identified | 678 = 6 × 113 | |
| 4504-5087 | non-H diastolic BP, FPG, TC, HDL-C, TG, Hcy, GLP-1, SAA | 73 | other |
| 5088-5160 | not identified | 73 | |
| 5161-6064 | H diastolic BP, FPG, TC, HDL-C, TG, Hcy, GLP-1, SAA | 113 | other |
| 6065-6250 | H Gensini score (113), non-H Gensini score (73) | | other |
| 6251-6476 | H LAP, H TyG, each in two blocks (52 + 61 rows) | | other |
| 6477-6622 | non-H LAP, TyG | 73 | stream order |

- **Distributions.** Normal, with the mean and SD printed in Table 1 (clinical columns), Table 3 (Gensini score) and Table 2 (non-H LAP, TyG).
- **H-type LAP and TyG** use Table 4's two subgroups (caption: "Comparison of LAP and TyG indexes in H-type hypertension patients with different lesion counts."): the 52 rows with no or one stenosed vessel take the first subgroup's mean and SD, the other 61 rows the second. Table 2's H-type row is not used.
- **Derived columns:** none; LAP and TyG are generated directly (observation 7).
- **Row order:** for the 24 blocks not in stream order, published and generated values are the same set, paired by rank in `compare.csv`.
- The paper does not say that any value was generated or simulated.

`python replay.py` (or `octave --no-gui --quiet replay.m`) prints, last:

```
2604 of 2604 cells reproduced at the printed precision (332 in sheet row order, 2272 as the same set of values in another row order).
```

## Published vs generated values

From `compare.csv` (generated values rounded as printed). Non-H-type columns in row order, first and last three rows (H-type Age is in `compare.csv`):
<table>
<tr><th rowspan="2">Num</th><th colspan="2">Age (years)</th><th colspan="2">LAP</th><th colspan="2">TyG</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>1</td><td>68</td><td>68</td><td>22.9</td><td>22.9</td><td>6.6</td><td>6.6</td></tr>
<tr><td>2</td><td>49</td><td>49</td><td>23.2</td><td>23.2</td><td>6.2</td><td>6.2</td></tr>
<tr><td>3</td><td>55</td><td>55</td><td>18.7</td><td>18.7</td><td>6.3</td><td>6.3</td></tr>
<tr><td>71</td><td>59</td><td>59</td><td>15.6</td><td>15.6</td><td>6.1</td><td>6.1</td></tr>
<tr><td>72</td><td>48</td><td>48</td><td>18</td><td>18.0</td><td>6.6</td><td>6.6</td></tr>
<tr><td>73</td><td>68</td><td>68</td><td>5</td><td>5.0</td><td>5.9</td><td>5.9</td></tr>
</table>

Non-H-type BMI and systolic blood pressure, reproduced as a set. The stream position is that of the generated value paired by rank with the published one; it shows that the sheet's row order is not the stream order. Rows 1-4 and 73:

<table>
<tr><th rowspan="2">Num</th><th colspan="3">BMI (kg/m2)</th><th colspan="3">Systolic blood pressure (mm Hg)</th></tr>
<tr><th>published</th><th>stream position</th><th>generated</th><th>published</th><th>stream position</th><th>generated</th></tr>
<tr><td>1</td><td>22.62</td><td>3235</td><td>22.62</td><td>162.9</td><td>3334</td><td>162.9</td></tr>
<tr><td>2</td><td>19.78</td><td>3241</td><td>19.78</td><td>166.4</td><td>3368</td><td>166.4</td></tr>
<tr><td>3</td><td>23.04</td><td>3236</td><td>23.04</td><td>172.1</td><td>3330</td><td>172.1</td></tr>
<tr><td>4</td><td>25.01</td><td>3297</td><td>25.01</td><td>168.5</td><td>3314</td><td>168.5</td></tr>
<tr><td>73</td><td>22.39</td><td>3274</td><td>22.39</td><td>155.7</td><td>3322</td><td>155.7</td></tr>
</table>


The other columns are in `compare.csv`.

## Supporting observations

`python checks.py` prints all of these.

1. **The printed means and SDs are the generator's parameters.** The sheets' own mean and SD equal the printed ones to two decimals in 0 of 28 group columns. Non-H Age is printed as 63.38 ± 13.46; the sheet's ages have mean 63.64 and SD 12.19, because the stream block's own SD is 0.905.
2. **The printed t values come from the printed means and SDs.** The pooled t of the printed mean ± SD equals the printed t (3 decimals) in 13 of 14 rows, and the printed P equals the P of the printed t in 8 of 8 rows. The sheet gives other values, e.g. FPG: printed t = 1.840 (P = 0.067), sheet t = 3.401 (P = 0.0008). The Methods say the groups were compared with "the paired t-test".
3. **One row permutation per sheet.** Nine columns (systolic and diastolic BP, FPG, TC, HDL-C, TG, Hcy, GLP-1, SAA) are consistent with one permutation of their stream blocks: in 73 of 73 (non-H) and 113 of 113 (H) rows all nine share a stream position, and the permutation is unique. BMI and the Gensini score do not follow it (shared in 3 and 5 of 73 rows, 2 and 10 of 113).
4. **Table 4 generates H-type LAP and TyG; Tables 2 and 5 do not.** The sheet's H-type LAP and TyG are 26.50 ± 6.35 and 7.05 ± 1.16; Table 2 prints 26.43 ± 7.76 and 6.51 ± 0.49, and Table 4's size-weighted means are 27.51 and 7.01. The Table 5 subgroups (17 and 96 rows) match no stream block, and their printed values differ from the sheet's (TyG, grade III-IV: printed 7.76 ± 0.57, sheet 7.25 ± 1.12).
5. **Table 3's group columns are swapped.** The column headed non-H-type (n = 73) sums to 113 and equals the counts of the H-type sheet; the column headed H-type (n = 113) sums to 73 and equals the non-H-type sheet.
6. **Correlations (Figures 1-4).** The printed r with the Gensini score in the H-type group (0.254, 0.262, 0.299, -0.291) are -0.011, -0.019, 0.005 and 0.027 in the sheet.
7. **TyG is not TyG.** The Methods define "TyG index = ln [TG (mg/dl) × FPG (mg/dl)/2]". Computed from the sheet's TG and FPG it averages 9.3 in both groups and correlates 0.10 (non-H) and -0.01 (H) with the listed TyG (means 6.16 and 7.05). Three H-type rows have Hcy below 15, the H-type threshold.
8. **Other inconsistencies.** Table 6: exp(1.024) = 2.784, not the printed OR 2.687. In the sheets the number of stenosed vessels is unrelated to the Gensini score (Spearman -0.24 non-H, 0.05 H), and the H-type sheet, with more stenosed vessels, has the lower mean Gensini score (10.14 against 23.49).

## Not explained

- **Row order** of the 24 set blocks. The shared permutation is not the sort or rank order of any window of the randn stream or of the uniform stream (100,000 word offsets) (`checks.py`, section 3).
- **Categorical columns.** Their counts equal the printed ones (observation 5), but no window of the randn or uniform stream separates their classes by a threshold (`checks.py`, section 3); they may have been assigned another way.
- **864 stream values** at 3374-3486, 3826-4503 and 5088-5160, and positions 0-3154 before the first block.
- **Table 5's values** (observation 4) and **Figures 1-4**.

## Open checks

- `replay.m` was run in GNU Octave only, with the randn values read from `matlab_randn_seed0.csv`; the MATLAB branch (`rng(0); randn(16000,1)` equals that file) was not run here.
- Figures 1-4 show roughly 30 points each (counted by eye), not 113; whether they plot any sheet rows was not checked.
- The paper does not say whether the supplement is the data analysed, a placeholder or a demonstration.

## Technical notes

- Positions are 0-based in `replay.py` and `compare.csv`. MATLAB's `randn` (a ziggurat transform of the Mersenne Twister stream) has no NumPy equivalent, so `matlab_randn_seed0.csv` holds its first 16,000 values, exported from MATLAB R2026b Update 1.
- A cell is reproduced when published equals the generated value rounded to the printed decimals; `diff` uses the unrounded value.
- For `pairing = set`, the k-th smallest published value is paired with the k-th smallest generated value; ties are broken arbitrarily, so `stream_position` is a label only. Two blocks also match one position away (non-H Age at 3156, H TG at 5612) because the value leaving and the one entering the window round alike; the listed starts keep the blocks contiguous.

## Status

- Found with `rngdetect` version 0.1.0 (PMC Open Access supplementary-spreadsheet screen, 2026-11-13).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- This repository documents a reproducible numerical match; it does not establish how or why the values entered the paper.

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
| F1B1 | peerj-11-16069-s001.xlsx [H-type], column 'Age' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 3487–3599 | — of 113 |
| F2B1 | peerj-11-16069-s001.xlsx [non-H-type], column 'Age(years)' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 3155–3227 | — of 73 |
| F2B2 | peerj-11-16069-s001.xlsx [non-H-type], column 'LAP' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 6477–6549 | — of 73 |
| F2B3 | peerj-11-16069-s001.xlsx [non-H-type], column 'TyG' | `matlab:normal`, seed 0: not replayed by the kit (matlab streams need matlab itself) | — | 6550–6622 | — of 73 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
- **Normal draws** count standard-normal values (NumPy's legacy polar method, generated in pairs).
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `non-H-type.csv`, `H-type.csv` | the two data sheets, transcribed |
| `transcribe.py` | rebuilds them from `sources/` (not committed) |
| `matlab_randn_seed0.csv` | first 16,000 values of `rng(0); randn(16000,1)` |
| `replay.py`, `replay.m` | regenerate and compare the 2,604 cells |
| `compare.csv` | published, generated, diff per cell |
| `checks.py` | supporting observations, negative tests |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
octave --no-gui --quiet replay.m
cd rngdetect_replay_kit && python replay.py
```

**Funding stated** (Additional Information and Declarations, Funding). "The authors received no funding for this work."

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.
