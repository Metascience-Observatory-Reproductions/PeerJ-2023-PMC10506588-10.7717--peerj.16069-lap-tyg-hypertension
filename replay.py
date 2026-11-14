"""Regenerate the numeric columns of the supplementary workbook of Yuan, Shao, Zhao & Zhang (2023),
PeerJ 11:e16069 ("Supplemental Information 1 Raw Data"), and compare every cell with the published value.

The recipe is MATLAB's default generator (a fresh session, or rng('default')), one stream of randn.
Every numeric column of both sheets is  round(mean + SD * z(start:start+n), decimals)  for a block of
consecutive stream values z, where the mean and SD are the ones the paper prints in Tables 1-4:

    rng(0); z = randn(16000,1);                   % 0-based stream positions below
    non-H Age      = round(63.38 + 13.46*z(3155:3227))        % row order = stream order
    non-H BMI      = round(100*(22.58 + 3.67*z(3228:3300)))/100   % same values, other row order
    ... (BLOCKS below lists all 30 blocks)

Two kinds of match:
  'row'  the sheet's row i holds the value drawn at stream position start+i (4 columns);
  'set'  the sheet holds exactly the same values as the block, in a different row order (the other
         columns). Published and generated values are paired by rank (k-th smallest with k-th
         smallest); `stream_position` in compare.csv is then the stream position of the value paired
         with that row (ties between equal values are broken arbitrarily, so it is only a label).
H-type LAP and TyG are built from two blocks each (rows with no/single-vessel lesions and rows with
double/triple-vessel lesions), with the SDs and means of Table 4; their blocks are compared as sets
within the rows of each subgroup (the sheet's 'Number of stenosed coronary vessels' column).

MATLAB's randn (a ziggurat transform of the Mersenne Twister stream) has no NumPy equivalent, so its
values are read from `matlab_randn_seed0.csv`: the first 16,000 values of `rng(0); randn(16000,1)`,
exported from MATLAB R2026b Update 1. `replay.m` regenerates them in MATLAB itself.

Writes compare.csv (published, generated, diff = published - generated) and exits non-zero unless every
cell equals the generated value rounded to the printed precision.
"""
import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent

NH, H = "non-H-type", "H-type"
LOW = ("No", "Single vessel")        # 'Number of stenosed coronary vessels' values of the first Table 4 subgroup

# (sheet, column header, rows, start, mean, SD, decimals, mode, where the mean and SD are printed)
# rows: 'all', or 'low' / 'high' = sheet rows whose vessel count is in LOW / not in LOW. start: 0-based stream position.
BLOCKS = [
    (NH, "Age(years)", "all", 3155, 63.38, 13.46, 0, "row", "Table 1"),
    (NH, "BMI(kg/m2)", "all", 3228, 22.58, 3.67, 2, "set", "Table 1"),
    (NH, "Sytolic blood pressure(mm Hg)", "all", 3301, 163.22, 5.28, 1, "set", "Table 1"),
    (H, "Age", "all", 3487, 64.21, 12.81, 0, "row", "Table 1"),
    (H, "BMI", "all", 3600, 23.25, 3.87, 2, "set", "Table 1"),
    (H, "Sytolic blood pressure", "all", 3713, 162.54, 5.12, 1, "set", "Table 1"),
    (NH, "Diastolic blood pressure(mm Hg)", "all", 4504, 94.12, 6.09, 1, "set", "Table 1"),
    (NH, "FPG(mmol/L)", "all", 4577, 7.24, 0.54, 1, "set", "Table 1"),
    (NH, "TC(mmol/L)", "all", 4650, 4.59, 0.38, 1, "set", "Table 1"),
    (NH, "HDL-C(mmol/L)", "all", 4723, 1.48, 0.16, 1, "set", "Table 1"),
    (NH, "TG(mmol/L)", "all", 4796, 1.87, 0.18, 1, "set", "Table 1"),
    (NH, "Hcy(mmol/L)", "all", 4869, 7.98, 0.81, 1, "set", "Table 1"),
    (NH, "GLP-1(pmol/L)", "all", 4942, 35.12, 5.98, 1, "set", "Table 1"),
    (NH, "SAA(mg/L)", "all", 5015, 8.18, 1.98, 1, "set", "Table 1"),
    (H, "Diastolic blood pressure(mm Hg)", "all", 5161, 95.27, 6.17, 1, "set", "Table 1"),
    (H, "FPG(mmol/L)", "all", 5274, 7.11, 0.42, 1, "set", "Table 1"),
    (H, "TC(mmol/L)", "all", 5387, 4.47, 0.47, 1, "set", "Table 1"),
    (H, "HDL-C(mmol/L)", "all", 5500, 1.49, 0.15, 1, "set", "Table 1"),
    (H, "TG(mmol/L)", "all", 5613, 1.89, 0.21, 1, "set", "Table 1"),
    (H, "Hcy(mmol/L)", "all", 5726, 17.32, 1.13, 1, "set", "Table 1"),
    (H, "GLP-1(pmol/L)", "all", 5839, 22.65, 4.48, 1, "set", "Table 1"),
    (H, "SAA(mg/L)", "all", 5952, 13.54, 2.76, 1, "set", "Table 1"),
    (H, "Gensini score", "all", 6065, 10.16, 2.78, 0, "set", "Table 3"),
    (NH, "Gensini score", "all", 6178, 23.57, 3.25, 0, "set", "Table 3"),
    (H, "LAP", "low", 6251, 25.87, 6.25, 1, "set", "Table 4"),
    (H, "LAP", "high", 6303, 28.91, 7.17, 1, "set", "Table 4"),
    (H, "TyG", "low", 6364, 5.87, 0.42, 1, "set", "Table 4"),
    (H, "TyG", "high", 6416, 7.98, 0.58, 1, "set", "Table 4"),
    (NH, "LAP", "all", 6477, 17.81, 6.14, 1, "row", "Table 2"),
    (NH, "TyG", "all", 6550, 6.12, 0.37, 1, "row", "Table 2"),
]
VESSELS = "Number of stenosed coronary vessels"


def read_sheet(name):
    with open(HERE / f"{name}.csv", newline="", encoding="utf-8") as f:
        r = csv.reader(f)
        head = next(r)
        return head, list(r)


def read_stream():
    with open(HERE / "matlab_randn_seed0.csv", newline="", encoding="utf-8") as f:
        return np.array([float(r[1]) for r in list(csv.reader(f))[1:]])


def block_rows(head, rows, which):
    """Indices (into the sheet's data rows) that a block covers."""
    if which == "all":
        return list(range(len(rows)))
    j = head.index(VESSELS)
    return [i for i, r in enumerate(rows) if (r[j] in LOW) == (which == "low")]


def pair(g, pub, start, mode):
    """Generated value and stream position for each published value: row i with stream value i ('row'),
    or the k-th smallest published with the k-th smallest generated ('set')."""
    m = len(g)
    if mode == "row":
        return g, start + np.arange(m)
    og, op = np.argsort(g, kind="stable"), np.argsort(pub, kind="stable")
    gen, pos = np.empty(m), np.empty(m, dtype=int)
    gen[op], pos[op] = g[og], start + og
    return gen, pos


def main():
    z = read_stream()
    sheets = {s: read_sheet(s) for s in (NH, H)}
    out, ok, n, k_row, k_set = [], 0, 0, 0, 0
    for sheet, col, which, start, mean, sd, dec, mode, src in BLOCKS:
        head, rows = sheets[sheet]
        j, jn = head.index(col), head.index("Num")
        idx = block_rows(head, rows, which)
        m = len(idx)
        pub = np.array([float(rows[i][j]) for i in idx])
        g = mean + sd * z[start:start + m]
        gen, pos = pair(g, pub, start, mode)
        good = np.abs(pub - np.round(gen, dec)) < 1e-9
        for t, i in enumerate(idx):
            d = pub[t] - gen[t]
            out.append({"sheet": sheet, "sheet_row": i + 2, "Num": rows[i][jn],
                        "column": col + ("" if which == "all" else f" [{which}-vessel rows]"),
                        "pairing": mode, "stream_position": int(pos[t]), "published": rows[i][j],
                        "generated": repr(float(gen[t])), "diff": "0" if d == 0 else f"{d:.2e}"})
        for t in np.where(~good)[0]:
            print(f"  not reproduced: {sheet} {col} row {idx[t] + 2}: published {pub[t]}, generated {gen[t]:.6f}")
        label = col + ("" if which == "all" else f" ({which}-vessel rows)")
        how = "in row order" if mode == "row" else "as a set (rows in another order)"
        print(f"{sheet} {label}: {good.sum()} of {m} cells reproduced {how} "
              f"({mean} + {sd}*randn, stream positions {start}-{start + m - 1}, {dec} decimals, {src})")
        ok += int(good.sum())
        n += m
        k_row += int(good.sum()) if mode == "row" else 0
        k_set += int(good.sum()) if mode == "set" else 0
    with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, list(out[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(out)
    print(f"\n{ok} of {n} cells reproduced at the printed precision "
          f"({k_row} in sheet row order, {k_set} as the same set of values in another row order).")
    return 0 if ok == n else 1


if __name__ == "__main__":
    sys.exit(main())
