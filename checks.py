"""Consistency checks on the supplementary workbook and the tables of Yuan, Shao, Zhao & Zhang (2023),
PeerJ 11:e16069. Reads H-type.csv, non-H-type.csv (the two data sheets, transcribed by transcribe.py),
matlab_randn_seed0.csv, and the block table of replay.py. The printed values below are copied from
Tables 1-6 and the text of the article. Needs numpy and scipy; takes about a minute.

  1. the stream layout: blocks, gaps, and how many windows of the stream reproduce each block
  2. row order of the columns that match as a set: one shared row permutation per sheet
  3. what was tried and found nothing: the shared permutation, the categorical columns
  4. printed mean +- SD (Tables 1-3) against the sheets
  5. printed t and P values
  6. Table 3 (its two group columns are the other way round) and the categorical counts
  7. Tables 4 and 5 against the H-type sheet
  8. Pearson correlations with the Gensini score (Figures 1-4)
  9. Table 6 logistic regression
 10. TyG recomputed from TG and FPG; Hcy against the H-type definition; Gensini score against lesion counts
"""
import itertools
import math
import sys
from collections import Counter

import numpy as np
from numpy.lib.stride_tricks import sliding_window_view
from scipy import stats
from scipy.optimize import linear_sum_assignment

sys.dont_write_bytecode = True
import replay  # noqa: E402
from replay import BLOCKS, H, LOW, NH, VESSELS  # noqa: E402

z = replay.read_stream()
head = {}
raw = {}
for s in (NH, H):
    head[s], raw[s] = replay.read_sheet(s)


def column(sheet, name, numeric=True):
    j = head[sheet].index(name)
    v = [r[j] for r in raw[sheet]]
    return np.array([float(x) for x in v]) if numeric else np.array(v)


def title(t):
    print(f"\n{t}")


def sd(x):
    return float(np.std(x, ddof=1))


def pooled_t(m1, s1, n1, m2, s2, n2):
    sp = math.sqrt(((n1 - 1) * s1 ** 2 + (n2 - 1) * s2 ** 2) / (n1 + n2 - 2))
    return (m2 - m1) / (sp * math.sqrt(1 / n1 + 1 / n2))


def welch_t(m1, s1, n1, m2, s2, n2):
    return (m2 - m1) / math.sqrt(s1 ** 2 / n1 + s2 ** 2 / n2)


nN, nH = len(raw[NH]), len(raw[H])

# ------------------------------------------------------------------ 1. stream layout
title("1. Stream layout of the 30 blocks of replay.py (0-based positions in the 16,000-value randn stream)")
blocks = sorted(BLOCKS, key=lambda b: b[3])
end_prev = None
gaps = []
n_unique = 0
multi = []
for sheet, col, which, start, mean, sdv, dec, mode, src in blocks:
    idx = replay.block_rows(head[sheet], raw[sheet], which)
    m = len(idx)
    pub = np.sort(np.array([float(raw[sheet][i][head[sheet].index(col)]) for i in idx]))
    if end_prev is not None and start != end_prev:
        gaps.append((end_prev, start - 1, start - end_prev))
    end_prev = start + m
    # how many windows of the stream give the same set of values with the printed mean and SD
    win = sliding_window_view(z, m) * sdv + mean
    win = np.sort(np.round(win, dec), axis=1)
    hits = np.where(np.all(np.abs(win - pub) < 1e-9, axis=1))[0]
    n_unique += list(hits) == [start]
    if list(hits) != [start]:
        multi.append((sheet, col, which, start, [int(h) for h in hits]))
print(f"blocks start at {blocks[0][3]} and end at {end_prev - 1}; stream positions 0-{blocks[0][3] - 1} and {end_prev}-15999 hold no identified block")
print("stream positions between two identified blocks that no block covers (first, last, count):")
for g in gaps:
    mult = [f"{g[2] // k} x {k}" for k in (nH, nN) if g[2] % k == 0]
    print(f"   {g[0]}-{g[1]}  ({g[2]} values" + (f" = {' = '.join(mult)}" if mult else "") + f"; the sheets have {nN} and {nH} rows)")
print(f"windows of the stream that reproduce a block as a set with the printed mean and SD: exactly one (the listed start) for {n_unique} of {len(blocks)} blocks")
for m_ in multi:
    print("   more than one window:", m_)
print("(a window one position later gives the same set of rounded values when the two values that enter and leave the window round to the same number)")

# ------------------------------------------------------------------ 2. row order
title("2. Row order of the columns that match as a set")
cols9 = ["Sytolic blood pressure", "Diastolic blood pressure(mm Hg)", "FPG(mmol/L)", "TC(mmol/L)", "HDL-C(mmol/L)", "TG(mmol/L)",
         "Hcy(mmol/L)", "GLP-1(pmol/L)", "SAA(mg/L)"]
by = {(b[0], b[1], b[2]): b for b in BLOCKS}


def cname(sheet, c):          # the non-H sheet names its systolic column differently
    return "Sytolic blood pressure(mm Hg)" if (sheet == NH and c == "Sytolic blood pressure") else c


def candidates(sheet, c):
    """For each sheet row, the set of positions inside the block whose generated value (rounded) equals the row's value."""
    b = by[(sheet, cname(sheet, c), "all")]
    _, col, _, start, mean, sdv, dec, _, _ = b
    v = column(sheet, col)
    g = np.round(mean + sdv * z[start:start + len(v)], dec)
    return [set(np.where(np.abs(g - x) < 1e-9)[0]) for x in v]


perms = {}
for sheet in (NH, H):
    n = len(raw[sheet])
    C = {c: candidates(sheet, c) for c in cols9 + ["BMI(kg/m2)" if sheet == NH else "BMI", "Gensini score"]}
    # the nine columns of consecutive blocks: is there one row permutation that explains all of them?
    cost = np.ones((n, n))
    for i in range(n):
        common = set.intersection(*[C[c][i] for c in cols9])
        for j in common:
            cost[i, j] = 0
    r, c_ = linear_sum_assignment(cost)
    perms[sheet] = c_
    rows_common = sum(1 for i in range(n) if set.intersection(*[C[c][i] for c in cols9]))
    n_amb = sum(1 for i in range(n) if len(set.intersection(*[C[c][i] for c in cols9])) > 1)
    print(f"{sheet}: in {rows_common} of {n} rows the nine columns (systolic and diastolic BP, FPG, TC, HDL-C, TG, Hcy, GLP-1, SAA) "
          f"share a stream position; a row permutation consistent with all nine exists: {cost[r, c_].sum() == 0}; rows with more than one candidate: {n_amb}")
    for other in ("BMI(kg/m2)" if sheet == NH else "BMI", "Gensini score"):
        k = sum(1 for i in range(n) if set.intersection(*[C[c][i] for c in cols9]) & C[other][i])
        print(f"   {other}: shares that permutation in {k} of {n} rows")
    # sheet order against stream order, per column
    rho = []
    for b in BLOCKS:
        if b[0] != sheet or b[7] != "set" or b[2] != "all":
            continue
        idx = list(range(n))
        pub = column(sheet, b[1])
        g = b[4] + b[5] * z[b[3]:b[3] + n]
        _, pos = replay.pair(g, pub, b[3], "set")
        rho.append(stats.spearmanr(np.arange(n), pos - b[3])[0])
    print(f"   Spearman correlation of sheet row with stream position, {len(rho)} 'set' columns: |rho| between {min(map(abs, rho)):.2f} and {max(map(abs, rho)):.2f}")
    # the four columns in stream order
    for b in BLOCKS:
        if b[0] == sheet and b[7] == "row":
            print(f"   {b[1]}: row i = stream position {b[3]} + i (replay.py)")

# ------------------------------------------------------------------ 3. what was tried and found nothing
title("3. Tried without a match")
# 3a. the shared permutation as the sort order of a window of normal or uniform draws (MATLAB's randperm is the sort order of rand(1,n))
rs = np.random.RandomState(5489)
words = rs.randint(0, 2 ** 32, size=100000, dtype=np.uint32).astype(np.uint64)
dbl = ((words[:-1] >> np.uint64(5)).astype(float) * 67108864.0 + (words[1:] >> np.uint64(6)).astype(float)) / 9007199254740992.0
for sheet in (NH, H):
    pi = perms[sheet]
    n = len(pi)
    inv = np.argsort(pi)
    found = 0
    for name, stream in (("randn windows", sliding_window_view(z, n)),
                         ("uniform doubles at every 32-bit word offset 0-99,999", sliding_window_view(dbl, 2 * n)[:, ::2])):
        for lo in range(0, len(stream), 20000):
            w = stream[lo:lo + 20000]
            a = np.argsort(w, axis=1, kind="stable")
            r_ = np.argsort(a, axis=1, kind="stable")
            for t in (pi, inv):
                found += int(np.all(a == t, axis=1).sum() + np.all(r_ == t, axis=1).sum())
    print(f"{sheet}: the shared permutation ({n} rows) equals the sort order or rank order of a window of the randn stream (16,000 windows) "
          f"or of the uniform stream (100,000 offsets): {found} windows")


# 3b. categorical columns as a threshold of a window (a perfect separation of the classes by the window's values)
def separates(codes, windows):
    """Windows (rows) whose values order the classes: all values of one class below all of the next, for some class order."""
    classes = sorted(set(codes))
    mn = np.stack([windows[:, codes == c].min(axis=1) for c in classes], axis=1)
    mx = np.stack([windows[:, codes == c].max(axis=1) for c in classes], axis=1)
    ok = np.zeros(len(windows), dtype=bool)
    for order in itertools.permutations(range(len(classes))):
        good = np.ones(len(windows), dtype=bool)
        for a, b in zip(order, order[1:]):
            good &= mx[:, a] <= mn[:, b]
        ok |= good
    return int(ok.sum())


ucode = dbl[0::2][:16000]
print("categorical columns tested as class thresholds of every window of the randn stream and of the aligned uniform stream "
      "(sheet row order, and stream order by the shared permutation), windows that separate the classes:")
cats = ["Gender", "Smoking", VESSELS, "Degree of stenosis"]
for sheet in (NH, H):
    n = len(raw[sheet])
    pi = perms[sheet]
    for c in cats:
        codes = column(sheet, c, numeric=False)
        codes = np.array([sorted(set(codes)).index(x) for x in codes])
        hits = 0
        for st in (z, ucode):
            w = sliding_window_view(st, n)
            hits += separates(codes, w) + separates(codes[np.argsort(pi)], w)
        print(f"   {sheet:10s} {c[:36]:36s} classes {sorted(Counter(codes.tolist()).values())}: {hits}")
control = (z[100:173] > 0.3).astype(int)
print(f"   control: a planted threshold of randn positions 100-172 is found by the same test in {separates(control, sliding_window_view(z, 73))} window(s)")

# ------------------------------------------------------------------ 4. printed mean and SD against the sheets
# (label, non-H column, H column, non-H printed (mean, SD), H printed (mean, SD), printed t)
T = [("Age", "Age(years)", "Age", (63.38, 13.46), (64.21, 12.81), 0.423),
     ("BMI", "BMI(kg/m2)", "BMI", (22.58, 3.67), (23.25, 3.87), 1.176),
     ("Systolic BP", "Sytolic blood pressure(mm Hg)", "Sytolic blood pressure", (163.22, 5.28), (162.54, 5.12), 0.874),
     ("Diastolic BP", "Diastolic blood pressure(mm Hg)", "Diastolic blood pressure(mm Hg)", (94.12, 6.09), (95.27, 6.17), 1.248),
     ("FPG", "FPG(mmol/L)", "FPG(mmol/L)", (7.24, 0.54), (7.11, 0.42), 1.840),
     ("TC", "TC(mmol/L)", "TC(mmol/L)", (4.59, 0.38), (4.47, 0.47), 1.829),
     ("HDL-C", "HDL-C(mmol/L)", "HDL-C(mmol/L)", (1.48, 0.16), (1.49, 0.15), 0.432),
     ("TG", "TG(mmol/L)", "TG(mmol/L)", (1.87, 0.18), (1.89, 0.21), 0.670),
     ("Hcy", "Hcy(mmol/L)", "Hcy(mmol/L)", (7.98, 0.81), (17.32, 1.13), 61.170),
     ("GLP-1", "GLP-1(pmol/L)", "GLP-1(pmol/L)", (35.12, 5.98), (22.65, 4.48), 16.221),
     ("SAA", "SAA(mg/L)", "SAA(mg/L)", (8.18, 1.98), (13.54, 2.76), 14.369),
     ("LAP", "LAP", "LAP", (17.81, 6.14), (26.43, 7.76), 8.007),
     ("TyG", "TyG", "TyG", (6.12, 0.37), (6.51, 0.49), 5.812),
     ("Gensini score", "Gensini score", "Gensini score", (23.57, 3.25), (10.16, 2.78), 29.045)]
N_, H_ = {}, {}
for lab, cn, ch, *_ in T:
    N_[lab], H_[lab] = column(NH, cn), column(H, ch)
title("4. Printed mean +- SD (Tables 1-3) against the same columns of the sheets")
print(f"{'':14s} {'non-H printed':>15s} {'non-H sheet':>15s} {'H printed':>15s} {'H sheet':>15s}")
agree = 0
for lab, cn, ch, pn, ph, t in T:
    sn, sh = (np.mean(N_[lab]), sd(N_[lab])), (np.mean(H_[lab]), sd(H_[lab]))
    agree += (round(sn[0], 2) == pn[0] and round(sn[1], 2) == pn[1]) + (round(sh[0], 2) == ph[0] and round(sh[1], 2) == ph[1])
    print(f"{lab:14s} {pn[0]:7.2f} ±{pn[1]:6.2f} {sn[0]:7.2f} ±{sn[1]:6.2f} {ph[0]:7.2f} ±{ph[1]:6.2f} {sh[0]:7.2f} ±{sh[1]:6.2f}")
print(f"The sheet's mean and SD equal the printed ones to two decimals in {agree} of {2 * len(T)} group columns.")
zs = [(b[0], b[1], b[3], len(replay.block_rows(head[b[0]], raw[b[0]], b[2]))) for b in BLOCKS if b[7] == "row"]
for s_, c_, st, m in zs:
    zz = z[st:st + m]
    print(f"   e.g. {s_} {c_}: the stream block itself has mean {zz.mean():.3f} and SD {sd(zz):.3f}, so the values have mean "
          f"{np.mean(column(s_, c_)):.2f} and SD {sd(column(s_, c_)):.2f} rather than the generator's parameters")
print("For the generated columns the printed mean and SD are the generator's parameters (replay.py), not the statistics of the sheet's values.")

# ------------------------------------------------------------------ 5. printed t and P
title("5. Printed test statistics recomputed (df = 184)")
printed_p = {"Age": 0.673, "BMI": 0.241, "Systolic BP": 0.383, "Diastolic BP": 0.214, "FPG": 0.067, "TC": 0.069, "HDL-C": 0.666, "TG": 0.504}
same = psame = 0
for lab, cn, ch, pn, ph, t in T:
    tp = abs(pooled_t(*pn, nN, *ph, nH))
    tw = abs(welch_t(*pn, nN, *ph, nH))
    ts = abs(stats.ttest_ind(N_[lab], H_[lab]).statistic)
    same += abs(tp - t) < 0.0015
    extra = ""
    if lab in printed_p:
        pp = 2 * stats.t.sf(t, nN + nH - 2)
        psame += abs(pp - printed_p[lab]) < 0.0015
        extra = f"   P printed {printed_p[lab]:.3f}, from printed t {pp:.3f}"
    print(f"{lab:14s} printed t {t:7.3f}   pooled t of the printed mean/SD {tp:7.3f} (Welch {tw:7.3f})   t of the sheet {ts:7.3f}{extra}")
print(f"The printed t equals the pooled t of the printed means and SDs (to 3 decimals) in {same} of {len(T)} rows; "
      f"the printed P equals the two-sided P of the printed t in {psame} of {len(printed_p)} rows.")
print("The Methods say the groups were compared with 'the paired t-test'; the two groups hold different patients (73 and 113).")
tF = abs(stats.ttest_ind(N_["FPG"], H_["FPG"]).statistic)
print(f"For FPG the printed t is 1.840 (P 0.067, 'no significant difference'); the sheet's values give t = {tF:.3f}, P = {2 * stats.t.sf(tF, 184):.4f}.")

# ------------------------------------------------------------------ 6. categorical counts and Table 3
title("6. Categorical counts: Table 1 and Table 3 against the sheets")
male = lambda s: int((column(s, "Gender", False) == "Male").sum())
smok = lambda s: int((column(s, "Smoking", False) == "T").sum())
print(f"Table 1 prints Male {52} / {73} and Smoking {53} / {68} (non-H / H); the sheets hold Male {male(NH)} / {male(H)} and Smoking 'T' {smok(NH)} / {smok(H)}")
for lab, a, b, chi, p in [("sex (male)", (52, 21), (73, 40), 0.885, 0.347), ("smoking", (53, 20), (68, 45), 3.012, 0.083)]:
    c, pp = stats.chi2_contingency([a, b], correction=False)[:2]
    print(f"   chi-square {lab}: printed {chi} (P {p}); from the counts {c:.3f} (P {pp:.3f})")
V = ["No", "Single vessel", "Double branch", "Triple vessel"]
G = ["Grade I", "Grade II", "Grade III", "Grade IV"]
cnt = lambda s, k, L: [int((column(s, k, False) == x).sum()) for x in L]
print("Table 3, stenosed vessels (no / single / double / triple), printed non-H column", [2, 50, 17, 44], "(sum 113), printed H column", [9, 54, 5, 5], "(sum 73)")
print("                                                     sheet non-H", cnt(NH, VESSELS, V), " sheet H", cnt(H, VESSELS, V))
print("Table 3, degree of stenosis (grade I-IV),            printed non-H column", [2, 15, 42, 54], "(sum 113), printed H column", [14, 40, 9, 10], "(sum 73)")
print("                                                     sheet non-H", cnt(NH, "Degree of stenosis", G), " sheet H", cnt(H, "Degree of stenosis", G))
print("The column headed 'Non-H-type (n = 73)' sums to 113 and equals the H-type sheet; the column headed 'H-type (n = 113)' sums to 73 and equals the non-H sheet.")
print("chi-square from the printed counts: vessels %.3f (printed 35.223), stenosis %.3f (printed 66.443)" % (
    stats.chi2_contingency([[2, 50, 17, 44], [9, 54, 5, 5]])[0], stats.chi2_contingency([[2, 15, 42, 54], [14, 40, 9, 10]])[0]))
print("Gensini score: Table 3 prints 23.57 / 10.16 (non-H / H) and t 29.045; from the printed mean and SD the pooled t is %.3f and Welch's is %.3f" % (
    abs(pooled_t(23.57, 3.25, 73, 10.16, 2.78, 113)), abs(welch_t(23.57, 3.25, 73, 10.16, 2.78, 113))))
ves, gr = column(H, VESSELS, False), column(H, "Degree of stenosis", False)
low4 = np.isin(ves, LOW)
low5 = np.isin(gr, ["Grade I", "Grade II"])
print(f"The sheet's H-type rows split {int(low4.sum())} / {int((~low4).sum())} by lesion count (Table 4 n = 52 / 61) and {int(low5.sum())} / {int((~low5).sum())} by stenosis grade (Table 5 n = 17 / 96).")

# ------------------------------------------------------------------ 7. Tables 4 and 5
title("7. Tables 4 and 5 (H-type patients): printed mean +- SD against the sheet's rows, and against the generator parameters")
LAPh, TYGh = H_["LAP"], H_["TyG"]
rows = [("Table 4, no or single vessel", low4, 52, (25.87, 6.25), (5.87, 0.42)),
        ("Table 4, double or triple vessel", ~low4, 61, (28.91, 7.17), (7.98, 0.58)),
        ("Table 5, grade I-II", low5, 17, (25.12, 6.18), (5.98, 0.48)),
        ("Table 5, grade III-IV", ~low5, 96, (29.76, 7.95), (7.76, 0.57))]
for lab, m, n, plap, ptyg in rows:
    print(f"{lab:34s} n printed {n:3d} sheet {int(m.sum()):3d} | LAP printed {plap[0]:5.2f} ±{plap[1]:4.2f} sheet {np.mean(LAPh[m]):5.2f} ±{sd(LAPh[m]):4.2f}"
          f" | TyG printed {ptyg[0]:4.2f} ±{ptyg[1]:4.2f} sheet {np.mean(TYGh[m]):4.2f} ±{sd(TYGh[m]):4.2f}")
print("Table 4's means and SDs are the parameters of the four H-type LAP and TyG blocks in replay.py; the Table 5 subgroups (17 / 96) match no block:")
for lab, m, n, plap, ptyg in rows[2:]:
    for cn, v, p in (("LAP", LAPh, plap), ("TyG", TYGh, ptyg)):
        x = np.sort(v[m])
        w = np.sort(np.round(sliding_window_view(z, len(x)) * p[1] + p[0], 1), axis=1)
        print(f"   {lab} {cn}: windows of the stream whose rounded values equal the sheet's {len(x)} values as a set: {int(np.all(np.abs(w - x) < 1e-9, axis=1).sum())}")
for lab, (a, b) in {"Table 4": (rows[0], rows[1]), "Table 5": (rows[2], rows[3])}.items():
    wl = (a[2] * a[3][0] + b[2] * b[3][0]) / (a[2] + b[2])
    wt = (a[2] * a[4][0] + b[2] * b[4][0]) / (a[2] + b[2])
    print(f"{lab}: size-weighted mean of its two subgroups is LAP {wl:.2f}, TyG {wt:.2f}; Table 2 prints 26.43 and 6.51 for all 113 H-type patients")
print("printed t for Table 4: LAP 2.382, TyG 21.803 (pooled from the printed values: %.3f, %.3f); Table 5: 2.284, 12.125 (%.3f, %.3f)" % (
    pooled_t(25.87, 6.25, 52, 28.91, 7.17, 61), pooled_t(5.87, 0.42, 52, 7.98, 0.58, 61),
    pooled_t(25.12, 6.18, 17, 29.76, 7.95, 96), pooled_t(5.98, 0.48, 17, 7.76, 0.57, 96)))

# ------------------------------------------------------------------ 8. correlations with the Gensini score
title("8. Pearson correlations with the Gensini score (Figures 1-4), H-type sheet (n = 113)")
for lab, c, r, p in [("LAP", "LAP", 0.254, 0.021), ("TyG", "TyG", 0.262, 0.011), ("SAA", "SAA(mg/L)", 0.299, 0.021), ("GLP-1", "GLP-1(pmol/L)", -0.291, 0.001)]:
    rr, pp = stats.pearsonr(H_[lab], H_["Gensini score"])
    t = r * math.sqrt((nH - 2) / (1 - r * r))
    print(f"{lab:6s} printed r {r:6.3f} (P {p})  sheet r {rr:6.3f} (P {pp:.3f})  P for the printed r at n = 113: {2 * stats.t.sf(abs(t), nH - 2):.4f}")
print("The printed P values are not a function of |r| alone (r = 0.254 and r = 0.299 both print P = 0.021), and none equals the P for its r at n = 113.")
print("The sheet's correlations are those of independent columns: the largest |r| between any two columns of the H-type sheet is %.2f" % (
    max(abs(np.corrcoef(H_[a], H_[b])[0, 1]) for a, b in itertools.combinations([k for k in H_], 2))))

# ------------------------------------------------------------------ 9. Table 6
title("9. Table 6 logistic regression (H-type: grade III-IV = 1 against grade I-II = 0, TyG and LAP), recomputed on the sheet")
y = (~low5).astype(float)
X = np.c_[np.ones(nH), TYGh, LAPh]
b = np.zeros(3)
for _ in range(50):
    p = 1 / (1 + np.exp(-X @ b))
    b = b + np.linalg.solve(X.T @ (X * (p * (1 - p))[:, None]), X.T @ (y - p))
se = np.sqrt(np.diag(np.linalg.inv(X.T @ (X * (p * (1 - p))[:, None]))))
for lab, i, (orr, wald, beta, sep, lo, hi) in [("TyG", 1, (2.687, 5.764, 1.024, 0.465, 1.298, 6.431)), ("LAP", 2, (4.512, 7.789, 1.652, 0.537, 1.514, 13.326))]:
    print(f"{lab}: printed OR {orr}, B {beta}, SE {sep}, Wald {wald}, CI [{lo}-{hi}], P < 0.001")
    print(f"     exp(printed B) = {math.exp(beta):.3f}; exp(B +- 1.96 SE) = [{math.exp(beta - 1.96 * sep):.3f}, {math.exp(beta + 1.96 * sep):.3f}]; "
          f"(B/SE)^2 = {(beta / sep) ** 2:.3f}; P of Wald {wald} on 1 df = {stats.chi2.sf(wald, 1):.4f}")
    print(f"     fit on the sheet: B {b[i]:.3f}, SE {se[i]:.3f}, OR {math.exp(b[i]):.3f}, P {max(2 * stats.norm.sf(abs(b[i] / se[i])), 0.001):.3f} (0.001 = below 0.001)")
print("Table 6 lists LAP with OR 4.512; the Results text calls the second variable 'TyG-LAP'. The sheet fit uses TyG and LAP as separate predictors.")

# ------------------------------------------------------------------ 10. TyG, Hcy, Gensini
title("10. TyG from TG and FPG, Hcy against the H-type definition, Gensini score against lesion counts")
print("Methods: TyG = ln[TG (mg/dl) x FPG (mg/dl) / 2]; the sheets list TG and FPG in mmol/L (x 88.57 and x 18.016 for mg/dl)")
for lab, s in [("non-H", NH), ("H", H)]:
    calc = np.log(column(s, "TG(mmol/L)") * 88.57 * column(s, "FPG(mmol/L)") * 18.016 / 2)
    tyg = column(s, "TyG")
    print(f"{lab:6s} listed TyG mean {np.mean(tyg):.2f} (range {tyg.min():.1f}-{tyg.max():.1f}); recomputed mean {np.mean(calc):.2f} "
          f"(range {calc.min():.2f}-{calc.max():.2f}); correlation listed vs recomputed {np.corrcoef(calc, tyg)[0, 1]:.3f}")
hcyN, hcyH = column(NH, "Hcy(mmol/L)"), column(H, "Hcy(mmol/L)")
print(f"Methods: H-type = Hcy >= 15; in the sheets H-type rows with Hcy below 15: {int((hcyH < 15).sum())} of {nH} (minimum {hcyH.min():.1f}); non-H rows at or above 15: {int((hcyN >= 15).sum())} (maximum {hcyN.max():.1f})")
for lab, s in [("non-H", NH), ("H", H)]:
    v = np.array([V.index(x) for x in column(s, VESSELS, False)])
    gs = column(s, "Gensini score")
    print(f"{lab:6s} Spearman correlation of the number of stenosed vessels with the Gensini score: {stats.spearmanr(v, gs)[0]:.2f}; "
          f"mean Gensini score {gs.mean():.2f}, mean vessel code {v.mean():.2f} (0 none, 3 triple)")
