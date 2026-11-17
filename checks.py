"""Consistency checks on Data S4 of Mao et al. 2025 that need no random-number generator, plus a few
that use the seed-1234 stream from replay.py.  Run:  python checks.py   (about a minute; --no-scan skips check 9)
"""
import csv
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy import stats

import replay as R

HERE = Path(__file__).resolve().parent
sheets = defaultdict(dict)
for r in csv.DictReader(open(HERE / "PMC12571087-source-data-s4.csv", encoding="utf-8")):
    sheets[r["sheet"]][r["cell"]] = r["text"]
recipes = {r["id"]: r for r in csv.DictReader(open(HERE / "recipes.csv", encoding="utf-8"))}
z = R.rnorm_std(R.r_set_seed(R.SEED), 20000)


def column(sheet, col, row_first):
    return np.array([c[3] for c in R.cells_of(sheets[sheet], col, row_first)])


# ---------------------------------------------------------------------------------------------
print("[1] Sample sizes of the columns against the figure legends")
n1i = {c: len(column("Fig. 1I", c, 4)) for c in "ABCDEFGHI"}
print("    Fig. 1I columns A-I:", n1i, "-> range", min(n1i.values()), "to", max(n1i.values()),
      '(legend: "n = 65 to 77")')
n5b = {c: len(column("Fig. 5B", c, 4)) for c in "ABCD"}
print("    Fig. 5B columns 0, 25, 50, 100 mM:", n5b, "-> range", min(n5b.values()), "to", max(n5b.values()),
      '(legend: "n = 63 to 75")')

# ---------------------------------------------------------------------------------------------
print("\n[2] The paper's statistic for Fig. 1I recomputed from the published values")
A, B, C = (column("Fig. 1I", c, 4) for c in "ABC")
for name, T in (("W + OS", C), ("W + W", B)):
    red = (1 - T.mean() / A.mean()) * 100
    mw = stats.mannwhitneyu(A, T)
    t = stats.ttest_ind(A, T)
    print(f"    Ctrl vs {name}: mean {A.mean():.4f} vs {T.mean():.4f}, reduction {red:.2f}%, "
          f"Mann-Whitney P = {mw.pvalue:.2e}, Student t P = {t.pvalue:.2e}")
se = 100 * np.sqrt((C.std(ddof=1) ** 2 / len(C)) / A.mean() ** 2
                   + (C.mean() ** 2 * A.std(ddof=1) ** 2 / len(A)) / A.mean() ** 4)
print('    Text: "larval growth (up to 28.4 ± 2.6%, P = 8.7 × 10 −12 )": the 28.4% and the 8.7e-12 are the W + OS '
      f"values above; the ± 2.6 is not reproduced by a delta-method SEM of the reduction ({se:.1f}).")

# ---------------------------------------------------------------------------------------------
print("\n[3] Fig. 1I columns A-C: which constant added to the mean makes all cells match (sd 0.25)")
for rid in ("1I-A", "1I-B", "1I-C"):
    rc = recipes[rid]
    cells = R.cells_of(sheets["Fig. 1I"], rc["col"], 4)
    p0, m = int(rc["p0"]), float(rc["m"])
    row = []
    for sh in (0, 0.002, 0.0025, 0.003, 0.005):
        gen = np.array([R.rnd(m + sh + 0.25 * z[p0 + i], 2) for i in range(len(cells))])
        row.append((sh, int((np.abs(gen - np.array([c[3] for c in cells])) < 1e-9).sum())))
    print(f"    {rid}: n = {len(cells)}; matching cells by added constant: {row}")
print("    Only +0.0025 reproduces every cell, i.e. value = round(m + 0.0025 + 0.25 z, 2).")

# ---------------------------------------------------------------------------------------------
print("\n[4] Skipped draws (columns with a threshold): all skipped draws lie below it, all used ones above")
for rid, rc in recipes.items():
    if not rc["thr"]:
        continue
    res = R.run_recipe(rc, z, sheets[rc["sheet"]])
    m, s, thr = float(rc["m"]), float(rc["s"]), float(rc["thr"])
    used = [r["stream"] for r in res]
    skipped = [p for p in range(used[0], used[-1] + 1) if p not in set(used)]
    raw = lambda p: m + s * z[p]
    print(f"    {rid:8s} draws {used[0]}-{used[-1]}: {len(used)} used, {len(skipped)} skipped "
          f"(largest skipped {max(raw(p) for p in skipped):.4f}, smallest used {min(raw(p) for p in used):.4f}; "
          f"threshold {thr})")

mins = {rid: min(r["pub"] for r in R.run_recipe(recipes[rid], z, sheets[recipes[rid]["sheet"]]))
        for rid in ("5B-25", "5B-50", "S12-G25", "S12-G50", "S12-F25", "S12-F50")}
print("    smallest published value in each of the six columns:", mins)

# ---------------------------------------------------------------------------------------------
print("\n[5] Where each column starts and ends in the stream")
ends = {}
for rid, rc in recipes.items():
    res = R.run_recipe(rc, z, sheets[rc["sheet"]])
    ends[rid] = res[-1]["stream"] + 1
    print(f"    {rid:8s} first draw {int(rc['p0']):4d}, last used draw {res[-1]['stream']:4d}")
print("    Fig. 5B 25 mM ends at", ends["5B-25"], "- Fig. 5B 50 mM starts at", recipes["5B-50"]["p0"],
      "; 50 mM ends at", ends["5B-50"], "- S12 glucose 25 starts at", recipes["S12-G25"]["p0"])
print("    S12 glucose 25 ends at", ends["S12-G25"], "- glucose 50 starts at", recipes["S12-G50"]["p0"],
      "; glucose 50 ends at", ends["S12-G50"], "- fructose 25 starts at", recipes["S12-F25"]["p0"],
      "; fructose 25 ends at", ends["S12-F25"], "- fructose 50 starts at", recipes["S12-F50"]["p0"])
print("    Fig. 1I A-C are consecutive (0, 70, 141); S6 columns sit at multiples of 15.")

# ---------------------------------------------------------------------------------------------
print("\n[6] Cells of a partly reproducing column that do not match")
for rid, rc in recipes.items():
    if int(rc["expected_unmatched"]) == 0:
        continue
    res = R.run_recipe(rc, z, sheets[rc["sheet"]])
    tol = 0.5 * 10.0 ** (-int(rc["dec"])) + 1e-9
    bad = [r for r in res if abs(r["pub"] - r["gen"]) > tol]
    below = sum(r["pub"] < r["gen"] for r in bad)
    ratios = [r["pub"] / r["gen"] for r in bad if r["gen"] > 0]
    rt = f"; ratio published/generated {min(ratios):.2f}-{max(ratios):.2f}" if ratios else ""
    print(f"    {rid:8s}: {len(bad)} of {len(res)} cells differ; published below generated in {below}{rt}")
rc = recipes["S6-J-KD1"]
res = R.run_recipe(rc, z, sheets[rc["sheet"]])
j27 = [r for r in res if r["cell"] == "J27"][0]
print(f"    S6 J27: published {j27['pub']}, generated {j27['gen']:.3f} (equal in absolute value)")

# ---------------------------------------------------------------------------------------------
print("\n[7] Fig. S6 early height (one decimal): rounding the draw once or twice")
for rid in ("S6-H-WT", "S6-H-KD1", "S6-H-KD6"):
    rc = recipes[rid]
    cells = R.cells_of(sheets["Fig. S6"], rc["col"], 23)
    m, s, p0 = float(rc["m"]), float(rc["s"]), int(rc["p0"])
    pub = np.array([c[3] for c in cells])
    one = np.array([R.rnd(m + s * z[p0 + i], 1) for i in range(len(cells))])
    two = np.array([R.rnd(R.rnd(m + s * z[p0 + i], 2), 1) for i in range(len(cells))])
    print(f"    {rid:9s} round to 1 decimal: {int((np.abs(one - pub) < 1e-9).sum())} of {len(pub)}; "
          f"round to 2 decimals, then to 1: {int((np.abs(two - pub) < 1e-9).sum())} of {len(pub)}")

# ---------------------------------------------------------------------------------------------
print("\n[8] Scale factor k of the partly reproducing Fig. 1I columns: range of k that gives the most matches")
for rid in ("1I-D", "1I-E", "1I-H"):
    rc = recipes[rid]
    cells = R.cells_of(sheets["Fig. 1I"], rc["col"], 4)
    pub = np.array([c[3] for c in cells])
    X = np.array([R.rnd(float(rc["m"]) + float(rc["shift"]) + float(rc["s"]) * z[int(rc["p0"]) + i], 2)
                  for i in range(len(cells))])
    ks = np.arange(0.9, 1.5, 0.0001)
    n = np.array([(np.abs(np.array([R.rnd(k * x, 2) for x in X]) - pub) < 1e-9).sum() for k in ks])
    good = ks[n == n.max()]
    print(f"    {rid}: base round({rc['m']} + 0.0025 + {rc['s']} z, 2); k from {good.min():.4f} to {good.max():.4f} "
          f"gives {n.max()} of {len(pub)} cells (recipe uses k = {rc['k']})")

# ---------------------------------------------------------------------------------------------
if "--no-scan" not in sys.argv:
    print("\n[9] Every numeric column of the workbook against the seed-1234 stream (positions 0-19999)")
    L = 8
    cs = np.concatenate([[0], np.cumsum(z)])
    cs2 = np.concatenate([[0], np.cumsum(z * z)])
    mu = (cs[L:] - cs[:-L]) / L
    ss = (cs2[L:] - cs2[:-L]) - L * mu * mu
    covered = {(r["sheet"], r["col"]) for r in recipes.values()}
    found, ncols = [], 0
    for sh, cells in sheets.items():
        bycol = defaultdict(dict)
        for a, t in cells.items():
            col = "".join(ch for ch in a if ch.isalpha())
            row = int("".join(ch for ch in a if ch.isdigit()))
            v = R.num(t)
            if v is not None:
                bycol[col][row] = v
        for col, d in bycol.items():
            ncols += 1
            cnt = defaultdict(int)
            rows = sorted(d)
            for i in range(len(rows) - L + 1):
                if rows[i + L - 1] - rows[i] != L - 1:
                    continue
                w = np.array([d[r] for r in rows[i:i + L]])
                if len(set(w)) < 5:
                    continue
                wc = w - w.mean()
                r = np.correlate(z, wc, "valid") / np.sqrt(ss * (wc ** 2).sum())
                for k in np.where(r > 0.995)[0]:
                    cnt[int(k) - (rows[i] - 1)] += 1
            hit = [(dg, n) for dg, n in cnt.items() if n >= 3]
            if hit:
                found.append((sh, col, sorted(hit, key=lambda t: -t[1])[:3]))
    print(f"    {ncols} numeric columns scanned; {len(found)} contain >= 3 overlapping {L}-cell windows with r > 0.995 "
          "on one stream diagonal:")
    for sh, col, hit in found:
        tag = "recipe" if (sh, col) in covered else "NO RECIPE"
        print(f"      {sh:8s} column {col:2s}: diagonal(s) (stream position of row 1, windows) {hit}  [{tag}]")

# ---------------------------------------------------------------------------------------------
kit = HERE / "rngdetect_replay_kit" / "published_values.csv"
if kit.exists():
    print("\n[10] The replay kit's published values against this transcription")
    import re
    n = bad = 0
    for r in csv.DictReader(open(kit, encoding="utf-8")):
        m = re.match(r".*\[(.+)\] ([A-Z]+\d+)$", r["location"])
        t = sheets[m.group(1)][m.group(2)]
        n += 1
        bad += abs(float(t) - float(r["published"])) > 1e-9
    print(f"    {n} kit values, {bad} differ from the transcription")
