"""Regenerate values of Data S4 of Mao et al. 2025 (Sci. Adv. 11, eadx5951) from R's set.seed(1234); rnorm().

The source-data workbook (adx5951_data_s4.xlsx) is transcribed cell by cell in
PMC12571087-source-data-s4.csv.  recipes.csv lists, for each column that matches, where its
values start in the rnorm stream and how a draw z becomes a value:

    plain      value = round(m + shift + s*z, dec)                      (Fig. 1I A-C, Fig. 5B 25 mM, S12, S1)
    two-stage  value = round(k * round(m + shift + s*z, d1), dec)       (Fig. 1I D/E/H, Fig. 5B 50 mM, S6 H: k = 1)
    quantised  value = q * round((m + s*z) / q)                         (Fig. S6 root biomass)

and, where `thr` is set, draws with m + s*z < thr are skipped (not used).  Each recipe starts
at stream position `p0` (0-based; R's z[p0 + 1]) of a fresh set.seed(1234).  A recipe's cells
are the numeric cells of the column from `row_first` down to the first empty cell.

R's generator is implemented here from its documented algorithm (set.seed scrambling,
Mersenne Twister, two uniforms per normal, Wichura's AS241 inverse normal); `Rscript replay.R`
gives the same numbers from R itself.

Run:  python replay.py   (needs only numpy; writes compare.csv and not_reproduced.csv; exits
non-zero if a column that should reproduce completely does not, or if a partly reproducing
column's list of non-matching cells changes size)
"""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "PMC12571087-source-data-s4.csv"
RECIPES = HERE / "recipes.csv"
SEED = 1234
N_DRAWS = 1000          # stream positions 0-999 cover every recipe


# ---------------------------------------------------------------- R's RNG, in NumPy -------
def r_set_seed(seed):
    """R's set.seed(seed) for the default Mersenne-Twister: scramble, then load the state."""
    s = seed & 0xFFFFFFFF
    for _ in range(50):
        s = (69069 * s + 1) & 0xFFFFFFFF
    words = []
    for _ in range(625):
        s = (69069 * s + 1) & 0xFFFFFFFF
        words.append(s)
    key = np.array(words[1:], dtype=np.uint32)   # words[0] is R's dummy[0] (mti), reset to 624
    rs = np.random.RandomState()
    rs.set_state(("MT19937", key, 624, 0, 0.0))
    return rs


def unif_rand(rs, n):
    """n uniforms in (0, 1) as R's unif_rand(): 32-bit word * 2^-32, nudged off 0 and 1."""
    w = rs.randint(0, 2**32, size=n, dtype=np.uint32).astype(np.float64)
    u = w * 2.3283064365386963e-10
    i32 = 2.328306437080797e-10
    return np.where(u <= 0.0, 0.5 * i32, np.where(1.0 - u <= 0.0, 1.0 - 0.5 * i32, u))


def _poly(coefs, x):
    r = 0.0
    for c in reversed(coefs):
        r = r * x + c
    return r


def qnorm(p):
    """Wichura's AS241 (PPND16), as in R's qnorm()."""
    q = p - 0.5
    if abs(q) <= 0.425:
        r = 0.180625 - q * q
        return q * _poly([3.3871328727963666080, 1.3314166789178437745e+2, 1.9715909503065514427e+3,
                          1.3731693765509461125e+4, 4.5921953931549871457e+4, 6.7265770927008700853e+4,
                          3.3430575583588128105e+4, 2.5090809287301226727e+3], r) / \
            _poly([1.0, 4.2313330701600911252e+1, 6.8718700749205790830e+2, 5.3941960214247511077e+3,
                   2.1213794301586595867e+4, 3.9307895800092710610e+4, 2.8729085735721942674e+4,
                   5.2264952788528545610e+3], r)
    r = p if q < 0 else 1.0 - p
    r = np.sqrt(-np.log(r))
    if r <= 5.0:
        r -= 1.6
        val = _poly([1.42343711074968357734, 4.63033784615654529590, 5.76949722146069140550,
                     3.64784832476320460504, 1.27045825245236838258, 2.41780725177450611770e-1,
                     2.27238449892691845833e-2, 7.74545014278341407640e-4], r) / \
            _poly([1.0, 2.05319162663775882187, 1.67638483018380384940, 6.89767334985100004550e-1,
                   1.48103976427480074590e-1, 1.51986665636164571966e-2, 5.47593808499534494600e-4,
                   1.05075007164441684324e-9], r)
    else:
        r -= 5.0
        val = _poly([6.65790464350110377720, 5.46378491116411436990, 1.78482653991729133580,
                     2.96560571828504891230e-1, 2.65321895265761230930e-2, 1.24266094738807843860e-3,
                     2.71155556874348757815e-5, 2.01033439929228813265e-7], r) / \
            _poly([1.0, 5.99832206555887937690e-1, 1.36929880922735805310e-1, 1.48753612908506148525e-2,
                   7.86869131145613259100e-4, 1.84631831751005468180e-5, 1.42151175831644588870e-7,
                   2.04426310338993978564e-15], r)
    return -val if q < 0 else val


def rnorm_std(rs, n):
    """n standard normals as R's default 'Inversion': two uniforms per normal."""
    big = 134217728.0
    out = np.empty(n)
    for k in range(n):
        u1, u2 = unif_rand(rs, 2)
        u = float(int(big * u1)) + u2
        out[k] = qnorm(u / big)
    return out


def rnd(x, d):
    """Round half up to d decimals (a tie such as 1.125 -> 1.13)."""
    f = 10.0 ** d
    return np.floor(x * f + 0.5 + 1e-9) / f


# ---------------------------------------------------------------- recipes ------------------
def num(s):
    try:
        return float(s)
    except ValueError:
        return None


def fnum(s):
    return None if s == "" else float(s)


def cells_of(sheet_cells, col, row_first):
    """(row, address, text, value) of the numeric cells of a column, from row_first to the first gap."""
    out, r = [], row_first
    while True:
        a = f"{col}{r}"
        if a not in sheet_cells:
            break
        t = sheet_cells[a]
        v = num(t)
        if v is None:
            break
        out.append((r, a, t, v))
        r += 1
    return out


def run_recipe(rc, z, sheet_cells):
    """Return list of dicts with published, generated, stream index for every cell of the column."""
    m, s, shift = float(rc["m"]), float(rc["s"]), float(rc["shift"])
    k, q, thr = fnum(rc["k"]), fnum(rc["q"]), fnum(rc["thr"])
    d1, dec = (int(rc["d1"]) if rc["d1"] else None), int(rc["dec"])
    p = int(rc["p0"])
    out = []
    for row, addr, text, pub in cells_of(sheet_cells, rc["col"], int(rc["row_first"])):
        while thr is not None and m + s * z[p] < thr:
            p += 1                                   # draw below the threshold: skipped
        if q is not None:
            gen = q * float(rnd((m + s * z[p]) / q, 0))
        else:
            x = float(m + shift + s * z[p])
            gen = float(k) * float(rnd(x, d1)) if d1 is not None else x
        out.append(dict(row=row, cell=addr, text=text, pub=pub, gen=gen, stream=p))
        p += 1
    return out


def main():
    z = rnorm_std(r_set_seed(SEED), N_DRAWS)
    sheets = {}
    for r in csv.DictReader(open(DATA, encoding="utf-8")):
        sheets.setdefault(r["sheet"], {})[r["cell"]] = r["text"]
    recipes = list(csv.DictReader(open(RECIPES, encoding="utf-8")))
    ok_rows, bad_rows, failed = [], [], False
    tot_ok = tot_cells = 0
    for rc in recipes:
        dec = int(rc["dec"])
        tol = 0.5 * 10.0 ** (-dec) + 1e-9
        res = run_recipe(rc, z, sheets[rc["sheet"]])
        hit = [abs(r["pub"] - r["gen"]) <= tol for r in res]
        n_ok, n_bad = sum(hit), len(hit) - sum(hit)
        for r, h in zip(res, hit):
            d = r["pub"] - r["gen"]
            row = {"recipe": rc["id"], "sheet": rc["sheet"], "cell": r["cell"], "column": rc["column"],
                   "row": r["row"], "stream_position": r["stream"], "published": r["text"],
                   "generated": repr(r["gen"]), "diff": "0" if d == 0 else f"{d:.2e}"}
            (ok_rows if h else bad_rows).append(row)
        exp = int(rc["expected_unmatched"])
        status = "ok" if n_bad == exp else "CHANGED"
        if n_bad != exp:
            failed = True
        print(f"{rc['id']:9s} {rc['sheet']:9s} col {rc['col']:2s} {n_ok:3d} of {len(hit):3d} cells reproduced"
              + (f"; {n_bad} not reproduced (expected {exp}: {status})" if n_bad or exp else ""))
        tot_ok += n_ok
        tot_cells += len(hit)
    fields = ["recipe", "sheet", "cell", "column", "row", "stream_position", "published", "generated", "diff"]
    for name, rows in (("compare.csv", ok_rows), ("not_reproduced.csv", bad_rows)):
        with open(HERE / name, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=fields)
            w.writeheader()
            w.writerows(rows)
    print(f"\n{len(bad_rows)} cells of the same columns do not reproduce (listed in not_reproduced.csv)")
    print(f"{tot_ok} of {tot_ok} claimed cells reproduced ({tot_cells} cells in {len(recipes)} columns examined)")
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
