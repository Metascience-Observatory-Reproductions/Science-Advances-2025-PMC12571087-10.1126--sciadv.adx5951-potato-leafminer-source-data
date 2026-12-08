"""Draw the generated values on the published figures (overlays/figure_<N>_overlay.png).

The figures of this paper are raster images inside the article PDF and the supplementary PDF,
so no plotted point can be read back as a number. Instead, every bar and box of a figure panel
whose source-data column holds reproduced cells is recomputed twice from the data:
  - red ring: the bar height (mean) or the box mean (black triangle) computed from the published
    source-data column, converted to the image with the panel's own tick marks. A ring sitting on
    the bar top or triangle shows that the panel was drawn from this column;
  - black +: the same statistic with every reproduced cell replaced by its generated value
    (compare.csv), and black caps at mean +/- SEM (bars) or black dashes at the quartiles, median
    and whisker ends (boxes, Tukey 1.5 IQR, quantile type 7 as in ggplot2);
  - grey ring: a bar or box of the same panel whose column holds no reproduced cell.
Relative panels (Fig. 1I, Fig. S1B) divide each column by the mean of the panel's Ctrl column.

Needs PyMuPDF, NumPy and matplotlib. The PDFs are not redistributed: put the article PDF
(10.1126--sciadv.adx5951.pdf) and the supplementary PDF (sciadv.adx5951_sm.pdf) in sources/.
Tick-mark and group positions below are pixel coordinates in the embedded figure image, read
from the tick marks and bar or box outlines of each panel.
"""
import csv
from pathlib import Path

import fitz
import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = Path(__file__).resolve().parent
SRC = HERE / "sources"
OUT = HERE / "overlays"
DATA = HERE / "PMC12571087-source-data-s4.csv"
ARTICLE = SRC / "10.1126--sciadv.adx5951.pdf"
SUPP = SRC / "sciadv.adx5951_sm.pdf"
GEN = "R set.seed(1234); rnorm()"
CREDIT = "{fig} of Mao et al. 2025 (CC BY 4.0), with markers added."

# One entry per figure. pdf/page: where the figure image is; crop: (x0, y0, x1, y1) in image
# pixels. Each panel: kind (bar/box), y calibration ((pixel, value), (pixel, value)) from two
# tick marks, rel = index of the Ctrl group for relative panels, groups = (x pixel, sheet,
# column, first data row).
FIGURES = [
    dict(name="1I", title="Figure 1I", pdf=ARTICLE, page=3, crop=(2170, 3290, 4320, 4363), panels=[
        dict(kind="bar", y=((4166.5, 0), (3502.5, 150)), rel=0, groups=[
            (2500.5, "Fig. 1I", "A", 4), (2671.0, "Fig. 1I", "B", 4), (2842.0, "Fig. 1I", "C", 4)]),
        dict(kind="bar", y=((4166.5, 0), (3502.5, 150)), rel=0, groups=[
            (3126.0, "Fig. 1I", "D", 4), (3293.5, "Fig. 1I", "E", 4), (3460.5, "Fig. 1I", "F", 4)]),
        dict(kind="bar", y=((4166.5, 0), (3502.5, 150)), rel=0, groups=[
            (3739.0, "Fig. 1I", "G", 4), (3906.0, "Fig. 1I", "H", 4), (4073.5, "Fig. 1I", "I", 4)]),
    ]),
    dict(name="5B", title="Figure 5B", pdf=ARTICLE, page=8, crop=(1300, 0, 2090, 1060), panels=[
        dict(kind="box", y=((807.5, 0), (77.5, 5)), rel=None, groups=[
            (1550.0, "Fig. 5B", "A", 4), (1677.0, "Fig. 5B", "B", 4),
            (1804.0, "Fig. 5B", "C", 4), (1931.0, "Fig. 5B", "D", 4)]),
    ]),
    dict(name="S1", title="Figure S1B", pdf=SUPP, page=10, crop=(300, 25, 605, 430), panels=[
        dict(kind="bar", y=((362.5, 0), (45.5, 160)), rel=0, groups=[
            (413.5, "Fig. S1", "D", 3), (483.5, "Fig. S1", "E", 3), (553.5, "Fig. S1", "F", 3)]),
    ]),
    dict(name="S6", title="Figure S6H and S6J", pdf=SUPP, page=17, crop=(330, 820, 948, 1162), panels=[
        dict(kind="bar", y=((1082.5, 0), (848.5, 60)), rel=None, groups=[
            (414.5, "Fig. S6", "A", 23), (458.5, "Fig. S6", "B", 23), (502.0, "Fig. S6", "C", 23)]),
        dict(kind="bar", y=((1080.0, 0), (850.5, 1.5)), rel=None, groups=[
            (831.5, "Fig. S6", "I", 23), (874.5, "Fig. S6", "J", 23), (917.5, "Fig. S6", "K", 23)]),
    ]),
    # The 0 mM boxes of Fig. S12A are the Fig. 5B control column ("Sharing the same dataset
    # with Fig. 5B" in the sheet).
    dict(name="S12", title="Figure S12A", pdf=SUPP, page=26, crop=(0, 0, 744, 440), panels=[
        dict(kind="box", y=((363.0, 0), (58.5, 5)), rel=None, groups=[
            (121.0, "Fig. 5B", "A", 4), (198.0, "Fig. S12", "B", 4),
            (274.5, "Fig. S12", "C", 4), (351.0, "Fig. S12", "D", 4)]),
        dict(kind="box", y=((363.0, 0), (58.5, 5)), rel=None, groups=[
            (465.5, "Fig. 5B", "A", 4), (542.0, "Fig. S12", "F", 4),
            (618.5, "Fig. S12", "G", 4), (695.5, "Fig. S12", "H", 4)]),
    ]),
    dict(name="S22", title="Figure S22F", pdf=SUPP, page=40, crop=(862, 1065, 1153, 1625), panels=[
        dict(kind="box", y=((1476.0, 0), (1118.0, 4)), rel=None, groups=[
            (990.0, "Fig. S22", "E", 24), (1067.0, "Fig. S22", "F", 24)]),
    ]),
]


def load():
    cells = {}
    with open(DATA, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            cells[(r["sheet"], r["cell"])] = r["text"]
    gen, info = {}, {}
    with open(HERE / "compare.csv", newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            gen[(r["sheet"], r["cell"])] = (float(r["generated"]), float(r["diff"]), r["recipe"],
                                            int(r["stream_position"]))
    with open(HERE / "recipes.csv", newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            info[r["id"]] = r
    return cells, gen, info


def column(cells, gen, sheet, col, r0):
    """Consecutive numeric cells from row r0: published values, values with generated cells
    swapped in, and the compare.csv entries of the reproduced cells."""
    pub, mix, hits = [], [], []
    r = r0
    while True:
        t = cells.get((sheet, f"{col}{r}"))
        try:
            v = float(t)
        except (TypeError, ValueError):
            break
        g = gen.get((sheet, f"{col}{r}"))
        pub.append(v)
        mix.append(g[0] if g else v)
        if g:
            hits.append(g)
        r += 1
    return np.array(pub), np.array(mix), hits


def sem(v):
    return v.std(ddof=1) / np.sqrt(len(v))


def tukey(v):
    q1, med, q3 = np.percentile(v, [25, 50, 75])
    lo, hi = q1 - 1.5 * (q3 - q1), q3 + 1.5 * (q3 - q1)
    return q1, med, q3, v[v >= lo].min(), v[v <= hi].max()


def label(hits, info):
    rec = info[hits[0][2]]
    pos = [h[3] for h in hits]
    k = float(rec["k"] or 1)
    form = f"{float(rec['m']):g} + {float(rec['s']):g} z" + (f", × {k:g}" if k != 1 else "")
    return f"draws {min(pos)}–{max(pos)}\n{form}"


def figure_image(fig):
    doc = fitz.open(fig["pdf"])
    xref = doc[fig["page"] - 1].get_images()[0][0]
    pix = fitz.Pixmap(doc, xref)
    if pix.n - pix.alpha != 3:
        pix = fitz.Pixmap(fitz.csRGB, pix)
    img = np.frombuffer(pix.samples, np.uint8).reshape(pix.height, pix.width, pix.n)[:, :, :3]
    x0, y0, x1, y1 = fig["crop"]
    return img[y0:y1, x0:x1]


def draw(fig, cells, gen, info):
    img = figure_image(fig)
    x0, y0, x1, y1 = fig["crop"]
    w, h = x1 - x0, y1 - y0
    stacked = w / h > 1.3
    px = 1400 / (w if stacked else 2 * w)          # output pixels per image pixel
    iw, ih = w * px / 100, h * px / 100            # one panel, inches at 100 dpi
    top, leg = 0.35, 0.75                          # title row and legend band, inches
    if stacked:
        W, H = iw, 2 * (ih + top) + leg
        boxes = [(0, (leg + ih + top) / H, 1, ih / H), (0, leg / H, 1, ih / H)]
    else:
        W, H = 2 * iw, ih + top + leg
        boxes = [(0, leg / H, 0.5, ih / H), (0.5, leg / H, 0.5, ih / H)]
    f = plt.figure(figsize=(W, H), dpi=100)
    axs = [f.add_axes(b) for b in boxes]
    n_rep = n_all = 0
    worst = 0.0
    ring = 0.022 * min(w, h) if not stacked else 0.012 * w
    tick = ring * 1.4
    for a in axs:
        a.imshow(img, extent=(x0, x1, y1, y0), interpolation="lanczos")
        a.set_xlim(x0, x1)
        a.set_ylim(y1, y0)
        a.axis("off")
    ax = axs[1]
    for p in fig["panels"]:
        (pa, va), (pb, vb) = p["y"]
        to_px = lambda v: pa + (np.asarray(v, float) - va) * (pb - pa) / (vb - va)  # noqa: E731
        cols = [column(cells, gen, s, c, r0) for _, s, c, r0 in p["groups"]]
        ref_pub = cols[p["rel"]][0].mean() / 100 if p["rel"] is not None else 1.0
        ref_mix = cols[p["rel"]][1].mean() / 100 if p["rel"] is not None else 1.0
        xs = [g[0] for g in p["groups"]]
        half = 0.28 * (xs[1] - xs[0]) if len(xs) > 1 else 20
        for (x, *_), (pub, mix, hits) in zip(p["groups"], cols):
            pub_s, mix_s = pub / ref_pub, mix / ref_mix
            n_all += len(pub)
            ringcol = "red" if hits else "0.45"
            ax.add_patch(plt.Circle((x, to_px(pub_s.mean())), ring, fill=False, ec=ringcol, lw=1.6, zorder=5))
            if not hits:
                continue
            n_rep += len(hits)
            worst = max(worst, max(abs(h[1]) for h in hits))
            ym = to_px(mix_s.mean())
            ax.plot([x - tick, x + tick], [ym, ym], color="black", lw=1.3, zorder=6)
            ax.plot([x, x], [ym - tick, ym + tick], color="black", lw=1.3, zorder=6)
            if p["kind"] == "bar":
                e = sem(mix_s)
                for yy in (to_px(mix_s.mean() - e), to_px(mix_s.mean() + e)):
                    ax.plot([x - half * 0.45, x + half * 0.45], [yy, yy], color="black", lw=1.2, zorder=6)
                ly = to_px(0) - 0.04 * h
                ax.text(x, ly, label(hits, info), ha="center", va="bottom", fontsize=7.5, zorder=7,
                        bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.8))
            else:
                st = tukey(mix_s)
                for q in st:
                    ax.plot([x - half, x + half], [to_px(q)] * 2, color="black", lw=1.0, ls=(0, (3, 2)), zorder=6)
                # one rotated line beside the box, between the lower whisker and the median
                ax.text(x + half * 1.15, (to_px(st[1]) + to_px(st[3])) / 2, label(hits, info).replace("\n", ": "),
                        rotation=90, ha="left", va="center", fontsize=7, zorder=7,
                        bbox=dict(boxstyle="round,pad=0.1", fc="white", ec="none", alpha=0.75))
    axs[0].set_title(f"{fig['title']} as published", fontsize=11)
    ax.set_title(f"{fig['title']}: {n_rep} of {n_all} values reproduced by {GEN}", fontsize=11)
    hand = [plt.Line2D([], [], ls="", marker="o", mfc="none", mec="red", ms=8, label="mean of the published column"),
            plt.Line2D([], [], ls="", marker="+", color="black", ms=9, mew=1.5,
                       label="mean with generated values (caps: ± SEM; dashes: box quartiles, median, whiskers)"),
            plt.Line2D([], [], ls="", marker="o", mfc="none", mec="0.45", ms=8, label="column's data not matched to an RNG-generated output")]
    f.legend(handles=hand, loc="lower center", ncol=1, fontsize=8.5, frameon=False, borderaxespad=0.2,
             title=f"largest |published − generated| in this figure: {worst:.2g}", title_fontsize=8.5)
    OUT.mkdir(exist_ok=True)
    out = OUT / f"figure_{fig['name']}_overlay.png"
    f.savefig(out, dpi=100)
    plt.close(f)
    print(f"{out.relative_to(HERE)}: {n_rep} of {n_all} values reproduced, max |diff| {worst:.2g}")


def main():
    cells, gen, info = load()
    for fig in FIGURES:
        draw(fig, cells, gen, info)


if __name__ == "__main__":
    main()
