"""Draw the graphical abstract from the published tables.

Inputs: Supplemental Tables S3, S6, S9 and S13, Mousa et al. (2025) Supplementary Table 10 (panel 4 admixture
strip) and data/naturalearth_region.json (country outlines for the UAE outline and the panel 5 map).
Output: outputs/figures/Graphical_abstract.png, .pdf and .tif (1200 x 1200 px, 300 dpi, LZW-compressed TIFF).

Usage:  python scripts/04_graphical_abstract.py
"""
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.colors import to_rgb  # noqa: E402
from matplotlib.patches import Circle, FancyArrowPatch, FancyBboxPatch, Polygon, Rectangle, Wedge  # noqa: E402
from PIL import Image  # noqa: E402  (installed with matplotlib)

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
import lp_common as L  # noqa: E402

plt.rcParams.update({"font.family": "DejaVu Sans", "axes.unicode_minus": False})
A1, EU, INK, MUT, BG, GR, MILK = "#4E79A7", "#F28E2B", "#222222", "#666666", "#f4f6f9", "#9aa7b8", "#fdfbf3"
GG = ["#4E79A7", "#F28E2B", "#76B7B2", "#E15759", "#59A14F"]  # component colours, as in Figure 4
MAP_JSON = os.path.join(L.DATA, "naturalearth_region.json")


# ---------------------------------------------------------------- numbers from the tables
def numbers():
    s3 = L.supp("S3").set_index("Allele (LCT-strand legacy name)")
    af = s3["AF"].astype(float)
    tier1 = s3[s3["Evidence tier"] == "Tier 1"].index
    other = af[[k for k in tier1 if k not in ("LCT-13915T>G", "LCT-13910C>T")]]
    s6 = L.s6_sets()
    ov = s6[s6.Group == "Overall"]
    carriers = ov[ov.set.apply(lambda s: bool(s & set(L.TIER1)))].Count.sum()
    gc = L.group_counts()
    grp_af = {k: gc.loc[k].values / (2 * L.GN) for k in ("LCT-13915T>G", "LCT-13910C>T")}
    # panel 5: -13915G in the region (Table S13). A row with several samples is shown as the range of their AFs.
    s13 = L.supp("S13")
    s13["AF_G"] = s13["AF_G"].astype(float)
    pick = {
        "Dhofar (Oman)": (s13.Country == "Oman") & s13.Population.str.startswith("Dhofari"),
        "Yemen": s13.Country == "Yemen",
        "Saudi Bedouin": (s13.Country == "Saudi Arabia") & (s13.Population == "Bedouin"),
        "Jordan": s13.Country == "Jordan",
        "Kuwait": s13.Country == "Kuwait",
        "Levant": s13.Country.isin(["Palestine", "Syria", "Lebanon"]),
    }
    reg = {k: (s13.loc[m, "AF_G"].min(), s13.loc[m, "AF_G"].max()) for k, m in pick.items()}
    reg["UAE"] = (af["LCT-13915T>G"], af["LCT-13915T>G"])
    return dict(G=af["LCT-13915T>G"], T=af["LCT-13910C>T"], other_max=other.max(), carriers=carriers / L.N,
                grp_G=grp_af["LCT-13915T>G"], grp_T=grp_af["LCT-13910C>T"], reg=reg)


def pct(x, d=0):
    return f"{100 * x:.{d}f}%"


# ---------------------------------------------------------------- drawing helpers
def main():
    nb = numbers()
    countries = json.load(open(MAP_JSON))["countries"]
    fig = plt.figure(figsize=(6, 6), dpi=200)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 100)
    ax.axis("off")
    ax.text(50, 96.5, f"Lactase-persistence-associated alleles in {L.N:,} Emirati genomes", ha="center", va="center",
            fontsize=10.5, fontweight="bold", color=INK)

    def box(x, y, w, h, title):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=2", fc=BG, ec="#c9d1dc", lw=0.8))
        ax.text(x + 2.5, y + h - 3.6, title, fontsize=8.3, fontweight="bold", color=INK, va="center")

    def person(x, y, s, c):
        ax.add_patch(Circle((x, y + 1.15 * s), 0.45 * s, fc=c, ec="none"))
        ax.add_patch(Wedge((x, y), 0.8 * s, 0, 180, fc=c, ec="none"))

    def helix(x0, y0, h, w, n=2.2):
        t = np.linspace(0, 1, 200)
        y = y0 + t * h
        a = np.sin(2 * np.pi * n * t) * w / 2
        for k in range(0, 200, 12):
            ax.plot([x0 + a[k], x0 - a[k]], [y[k], y[k]], color="#b8c2cf", lw=0.8)
        ax.plot(x0 + a, y, color=A1, lw=1.6)
        ax.plot(x0 - a, y, color=EU, lw=1.6)

    def glass(gx, gy, s=1.0):
        ax.add_patch(Polygon([(gx - 2.2 * s, gy + 7 * s), (gx + 2.2 * s, gy + 7 * s), (gx + 1.6 * s, gy), (gx - 1.6 * s, gy)],
                             fc="white", ec="#8a97a8", lw=0.9))
        ax.add_patch(Polygon([(gx - 2.0 * s, gy + 5 * s), (gx + 2.0 * s, gy + 5 * s), (gx + 1.6 * s, gy + 0.1 * s),
                              (gx - 1.6 * s, gy + 0.1 * s)], fc=MILK, ec="none"))
        ax.plot([gx - 2.0 * s, gx + 2.0 * s], [gy + 5 * s, gy + 5 * s], color="#c9c3a8", lw=0.6)

    def hexagon(x, y, r, c, lab):
        t = np.linspace(0, 2 * np.pi, 7) + np.pi / 6
        ax.add_patch(Polygon(np.c_[x + r * np.cos(t), y + r * np.sin(t)], fc="white", ec=c, lw=1.2))
        ax.text(x, y, lab, ha="center", va="center", fontsize=5.2, color=c, fontweight="bold")

    # ---- banner: milk, lactose, lactase
    ax.add_patch(FancyBboxPatch((4, 84.5), 92, 8.5, boxstyle="round,pad=0,rounding_size=2", fc="#fbf8ee", ec="#e6dfc4", lw=0.8))
    glass(9, 85.6, 0.85)
    ax.text(14, 90.4, "Milk", fontsize=6.8, color=INK, fontweight="bold", va="center")
    ax.text(14, 87.4, "lactose", fontsize=6.2, color=MUT, va="center")
    hexagon(26, 89, 1.9, "#8a7a3d", "Gal")
    hexagon(29.6, 89, 1.9, "#8a7a3d", "Glc")
    ax.add_patch(FancyArrowPatch((32.5, 89), (44.5, 89), arrowstyle="-|>", mutation_scale=9, color="#8a7a3d", lw=1.1))
    ax.text(38.5, 90.9, "lactase", ha="center", fontsize=6.4, color="#8a7a3d", fontweight="bold")
    ax.text(38.5, 86.6, "(LCT gene)", ha="center", fontsize=5.6, color=MUT, fontstyle="italic")
    hexagon(47.5, 89, 1.9, "#8a7a3d", "Gal")
    ax.text(50.5, 89, "+", ha="center", va="center", fontsize=7, color=MUT)
    hexagon(53.5, 89, 1.9, "#8a7a3d", "Glc")
    ax.text(76, 90.6, "Lactase persistence: lactase stays active", ha="center", fontsize=6.2, color=INK, va="center")
    ax.text(76, 87.6, "in adults; associated with MCM6 enhancer alleles", ha="center", fontsize=6.2, color=INK, va="center")

    # ---- 1 cohort
    box(4, 57.5, 28, 24.5, "1  Cohort")
    uae = [np.array(p) for p in countries["United Arab Emirates"]]
    allp = np.vstack(uae)
    minx, miny = allp.min(axis=0)
    sc = 14 / (allp[:, 0].max() - minx)
    for p in uae:
        ax.add_patch(Polygon(np.c_[6 + (p[:, 0] - minx) * sc, 63.5 + (p[:, 1] - miny) * sc], fc="#e3e8ef", ec="#8a97a8", lw=0.8))
    for (px, py) in [(10.5, 66.5), (14.5, 66.5), (12.5, 70.6), (16.5, 70.6)]:
        person(px, py, 1.1, GR)
    helix(26.5, 62.5, 13, 4)
    ax.text(18, 58.6, f"{L.N:,} whole genomes\nEmirati Genome Program", ha="center", fontsize=6.4, color=MUT, va="bottom")
    ax.add_patch(FancyArrowPatch((33, 70), (37, 70), arrowstyle="-|>", mutation_scale=10, color="#888888"))

    # ---- 2 locus and the two haplotypes
    box(38, 57.5, 58, 24.5, "2  Known LP-associated variants examined")
    x0, x1 = 135787850, 135876443
    X = lambda p: 42 + 50 * (p - x0) / (x1 - x0)  # noqa: E731
    ax.plot([42, 92], [73.5, 73.5], color="#999999", lw=0.6)
    ax.add_patch(Rectangle((X(135787850), 72.6), X(135837184) - X(135787850), 1.8, fc=INK, ec="none"))  # LCT
    ax.add_patch(Rectangle((X(135839626), 72.6), X(135876443) - X(135839626), 1.8, fc=INK, ec="none"))  # MCM6
    ax.text((X(135787850) + X(135837184)) / 2, 75.6, "LCT (lactase)", ha="center", fontsize=6.8, fontstyle="italic", color=INK)
    ax.text(X(135868000), 75.6, "MCM6", ha="center", fontsize=6.8, fontstyle="italic", color=INK)
    for p in [135840873, 135859184]:  # -3712, -22018
        ax.plot([X(p), X(p)], [72.2, 70.6], color="#3b4a5e", lw=1.0)
    ax.add_patch(Rectangle((X(135851073) - 0.5, 70.6), 1.0, 1.6, fc="#3b4a5e", ec="none"))  # intron-13 enhancer
    ax.text(X(135840873) - 0.6, 71, "-3712", ha="right", va="center", fontsize=5.2, color=MUT)
    ax.text(X(135851076), 70.1, "7 in enhancer", ha="center", fontsize=5.2, color=MUT, va="top")
    ax.text(X(135859184) + 0.6, 71, "-22018", ha="left", va="center", fontsize=5.2, color=MUT)

    def hap(y, col, label, alle, freq):
        ax.add_patch(FancyBboxPatch((42, y - 1.7), 50, 3.4, boxstyle="round,pad=0,rounding_size=1.4", fc="white", ec=col, lw=1.3))
        ax.text(43.5, y, label, fontsize=6.3, color=col, fontweight="bold", va="center")
        ax.text(68, y, alle, fontsize=6.3, color=INK, va="center", ha="center")
        ax.text(90.5, y, freq, fontsize=6.7, color=col, fontweight="bold", va="center", ha="right")
    hap(66.0, A1, "Arabian haplotype", "-13915G / -3712C", "AF " + pct(nb["G"], 1))
    hap(62.2, EU, "Eurasian haplotype", "-13910T / -22018A", "AF " + pct(nb["T"], 1))
    lim = np.ceil(nb["other_max"] * 1000) / 1000  # rounded up to 0.1%
    ax.text(67, 58.6, f"AF, allele frequency of -13915G / -13910T; other functional alleles each <{100 * lim:.1f}%",
            ha="center", fontsize=5.6, color=MUT)

    # ---- 3 carriers
    box(4, 28.5, 28, 26.5, "3  Carriers")
    c = nb["carriers"]
    ax.add_patch(Wedge((18, 41), 7, 90 - 360 * round(c, 2), 90, fc=A1, ec="white"))
    ax.add_patch(Wedge((18, 41), 7, 90, 90 - 360 * round(c, 2) + 360, fc="#d9dee6", ec="white"))
    ax.text(18, 41, pct(c), ha="center", va="center", fontsize=9.5, fontweight="bold", color="black",
            bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.85))
    ax.text(18, 29.9, "carry ≥1 of 5 functionally\nsupported alleles", ha="center", fontsize=5.8, color=MUT, va="bottom")

    # ---- 4 ancestry: per-participant strip (as Figure 4A) and AF in the two largest groups
    box(36, 28.5, 60, 26.5, "4  Five ancestry groups (ADMIXTURE)")
    comp = L.GPROXY
    ad = L.admixture().copy()
    ad["g"] = ad["main"].map({k: i for i, k in enumerate(comp)})
    ad = ad.sort_values(["g", "max"], ascending=[True, False]).reset_index(drop=True)
    CC = [to_rgb(k) for k in GG]
    H, W = 60, 900
    idx = np.linspace(0, len(ad) - 1, W).astype(int)
    img = np.ones((H, W, 3))
    for j, i in enumerate(idx):
        r = ad.iloc[i]
        own = int(r.g)
        y = 0
        for k in [comp[own]] + [k for k in comp if k != comp[own]]:
            h = int(round(r[k] * H))
            img[H - y - h:H - y, j] = CC[comp.index(k)]
            y += h
    ax.imshow(img, extent=(40, 92, 42.6, 48.4), aspect="auto", zorder=3, interpolation="nearest")
    edges = np.r_[0, ad.groupby("g").size().cumsum().values] / len(ad)
    for k in range(5):
        a, b = 40 + 52 * edges[k], 40 + 52 * edges[k + 1]
        xl = {0: (a + b) / 2, 1: (a + b) / 2, 2: (a + b) / 2 - 0.6, 3: (a + b) / 2 + 0.5}.get(k)
        if k < 4:
            ax.text(xl, 41.4, L.GLABEL[k], ha="center", va="center", fontsize=4.8 if k < 2 else 4.4, color=INK)
        if k > 0:
            ax.plot([a, a], [42.6, 48.4], color="white", lw=0.8, zorder=4)
    ax.text(92.4, 45.5, "East\nAsian", fontsize=4.2, color=INK, va="center")
    w, s4 = 3.2, 0.24
    for k in range(2):  # Arabian I and Eurasian
        a, b = 100 * nb["grp_G"][k], 100 * nb["grp_T"][k]
        x = 46 + k * 14
        ax.add_patch(Rectangle((x, 31.8), w, a * s4, fc=A1, ec="none"))
        ax.add_patch(Rectangle((x + w + 0.6, 31.8), w, b * s4, fc=EU, ec="none"))
        ax.text(x + w + 0.3, 30.5, L.GLABEL[k], ha="center", va="center", fontsize=5.4, color=INK)
        ax.text(x + w / 2, 31.8 + a * s4 + 0.4, f"{a:.0f}%", ha="center", fontsize=5, color=A1, fontweight="bold")
        ax.text(x + 1.5 * w + 0.6, 31.8 + b * s4 + 0.4, f"{b:.0f}%", ha="center", fontsize=5, color=EU, fontweight="bold")
    ax.plot([44, 70], [31.8, 31.8], color="#999999", lw=0.6)
    ax.add_patch(Rectangle((73, 36.6), 2, 1.4, fc=A1))
    ax.text(76, 37.3, "-13915G", fontsize=5.4, va="center")
    ax.add_patch(Rectangle((73, 33.9), 2, 1.4, fc=EU))
    ax.text(76, 34.6, "-13910T", fontsize=5.4, va="center")
    ax.text(87.5, 35.9, "allele frequency\nby ancestry group", ha="center", va="center", fontsize=5, color=MUT)

    # ---- 5 map and ranked bars (Table S13)
    box(4, 4, 92, 22.5, "5  -13915G (rs41380347) across the region")
    cmap = plt.get_cmap("Blues")
    col = lambda f: cmap(0.3 + 0.7 * min(f, 0.75) / 0.75)  # noqa: E731
    # name, approximate map position (longitude, latitude)
    pops = [("Dhofar (Oman)", 54.0, 17.3), ("Yemen", 44.5, 15.8), ("Saudi Bedouin", 45.0, 24.5), ("Jordan", 36.6, 31.3),
            ("Kuwait", 47.8, 29.3), ("UAE", 54.3, 24.0), ("Levant", 36.8, 34.3)]
    mx = fig.add_axes([0.085, 0.045, 0.25, 0.162])
    mx.set_xlim(33, 60.5)
    mx.set_ylim(12, 37.5)
    mx.axis("off")
    for name, polys in countries.items():
        for p in polys:
            mx.add_patch(Polygon(p, fc="#c3ccd8" if name == "United Arab Emirates" else "#e3e8ef", ec="white", lw=0.5))
    mx.set_aspect(1 / np.cos(np.radians(25)))
    bx, bw, y = 50, 36, 21
    for i, (n, lo, la) in enumerate(pops):
        a, b = nb["reg"][n]
        f = (a + b) / 2
        u = n == "UAE"
        mx.scatter(lo, la, s=55 if u else 34, color=col(f), edgecolors=INK if u else "white", linewidths=1.1 if u else 0.6, zorder=3)
        mx.text(lo + 0.9, la + 0.6, str(i + 1), fontsize=5, color=INK, zorder=4, fontweight="bold")
        yy = y - i * 2.25
        ax.text(bx - 1, yy, f"{i + 1}  {n}", ha="right", va="center", fontsize=5.9, color=INK, fontweight="bold" if u else None)
        ax.add_patch(Rectangle((bx, yy - 0.75), bw, 1.5, fc="#e9edf2", ec="none"))
        if b > a:
            ax.add_patch(Rectangle((bx + bw * a, yy - 0.75), bw * (b - a), 1.5, fc=col(f), ec="none", alpha=0.55))
            txt = f"{100 * a:.0f}-{100 * b:.0f}%"
        else:
            ax.add_patch(Rectangle((bx, yy - 0.75), bw * a, 1.5, fc=col(f), ec=INK if u else "none", lw=0.8))
            txt = pct(a)
        ax.text(bx + bw + 1, yy, txt, va="center", fontsize=5.9, color=INK, fontweight="bold" if u else None)
    ax.text(50, 1.6, "Genotype frequencies only; lactase-persistence phenotype not measured", ha="center", fontsize=6,
            color=MUT, style="italic")

    L.ensure_dirs()
    base = os.path.join(L.OUT_FIGS, "Graphical_abstract")
    fig.savefig(base + ".png", dpi=200, facecolor="white")  # 6 in x 200 dpi = 1200 px
    fig.savefig(base + ".pdf", facecolor="white")
    Image.open(base + ".png").convert("RGB").save(base + ".tif", dpi=(300, 300), compression="tiff_lzw")
    print("Graphical abstract written to", base + ".png/.pdf/.tif")


if __name__ == "__main__":
    main()
