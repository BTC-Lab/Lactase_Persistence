"""Draw Figures 1, 2, 4, 5 and S1, S3, S4 from the published tables.

Run scripts/01_derived_tables.py first: Figures 2D, 4C, 5 and S1 use its outputs.
Figure 3 and Figure S2 are Haploview LD plots produced from individual-level genotypes inside the
Emirati Genome Program environment; they cannot be redrawn from aggregate tables and are not produced here.

Usage:  python scripts/02_figures.py            (all figures)
        python scripts/02_figures.py 1 4 S3     (selected figures)
"""
import os
import re
import sys
from collections import Counter

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch, Rectangle  # noqa: E402

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
import lp_common as L  # noqa: E402

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.unicode_minus": False, "savefig.dpi": 300})
TAB = plt.get_cmap("tab10").colors
GG = ["#4E79A7", "#F28E2B", "#76B7B2", "#E15759", "#59A14F"]
DB, LG = "#2f5597", "#d5dbe8"
GN = list(L.GN)
GORD = L.GLABEL


def derived(name):
    p = os.path.join(L.OUT_TABLES, name)
    if not os.path.exists(p):
        raise SystemExit(f"{p} not found: run scripts/01_derived_tables.py first")
    return pd.read_csv(p)


def bw(ax):  # ggplot theme_bw look
    ax.set_facecolor("white")
    ax.grid(True, color="#ebebeb", lw=0.6)
    ax.set_axisbelow(True)
    for s in ax.spines.values():
        s.set_color("#333333")
        s.set_linewidth(0.6)


def save(fig, name):
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(L.OUT_FIGS, f"{name}.{ext}"), bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("  ", name)


def lab(ax, t, x=-0.08, y=1.04):
    ax.text(x, y, t, transform=ax.transAxes, fontsize=12, fontweight="bold", va="bottom")


def pretty(v):  # 'LCT-13910C>T' -> 'LCT-13910 C>T'
    m = re.match(r"(LCT-\d+)([ACGT]>[ACGT])", v)
    return f"{m.group(1)} {m.group(2)}"


def draw_span(a, b, w=250):  # exons drawn at least 250 bp wide so they are visible
    c = (a + b) / 2
    w = max(b - a, w)
    return c - w / 2, c + w / 2


# ====================================================================== Figure 1
def figure1():
    ENS = L.exons()
    s3 = L.supp("S3")
    fig, ax = plt.subplots(figsize=(10, 6.2))
    ax.axis("off")
    ax.set_xlim(135784000, 135879500)
    ax.set_ylim(-7.2, 5.6)
    ax.text(135784500, 5.3, "Allele classes:", fontsize=9, fontweight="bold", va="center")
    C = {"func": "#1f77b4", "comp": "#2ca02c", "link": "#ff7f0e", "none": "#7f7f7f"}
    for i, (k, t) in enumerate([("func", "Functionally supported enhancer allele"),
                                ("comp", "Partner of LCT-13915 T>G in the Arabian compound allele (MCM6 exon 17)"),
                                ("link", "Marker linked to LCT-13910 C>T (no established independent function)"),
                                ("none", "Reported, no established association")]):
        y = 4.85 - 0.45 * i
        ax.plot([135785000, 135787500], [y, y], color=C[k], lw=3)
        ax.text(135788500, y, t, va="center", fontsize=8.5)
    GY = 0.0
    for g in ("LCT", "MCM6"):
        e = ENS[g]
        ax.plot([min(a for a, b in e), max(b for a, b in e)], [GY, GY], color="black", lw=1.2)
        for a, b in e:
            x0, x1 = draw_span(a, b)
            ax.add_patch(Rectangle((x0, GY - 0.28), x1 - x0, 0.56, color="black", lw=0))
    M = ENS["MCM6"]  # rank order, minus strand

    def intron(k):  # intron k lies between exon k (higher coordinates) and exon k+1
        return draw_span(*M[k])[1], draw_span(*M[k - 1])[0]
    REG = [(*draw_span(*M[16]), "exon 17"), (*intron(13), "intron 13"), (*intron(9), "intron 9")]
    ax.text(135812500, 0.55, "LCT", ha="center", fontsize=11, fontstyle="italic")
    ax.text(135868000, 0.55, "MCM6", ha="center", fontsize=11, fontstyle="italic")
    ax.annotate("", xy=(L.LCT_REF, 0.33), xytext=(L.LCT_REF, 1.15), arrowprops=dict(arrowstyle="->", color="black", lw=1.2))
    ax.text(L.LCT_REF, 1.2, f"chr2:{L.LCT_REF:,}\n(reference position)", ha="center", va="bottom", fontsize=8)
    for a, b, t in REG:
        ax.add_patch(Rectangle((a, -0.75), b - a, 0.3, color="#9ecae1", lw=0, zorder=2))
        ax.text((a + b) / 2, -1.05, f"MCM6\n{t}", ha="center", va="top", fontsize=8, zorder=5,
                bbox=dict(facecolor="white", edgecolor="none", pad=1.5))
    # the nine reported LP positions (Table 1), one row per position, from the most distal to the most proximal
    tier = dict(zip(s3["Allele (LCT-strand legacy name)"], s3["Evidence tier"]))
    cls = {"Tier 1": "func", "Tier 3": "none"}
    pos = {}
    for k, nm in zip(s3.iloc[:, 0], s3["Allele (LCT-strand legacy name)"]):
        pos.setdefault(int(k.split("_")[1]), nm)  # first allele at each position (-13915G, -14010C)
    V = []
    for p, nm in sorted(pos.items(), key=lambda kv: -kv[0]):
        k = cls.get(tier[nm], "comp" if nm.startswith("LCT-3712") else "link")
        V.append((pretty(nm), f"chr2:{p}", p, k))
    for i, (n, c, p, k) in enumerate(V):
        y = -2.2 - 0.5 * i
        ax.plot([p, p], [-0.45, y], color=C[k], lw=0.6, alpha=0.35, zorder=1)
        ax.plot(p, y, "o", ms=5, color=C[k])
        ax.text(p + 700, y, f"{n} ({c})", va="center", fontsize=8.3, color=C[k] if k != "none" else "#555555")
    ax.plot([135785000, 135795000], [-6.9, -6.9], color="black", lw=1)
    ax.text(135790000, -7.05, "10 kb", ha="center", va="top", fontsize=8)
    ax.text(135879000, -7.05, "GRCh38; LCT and MCM6 are on the minus strand", ha="right", va="top", fontsize=8, color="#555555")
    save(fig, "Figure1_locus_map")


# ====================================================================== UpSet-style panel (Figure 2C, Figure S3)
def upset(fig, sub, o, top_ylim=None, xmin_cols=None, rows_largest_bottom=True, carriers_xlim=None):
    o = o.sort_values("Count", ascending=False, kind="stable").reset_index(drop=True)
    ss = Counter()
    for Ls, n in zip(o.names, o.Count):
        ss.update({x: n for x in Ls})
    rows = [k for k, _ in sorted(ss.items(), key=lambda kv: -kv[1])]  # index 0 = largest -> bottom
    R = {k: i for i, k in enumerate(rows)}
    nr, nc = len(rows), len(o)
    axT, axM = fig.add_subplot(sub[0, 2]), fig.add_subplot(sub[1, 2])
    axS, axL = fig.add_subplot(sub[1, 0]), fig.add_subplot(sub[1, 1])
    axL.axis("off")
    xs = np.arange(nc)
    xl = (-0.6, max(nc, xmin_cols or 0) - 0.4)
    axT.bar(xs, o.Count, width=0.55, color=DB)
    top = o.Count.max()
    for x, v in zip(xs, o.Count):
        axT.text(x, v + (150 if top_ylim else top * 0.015), str(v), ha="center", va="bottom", fontsize=7)
    axT.set_xlim(*xl)
    axT.set_ylim(0, top_ylim or top * 1.15)
    axT.set_ylabel("Intersection size", fontsize=8)
    axT.tick_params(labelsize=7)
    axT.set_xticks([])
    axT.grid(axis="y", color="#e6e6e6", lw=0.6)
    axT.set_axisbelow(True)
    for s in ["top", "right", "bottom"]:
        axT.spines[s].set_visible(False)
    for i in range(nr):
        if i % 2 == 0:
            axM.axhspan(i - 0.5, i + 0.5, color="#f2f4f8", lw=0, zorder=0)
    for x, Ls in zip(xs, o.names):
        ys = [R[k] for k in Ls]
        axM.scatter([x] * nr, range(nr), s=38, color=LG, zorder=2, lw=0)
        if len(ys) > 1:
            axM.plot([x, x], [min(ys), max(ys)], color=DB, lw=1.6, zorder=3)
        axM.scatter([x] * len(ys), ys, s=42, color=DB, zorder=4, lw=0)
    axM.set_xlim(*xl)
    axM.set_ylim(-0.5, nr - 0.5)
    axM.set_xticks([])
    axM.set_yticks([])
    for s in axM.spines.values():
        s.set_visible(False)
    axL.set_ylim(-0.5, nr - 0.5)
    axL.set_xlim(0, 1)
    for i, k in enumerate(rows):
        axL.text(0.5, i, pretty(k), ha="center", va="center", fontsize=7.5)
    sizes = [ss[k] for k in rows]
    smax = max(sizes)
    axS.barh(range(nr), sizes, height=0.55, color=DB)
    axS.set_ylim(-0.5, nr - 0.5)
    axS.set_xlim(*(carriers_xlim or (smax * 1.35, 0)))
    axS.set_yticks([])
    for y, v in enumerate(sizes):
        axS.text(v + (300 if carriers_xlim else smax * 0.03), y, str(v), ha="right", va="center", fontsize=7)
    axS.set_xlabel("Carriers", fontsize=8)
    axS.tick_params(labelsize=7)
    for s in ["top", "left", "right"]:
        axS.spines[s].set_visible(False)
    return axT


# ====================================================================== Figure 2
def figure2():
    s6 = L.s6_sets()
    up = derived("TableS5_upper_recomputed.csv").set_index("Group")
    co = derived("TableS5_lower_recomputed.csv").set_index("Group")
    T3 = L.group_counts()
    fig = plt.figure(figsize=(12, 15))
    gs = fig.add_gridspec(3, 2, height_ratios=[0.8, 1.75, 0.8], hspace=0.18, wspace=0.25)
    # A
    ax = fig.add_subplot(gs[0, 0])
    c = int(up.loc["Overall"].iloc[0])
    n = L.N
    ax.pie([c, n - c], colors=[TAB[0], TAB[1]], startangle=90, counterclock=True, labels=None, radius=1.25)
    ax.text(-0.66, 0.0, f"Carriers of >=1\nfunctional LP allele\n(n={c}), {100 * c / n:.2f}%", ha="center", va="center", fontsize=8)
    ax.text(0.66, 0.0, f"Not carriers\n(n={n - c}), {100 * (n - c) / n:.2f}%", ha="center", va="center", fontsize=8)
    lab(ax, "A)", -0.05)
    # B
    ax = fig.add_subplot(gs[0, 1])
    o = s6[s6.Group == "Overall"].copy()
    o["k"] = o.names.apply(len)
    cnt = o.groupby("k").Count.sum()
    ax.bar(cnt.index, cnt.values, color=TAB[0], width=0.8)
    for x, v in zip(cnt.index, cnt.values):
        ax.text(x, v + 250, f"{v}", ha="center", fontsize=9)
    ax.set_xlabel("Number of alternative alleles at LP positions per individual")
    ax.set_ylabel("Count of individuals")
    ax.set_ylim(0, 26000)
    for s in ["top", "right"]:
        ax.spines[s].set_visible(False)
    lab(ax, "B)", -0.12)
    # C
    sub = gs[1, :].subgridspec(2, 3, width_ratios=[0.11, 0.11, 0.78], height_ratios=[0.42, 0.58], wspace=0.0, hspace=0.03)
    o2 = s6[(s6.Group == "Overall") & (s6.names.apply(len) > 0)].copy()
    axT = upset(fig, sub, o2, top_ylim=15000, carriers_xlim=(17500, 0))
    lab(axT, "C)", -0.17, 0.97)
    # D
    ax = fig.add_subplot(gs[2, :])
    bw(ax)
    g4 = [L.GROUP_NAME[g] for g in L.GCODE[:4]]
    co = co.loc[g4]
    n4 = np.array(GN[:4])
    pA = T3.loc["LCT-13915T>G", ["AC_C1", "AC_C2", "AC_C3", "AC_C4"]].values / (2 * n4)
    pB = T3.loc["LCT-13910C>T", ["AC_C1", "AC_C2", "AC_C3", "AC_C4"]].values / (2 * n4)
    ind = co["Expected if independent"].values
    trans = co["N"].values * 2 * pA * pB
    obs = co["Co-carriers observed"].values
    x = np.arange(4)
    w = 0.27
    ax.bar(x - w, ind, w, color="#bdbdbd", label="Expected if carrier status were independent")
    ax.bar(x, trans, w, color=GG[2], label="Expected if the two alleles are never on the same haplotype")
    ax.bar(x + w, obs, w, color=GG[0], label="Observed carriers of both LCT-13915 T>G and LCT-13910 C>T")
    for xx, v in zip(x + w, obs):
        ax.text(xx, v + 10, str(v), ha="center", fontsize=8.5)
    for xx, v in zip(x - w, ind):
        ax.text(xx, v + 10, f"{v:.0f}", ha="center", fontsize=8.5)
    for xx, v in zip(x, trans):
        ax.text(xx, v + 10, f"{v:.0f}", ha="center", fontsize=8.5)
    ax.set_xticks(x)
    ax.set_xticklabels([f"{g}\n(n={n:,})" for g, n in zip(GORD[:4], GN[:4])])
    ax.set_ylabel("Count of individuals")
    ax.set_ylim(0, 750)
    ax.legend(frameon=False, fontsize=8.5, loc="upper right")
    lab(ax, "D)", -0.06)
    save(fig, "Figure2_carriers")


# ====================================================================== Figure 4
def figure4():
    t = L.admixture().copy()
    T3 = L.group_counts()
    dec = derived("TableS11_lower_recomputed.csv")
    comp = L.GPROXY
    cl = dict(zip(comp, GORD))
    CC = dict(zip(comp, GG))
    fig = plt.figure(figsize=(12, 9))
    gs = fig.add_gridspec(2, 2, height_ratios=[0.8, 1], hspace=0.45, wspace=0.25)
    # A: per-participant proportions, grouped by largest component, own component at the bottom
    ax = fig.add_subplot(gs[0, :])
    t["g"] = t["main"].map({c: i for i, c in enumerate(comp)})
    t = t.sort_values(["g", "max"], ascending=[True, False]).reset_index(drop=True)
    for gi, mc in enumerate(comp):
        sl = t[t.g == gi]
        xx = sl.index.values
        bottom = np.zeros(len(sl))
        for c in [mc] + [c for c in comp if c != mc]:
            ax.bar(xx, sl[c].values, bottom=bottom, width=1.0, color=CC[c], lw=0)
            bottom += sl[c].values
    edges = t.groupby("g").size().cumsum().values
    st = 0
    for gi, e in enumerate(edges):
        if gi < 4:
            ax.text((st + e) / 2, 1.02, f"{GORD[gi]}\n(n={e - st:,})", ha="center", va="bottom", fontsize=8.5)
        ax.axvline(e, color="black", lw=0.6)
        st = e
    ax.set_xlim(0, len(t))
    ax.set_ylim(0, 1)
    ax.set_xticks([])
    ax.set_ylabel("Ancestry proportion")
    ax.set_xlabel(f"Individuals (n = {L.N:,}), grouped by largest component")
    ax.legend(handles=[Patch(color=CC[c], label=cl[c]) for c in comp], ncol=5, frameon=False, fontsize=8,
              loc="upper center", bbox_to_anchor=(0.5, -0.08))
    lab(ax, "A)", -0.05, 1.1)
    # B: allele frequency by main component
    ax = fig.add_subplot(gs[1, 0])
    bw(ax)
    w = 0.2
    for ai, k in enumerate(["LCT-3712T>C", "LCT-13915T>G", "LCT-13910C>T", "LCT-22018G>A"]):
        for gi, g in enumerate(L.GCODE):
            p = T3.loc[k, f"AC_{g}"] / (2 * GN[gi])
            ax.bar(gi + (ai - 1.5) * w, p, w, color=GG[ai], label=k if gi == 0 else None)
    ax.set_xticks(range(5))
    ax.set_xticklabels(GORD, fontsize=8.5)
    ax.set_ylabel("Allele frequency")
    ax.set_xlabel("Main ancestry component")
    ax.legend(title="Variant", fontsize=8, title_fontsize=8.5, frameon=False)
    lab(ax, "B)", -0.12)
    # C: component-level deconvolution (Table S11, lower block)
    ax = fig.add_subplot(gs[1, 1])
    bw(ax)
    for ai, (a, l) in enumerate([("-13915G", "LCT-13915T>G"), ("-13910T", "LCT-13910C>T"), ("-14010C", "LCT-14010G>C")]):
        est = dec[dec.allele == a].estimate.values
        for ci, c in enumerate(comp):
            ax.bar(ai + (ci - 2) * 0.16, est[ci], 0.16, color=CC[c], label=cl[c] if ai == 0 else None)
    ax.set_xticks(range(3))
    ax.set_xticklabels(["LCT-13915T>G", "LCT-13910C>T", "LCT-14010G>C"], fontsize=8.5)
    ax.set_ylabel("Estimated allele frequency on ancestry background")
    ax.legend(title="Ancestry background", fontsize=8, title_fontsize=8.5, frameon=False)
    lab(ax, "C)", -0.12)
    save(fig, "Figure4_ancestry")


# ====================================================================== Figure 5
def figure5():
    T3 = L.group_counts()
    s3 = L.supp("S3").set_index("Allele (LCT-strand legacy name)")
    r = derived("TableS13_recomputed.csv")
    keep = ["Saudi Arabia", "Yemen", "Oman", "Kuwait", "Jordan", "Iran", "Syria", "Palestine", "Lebanon", "Turkey", "Sudan"]
    r = r[r.Country.isin(keep)].copy()  # Greek-Cypriots (Cyprus) not shown
    reg = {"Sudan": "Africa", "Iran": "Asia", "Turkey": "Middle East"}
    RC = {"Africa": "#00CD00", "Asia": "#FFA500", "Middle East": "#FF0000", "UAE": "#000000"}
    order = {c: i for i, c in enumerate(["Oman", "Yemen", "Saudi Arabia", "Kuwait", "Jordan", "Palestine", "Syria",
                                         "Lebanon", "Turkey", "Iran", "Sudan"])}
    # Al-Abri et al. (2012) give -13910T only as a range (0-1%) for Arab Omanis: drawn as an open square
    r["rng"] = False
    mo = (r.Country == "Oman") & r.Population.str.contains("Arabs")
    r.loc[mo, "AF_T"] = 0.005
    r.loc[mo, "rng"] = True
    r["o"] = r.Country.map(order)
    r = r.sort_values(["o", "AF_G"], ascending=[True, False])
    G, Tt = s3.loc["LCT-13915T>G"], s3.loc["LCT-13910C>T"]
    lo, hi = "AF 95% CI low (Wilson)", "AF 95% CI high (Wilson)"
    u = pd.DataFrame([dict(Country="UAE", Population=f"UAE (this study, n = {L.N:,})", AF_G=G.AF, lo_G=G[lo], hi_G=G[hi],
                           AF_T=Tt.AF, lo_T=Tt[lo], hi_T=Tt[hi])])
    grp = [dict(Country="UAE", Population=f"UAE {g} group (n = {nn:,})",
                AF_G=T3.loc["LCT-13915T>G", f"AC_C{i + 1}"] / (2 * nn),
                AF_T=T3.loc["LCT-13910C>T", f"AC_C{i + 1}"] / (2 * nn), grp=True) for i, (g, nn) in enumerate(zip(GORD, GN))]
    d = pd.concat([u, pd.DataFrame(grp), r], ignore_index=True)

    def _lab(q):
        if q.Country == "UAE":
            return q.Population
        p, tag = q.Population, ""
        if "(Alkaraki 2024)" in p:
            p, tag = p.replace(" (Alkaraki 2024)", ""), " (a)"
        if "(Al-Abri 2012)" in p:
            p, tag = p.replace(" (Al-Abri 2012)", ""), " (b)"
        n = f" (n = {int(q.chromosomes // 2)})" if pd.notna(q.get("chromosomes")) else ""
        return f"{q.Country}: {p}{n}{tag}"
    d["label"] = d.apply(_lab, axis=1)
    d["region"] = d.Country.map(lambda c: "UAE" if c == "UAE" else reg.get(c, "Middle East"))
    d["rng"] = d["rng"].eq(True)
    d["grp"] = d["grp"].eq(True)
    fig, axs = plt.subplots(1, 2, figsize=(11, 9), sharey=True, gridspec_kw=dict(wspace=0.05))
    yy = np.arange(len(d))[::-1]
    for ax, a, ttl in [(axs[0], "G", "LCT-13915 T>G (-13915G allele)"), (axs[1], "T", "LCT-13910 C>T (-13910T allele)")]:
        bw(ax)
        ax.axvline(d.loc[0, f"AF_{a}"], color="black", lw=0.8, ls="--")
        for y0, (_, q) in zip(yy, d.iterrows()):
            if pd.isna(q[f"AF_{a}"]):
                continue
            col = RC[q.region]
            if pd.notna(q.get(f"lo_{a}")):
                ax.plot([q[f"lo_{a}"], q[f"hi_{a}"]], [y0, y0], color=col, lw=1)
            if q.grp:
                ax.plot(q[f"AF_{a}"], y0, "^", ms=6, color="#555555")
                continue
            if a == "T" and q.rng:
                ax.plot(q[f"AF_{a}"], y0, "s", ms=5, mfc="white", mec=col, mew=1.2)
                continue
            ax.plot(q[f"AF_{a}"], y0, "o" if pd.notna(q.get(f"lo_{a}")) else "s", ms=6 if q.region == "UAE" else 5, color=col)
        ax.set_title(ttl, fontsize=10)
        ax.set_xlabel("Allele frequency (95% CI)")
    axs[0].set_yticks(yy)
    axs[0].set_yticklabels(d.label, fontsize=8.5)
    axs[1].legend(handles=[Line2D([], [], marker="o", ls="", color=RC[k], label=k) for k in ["UAE", "Middle East", "Asia", "Africa"]]
                  + [Line2D([], [], marker="^", ls="", color="#555555", label="UAE ancestry group")],
                  title="Region", frameon=False, loc="lower right", fontsize=8.5)
    save(fig, "Figure5_regional")


# ====================================================================== Figure S3
def figureS3():
    s6 = L.s6_sets()
    fig = plt.figure(figsize=(12, 26))
    outer = fig.add_gridspec(5, 1, hspace=0.32, height_ratios=[1.25, 1.1, 1.05, 1.0, 0.75])
    for pi, (g, name, N) in enumerate(zip(L.GCODE, GORD, GN)):
        o = s6[(s6.Group == L.GROUP_NAME[g]) & (s6.names.apply(len) > 0)].copy()
        sub = outer[pi].subgridspec(2, 3, width_ratios=[0.11, 0.11, 0.78], height_ratios=[0.45, 0.55], wspace=0.0, hspace=0.04)
        axT = upset(fig, sub, o, xmin_cols=8)
        axT.text(-0.32, 1.02, f"{'ABCDE'[pi]}) {name} (n = {N:,})", transform=axT.transAxes, fontsize=11,
                 fontweight="bold", va="bottom")
    save(fig, "FigureS3_combinations")


# ====================================================================== Figure S4
def figureS4():
    """Legacy name versus GRCh38 position of rs55660827 (LCT-3712 T>C).
    SEQ is the GRCh38 forward-strand reference sequence chr2:135,840,863-135,840,885 (Ensembl and UCSC);
    positions of the other alleles are taken from Table S16."""
    REF, RED, GR = L.LCT_REF, "#d62728", "#777777"
    SEQ, S0 = "ACTACCAAGTAGGGATCTTCTTC", 135840863
    s16 = L.supp("S16")
    p3712 = int(s16.loc[s16.legacy == "LCT-3712T>C", "GRCh38"].iloc[0])
    d3712 = p3712 - REF
    p22018 = int(s16.loc[s16.legacy == "LCT-22018G>A", "GRCh38"].iloc[0]) - REF
    fig = plt.figure(figsize=(11, 5.4))
    gs = fig.add_gridspec(2, 1, height_ratios=[0.8, 1.25], hspace=0.55)
    a = fig.add_subplot(gs[0])
    a.set_xlim(-500, 23500)
    a.set_ylim(-1.3, 1.6)
    a.axis("off")
    a.plot([0, 23000], [0, 0], color="black", lw=1.2)
    for x in range(0, 23001, 5000):
        a.plot([x, x], [0, -0.12], color="black", lw=0.8)
        a.text(x, -0.3, f"{x:,}", ha="center", va="top", fontsize=8)
    a.text(11500, -0.85, f"Distance upstream of chr2:{REF:,} (LCT reference position), bp", ha="center", fontsize=8.5)
    a.plot(0, 0, marker=7, ms=9, color="black")
    a.text(0, 0.35, "reference\nposition", ha="center", va="bottom", fontsize=8)
    for x, c, t in [(d3712, RED, f"LCT-3712 T>C\n(GRCh38: {d3712:,} bp)"),
                    (13907, "black", "LCT-13907 to LCT-14010\n(all at their named distance)"),
                    (p22018, "black", f"LCT-22018 G>A\n({p22018:,} bp)")]:
        a.plot(x, 0, "o", ms=7, color=c, zorder=3)
        a.text(x, 0.3, t, ha="center", va="bottom", fontsize=8, color=c)
    a.add_patch(Rectangle((d3712 - 450, -0.22), 900, 0.44, fill=False, ec=RED, lw=1, ls="--"))
    a.text(-0.03, 1.15, "A)", transform=a.transAxes, fontsize=12, fontweight="bold")
    b = fig.add_subplot(gs[1])
    n = len(SEQ)
    b.set_xlim(-1, n)
    b.set_ylim(-2.6, 2.4)
    b.axis("off")
    for i, base in enumerate(SEQ):
        pos = S0 + i
        d = pos - REF
        fc = "#fde0dd" if pos == p3712 else ("#eeeeee" if d == 3712 else "white")
        b.add_patch(Rectangle((i - 0.45, -0.4), 0.9, 0.8, fc=fc, ec="#999999", lw=0.6))
        b.text(i, 0, base, ha="center", va="center", fontsize=11, family="DejaVu Sans Mono",
               fontweight="bold" if pos == p3712 else None)
        b.text(i, -0.62, f"{d:,}", ha="center", va="top", fontsize=7, rotation=90, color="#333333")
    i_var, i_nam = p3712 - S0, REF + 3712 - S0
    b.annotate("", xy=(i_var, 0.45), xytext=(i_var, 1.35), arrowprops=dict(arrowstyle="->", color=RED, lw=1.6))
    b.text(i_var, 1.45, f"rs55660827 (A>G; T>C on the LCT strand)\nGRCh38 chr2:{p3712:,} = {d3712:,} bp",
           ha="center", va="bottom", fontsize=8.5, color=RED)
    b.annotate("", xy=(i_nam, 0.45), xytext=(i_nam + 3.2, 1.35), arrowprops=dict(arrowstyle="->", color=GR, lw=1.4, ls="--"))
    b.text(i_nam + 3.2, 1.45, f"position implied by the name\n'-3712' (chr2:{REF + 3712:,})", ha="left", va="bottom", fontsize=8.5, color=GR)
    b.annotate("", xy=(i_var, -1.75), xytext=(i_nam, -1.75), arrowprops=dict(arrowstyle="<->", color="black", lw=1))
    b.text((i_var + i_nam) / 2, -1.95, f"{3712 - d3712} bp", ha="center", va="top", fontsize=9)
    b.text(n / 2, -2.55, f"GRCh38 forward strand, chr2:{S0:,}-{S0 + n - 1:,}; numbers give the distance from chr2:{REF:,} (bp)",
           ha="center", fontsize=7.5, color="#555555")
    b.text(-0.03, 1.05, "B)", transform=b.transAxes, fontsize=12, fontweight="bold")
    save(fig, "FigureS4_nomenclature")


# ====================================================================== Figure S1
def figureS1():
    roh = derived("TableS10_recomputed.csv")
    roh.columns = ["start", "end", "UAE_n", "UAE_pct", "UAE_lo", "UAE_hi", "G1K_n", "G1K_pct", "G1K_lo", "G1K_hi", "diff", "p"]
    ENS = L.exons()
    fig, axs = plt.subplots(3, 1, figsize=(12, 5.8), sharex=True, gridspec_kw=dict(height_ratios=[0.8, 1, 1], hspace=0.45))
    ax = axs[0]
    ax.axis("off")
    ax.set_ylim(-1.5, 1.8)
    for g in ["LCT", "MCM6"]:
        e = ENS[g]
        ax.plot([min(a for a, b in e) / 1e6, max(b for a, b in e) / 1e6], [0.6, 0.6], color="black", lw=1)
        for a, b in e:
            x0, x1 = draw_span(a, b)
            ax.add_patch(Rectangle((x0 / 1e6, 0.35), (x1 - x0) / 1e6, 0.5, color="black", lw=0))
    ax.text(135.8125, 1.0, "LCT", ha="center", fontstyle="italic")
    ax.text(135.868, 1.0, "MCM6", ha="center", fontstyle="italic")
    for x, t, dx in [(135.840873, "exon 17", 0), (135.851081, "intron 13", -0.0022), (135.859184, "intron 9", 0.0022)]:
        ax.annotate(t, xy=(x, 0.3), xytext=(x + dx, -0.75), ha="center", fontsize=8, color="green",
                    arrowprops=dict(arrowstyle="->", color="green"))
    for ax, k, ttl in [(axs[1], "UAE", f"UAE cohort (n = {L.N:,}; ROH from DRAGEN v3.9)"),
                       (axs[2], "G1K", "1000 Genomes Project (n = 3,202; ROH from DRAGEN v4.2)")]:
        mid = (roh.start + roh.end) / 2 / 1e6
        ax.bar(mid, roh[f"{k}_pct"], width=0.0095, color="#1f77b4" if k == "UAE" else "#7f7f7f")
        ax.errorbar(mid, roh[f"{k}_pct"], yerr=[roh[f"{k}_pct"] - roh[f"{k}_lo"], roh[f"{k}_hi"] - roh[f"{k}_pct"]],
                    fmt="none", color="black", lw=0.8, capsize=2)
        for m, v, p_ in zip(mid, roh[f"{k}_hi"], roh[f"{k}_pct"]):
            ax.text(m, v + 0.8, f"{p_:.1f}%", ha="center", fontsize=7.5, color="red")
        ax.set_ylim(0, 24)
        ax.set_ylabel("ROH (%)")
        ax.set_title(ttl, fontsize=9, loc="left")
        for s in ["top", "right"]:
            ax.spines[s].set_visible(False)
    LPV = [135840873, 135851081, 135859184]
    for i, (st, en) in enumerate(zip(roh.start, roh.end)):
        has = any(st <= v <= en for v in LPV)
        for ax_ in axs:
            if has:
                ax_.axvspan(st / 1e6, en / 1e6, color="#e5f5e0", zorder=0, lw=0)
            ax_.axvline(st / 1e6, color="#bbbbbb", lw=0.6, ls=":", zorder=0)
        if i == len(roh) - 1:
            for ax_ in axs:
                ax_.axvline(en / 1e6, color="#bbbbbb", lw=0.6, ls=":", zorder=0)
    for st, en in zip(roh.start, roh.end):
        axs[0].text((st + en) / 2 / 1e6, 1.45,
                    f"{(st - 135780000) // 1000:.0f}-{(en - 135780000) // 1000 + (1 if (en - 135780000) % 1000 else 0):.0f} kb",
                    ha="center", fontsize=6.5, color="#666666")
    axs[2].set_xlabel("chr2 position (Mb, GRCh38)")
    axs[2].set_xlim(135.779, 135.881)
    save(fig, "FigureS1_ROH")


FIGS = {"1": figure1, "2": figure2, "4": figure4, "5": figure5, "S1": figureS1, "S3": figureS3, "S4": figureS4}

if __name__ == "__main__":
    L.ensure_dirs()
    sel = sys.argv[1:] or list(FIGS)
    print("Figures written to", L.OUT_FIGS)
    for k in sel:
        k = k.upper().replace("FIGURE", "").replace("FIG", "")
        if k not in FIGS:
            raise SystemExit(f"Unknown figure '{k}'. Available: {', '.join(FIGS)} (Figures 3 and S2 are Haploview plots)")
        FIGS[k]()
