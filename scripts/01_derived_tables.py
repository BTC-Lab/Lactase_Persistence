"""Recompute every derived table of the paper from the published aggregate inputs.

Inputs (see data/README.md) and the columns taken as given:
  S3   genotype counts (Heterozygous, Homozygous) per allele
  S6   mutually exclusive allele combinations and their counts, overall and per ancestry component
  S7   pairwise r2
  S8   co-detection fractions of each regional variant with each LP allele
  S9   allele counts per ancestry component (AC_C1...AC_C5)
  S10  numbers of individuals with ROH in each 10-kb window (UAE and 1000 Genomes)
  S13  population, number of chromosomes, source and published allele frequencies
  S16  legacy names, rsIDs and GRCh38 positions
  Mousa et al. (2025) Supplementary Table 10: per-participant ADMIXTURE proportions

Outputs (outputs/tables): Table1-3 and the derived parts of Tables S3, S5, S9-S11, S13, S14 and S16.
"""
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import lsq_linear

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
import lp_common as L  # noqa: E402

L.ensure_dirs()
tpath = lambda name: os.path.join(L.OUT_TABLES, name)  # noqa: E731


# ------------------------------------------------------------------ Table S3 / Table 1
def table_s3():
    s3 = L.supp("S3")
    het = s3["Heterozygous"].astype(float).values
    hom = s3["Homozygous"].astype(float).values
    N = L.N
    ac = het + 2 * hom
    p = ac / L.AN
    q = 1 - p
    lo, hi = L.wilson(ac, L.AN)
    e_hom, e_het, e_ref = N * p * p, N * 2 * p * q, N * q * q
    o_ref = N - het - hom
    F = 1 - het / e_het
    chi = (o_ref - e_ref) ** 2 / e_ref + (het - e_het) ** 2 / e_het + (hom - e_hom) ** 2 / e_hom
    # variance inflation for inbreeding and close relatives: (1 + F) + 4 * sum(phi) / N
    sum_phi = sum(n * phi for n, phi in L.KIN_PAIRS.values())
    infl = (1 + F) + 4 * sum_phi / N
    se = np.sqrt(p * q / L.AN * infl)
    out = pd.DataFrame({
        "GRCh38 (chr_pos_REF_ALT, forward strand)": s3.iloc[:, 0],
        "Allele (LCT-strand legacy name)": s3["Allele (LCT-strand legacy name)"],
        "rsID": s3["rsID"], "Region": s3["Region"], "Evidence tier": s3["Evidence tier"],
        "Heterozygous": het.astype(int), "Homozygous": hom.astype(int),
        "Carriers": (het + hom).astype(int), "Allele count": ac.astype(int), "AF": p,
        "AF 95% CI low (Wilson)": lo, "AF 95% CI high (Wilson)": hi,
        "Carriers (%)": 100 * (het + hom) / N,
        "Homozygotes expected under HWE": e_hom, "F (1 - Hobs/Hexp)": F,
        "HWE χ²": chi, "HWE P": stats.chi2.sf(chi, 1),
        "AF 95% CI low (relatedness/F-adjusted)": np.clip(p - 1.959964 * se, 0, None),
        "AF 95% CI high (relatedness/F-adjusted)": p + 1.959964 * se,
    })
    out.to_csv(tpath("TableS3_recomputed.csv"), index=False)

    def fmt(a, lo, hi):  # two decimals from 0.1% upwards, three below (as in Table 1)
        d = 2 if 100 * a >= 0.1 else 3
        return f"{100 * a:.{d}f} ({100 * lo:.{d}f}-{100 * hi:.{d}f})"

    def pretty(n):  # LCT-13910C>T -> LCT-13910 C>T
        return n[:-3] + " " + n[-3:]

    t1 = pd.DataFrame({
        "Allele (legacy name)": out["Allele (LCT-strand legacy name)"].map(pretty),
        "rsID": out["rsID"],
        "GRCh38 (forward strand)": [f"{int(k.split('_')[1]):,} {k.split('_')[2]}>{k.split('_')[3]}"
                                    for k in out.iloc[:, 0]],
        "Tier": out["Evidence tier"].str.replace("Tier ", "").str.replace("Alt. allele", "Alt."),
        "Het": out["Heterozygous"], "Hom": out["Homozygous"],
        "AF, % (95% CI)": [fmt(a, b, c) for a, b, c in zip(out.AF, out.iloc[:, 10], out.iloc[:, 11])],
    })
    t1.to_csv(tpath("Table1.csv"), index=False)
    return out


# ------------------------------------------------------------------ Table 2 (haplotypes)
def table2(s3):
    af = s3.set_index("GRCh38 (chr_pos_REF_ALT, forward strand)")["AF"]
    s7 = L.supp("S7")
    s8 = L.supp("S8").set_index("Variants")
    pos = {k: int(k.split("_")[1]) for k in af.index}

    def r2(a, b):
        pa, pb = pos[a], pos[b]
        m = s7[((s7["Position A"] == pa) & (s7["Position B"] == pb)) | ((s7["Position A"] == pb) & (s7["Position B"] == pa))]
        return float(m.iloc[0, 3])

    # D' is not computed here: D' values were obtained with Haploview from individual-level
    # genotypes (STAR Methods) and cannot be recomputed from the aggregate tables.

    def up(x):  # round an upper bound upwards (2 decimals)
        return f"<={np.ceil(x * 100) / 100:.2f}"

    def low(x):  # round a lower bound downwards (3 decimals)
        return f">={np.floor(x * 1000) / 1000:.3f}"

    G, C3712, T, A22018, C14010 = "chr2_135851081_A_C", "chr2_135840873_A_G", "chr2_135851076_G_A", "chr2_135859184_C_T", "chr2_135851176_C_G"
    s3i = s3.set_index("GRCh38 (chr_pos_REF_ALT, forward strand)")
    an = 2 * L.N
    ac = {k: int(s3i.loc[k, "Heterozygous"]) + 2 * int(s3i.loc[k, "Homozygous"]) for k in [G, C3712, T, A22018, C14010]}
    car = {k: int(s3i.loc[k, "Heterozygous"]) + int(s3i.loc[k, "Homozygous"]) for k in ac}

    def upper(a, b):
        # phase is unavailable: the haplotype carrying both alleles cannot exceed the copies of allele a
        # minus one copy for each carrier of a who lacks b (co-carriage fraction from Table S8)
        lacking = int(round(car[a] * (1 - s8.loc[a, b])))
        return ac[a] - lacking, lacking

    rows = []
    r = r2(G, C3712)
    ub, lk = upper(G, C3712)
    rows.append(dict(Haplotype="Arabian compound haplotype", **{"Allele pair": "-13915G + -3712C", "r2": r,
                     "Haplotype frequency bound, %": up(100 * ub / an),
                     "First-allele carriers lacking second": lk,
                     "Carriers of first allele also carrying second, %": 100 * s8.loc[G, C3712]}))
    r = r2(T, A22018)
    ub, lk = upper(T, A22018)
    rows.append(dict(Haplotype="Eurasian haplotype", **{"Allele pair": "-13910T + -22018A", "r2": r,
                     "Haplotype frequency bound, %": up(100 * ub / an),
                     "First-allele carriers lacking second": lk,
                     "Carriers of first allele also carrying second, %": 100 * s8.loc[T, A22018],
                     "Carriers of second allele also carrying first, %": 100 * s8.loc[A22018, T]}))
    rows.append(dict(Haplotype="-22018A without -13910T", **{"Allele pair": "-22018A only",
                     "Haplotype frequency bound, %": low(100 * (ac[A22018] - ub) / an)}))
    rows.append(dict(Haplotype="-14010C and correlated markers", **{"Allele pair": "-14010C",
                     "Haplotype frequency bound, %": up(100 * ac[C14010] / an)}))
    t2 = pd.DataFrame(rows)
    # strongest other LD partners (r2 > 0.7) of each LP position, from Table S7
    part = []
    for k in [G, T, C14010]:
        p0 = pos[k]
        m = s7[(s7["Position A"] == p0) | (s7["Position B"] == p0)].copy()
        m["partner"] = np.where(m["Position A"] == p0, m["Position B"], m["Position A"])
        m = m[~m.partner.isin(pos.values())]
        m = m[m.iloc[:, 3] > 0.7].sort_values(m.columns[3], ascending=False)
        part.append("; ".join(f"chr2:{int(x):,} ({v:.3f})" for x, v in zip(m.partner, m.iloc[:, 3])) or "-")
    t2["Other strong LD partners, GRCh38 position (r2 > 0.7)"] = [part[0], part[1], "-", part[2]]
    t2.to_csv(tpath("Table2.csv"), index=False)


# ------------------------------------------------------------------ Tables S9, 3 (ancestry groups)
def table_s9(s3, s6):
    ac = L.group_counts()
    n2 = 2 * L.GN
    names = ac.index
    s3i = s3.set_index("Allele (LCT-strand legacy name)")
    key_of = dict(zip(s3i.index, s3i.iloc[:, 0]))
    rows = []
    for nm in names:
        a = ac.loc[nm].values
        p = a / n2
        pbar = a.sum() / n2.sum()
        var = ((p - pbar) ** 2 * L.GN).sum() / L.GN.sum()
        fst = var / (pbar * (1 - pbar)) if pbar > 0 else np.nan
        fit = s3i.loc[nm, "F (1 - Hobs/Hexp)"]
        row = dict(name=nm, **{"Weighted mean AF": pbar, "Fst_groups": fst, "F_IT_overall": fit,
                               "F_within_pred": (fit - fst) / (1 - fst)})
        k = key_of[nm]
        for gi, g in enumerate(L.GCODE):
            sub = s6[s6.Group == L.GROUP_NAME[g]]
            nk = sub.Count.sum()
            ck = sub[sub.set.apply(lambda s: k in s)].Count.sum()
            pg, qg = p[gi], 1 - p[gi]
            row[f"F_{g}"] = (1 - ck / nk - qg * qg) / (pg * qg) if (pg > 0.01 and g != "C5") else np.nan
        for gi, g in enumerate(L.GCODE):
            row[f"AC_{g}"] = int(a[gi])
        for gi, g in enumerate(L.GCODE):
            lo, hi = L.wilson(a[gi], n2[gi])
            row[f"CI_{g}"] = f"{lo:.4f}-{hi:.4f}"
        rows.append(row)
    s9 = pd.DataFrame(rows)
    s9.to_csv(tpath("TableS9_recomputed.csv"), index=False)

    # Table 3: frequencies (%) by main component with 95% Wilson CI
    sel = [("-13915G", "LCT-13915T>G"), ("-3712C", "LCT-3712T>C"), ("-13910T", "LCT-13910C>T"),
           ("-22018A", "LCT-22018G>A"), ("-14010C", "LCT-14010G>C")]

    def f(x, lo, hi):  # one decimal from 1% upwards, two below (as in Table 3)
        d = 1 if 100 * x >= 1 else 2
        return f"{100 * x:.{d}f} ({100 * lo:.{d}f}-{100 * hi:.{d}f})"
    t3 = []
    for lab, nm in sel:
        r = {"Allele": lab}
        for gi, (g, gl) in enumerate(zip(L.GCODE, L.GLABEL)):
            x = ac.loc[nm, f"AC_{g}"]
            lo, hi = L.wilson(x, n2[gi])
            r[f"{gl} (n = {L.GN[gi]:,})"] = f(x / n2[gi], lo, hi)
        r[f"All (n = {L.N:,})"] = f(s3i.loc[nm, "AF"], s3i.loc[nm, "AF 95% CI low (Wilson)"], s3i.loc[nm, "AF 95% CI high (Wilson)"])
        t3.append(r)
    return s9, pd.DataFrame(t3)


# ------------------------------------------------------------------ Table S5 (carriers by allele set) + Table 3 last row
def table_s5(s6, t3):
    sets = {
        "≥1 of 5 functional alleles (-13907G, -13910T, -13915G, -14009G, -14010C)": L.TIER1,
        "+ -3712C, -22018A (7 alleles)": L.TIER1 + L.LINKED,
        "all 9 reported alleles": L.TIER1 + L.LINKED + L.OTHER,
        "all 11 alternative alleles": L.TIER1 + L.LINKED + L.OTHER + L.ALT,
        "-13915G carriers": [L.K13915G], "-13910T carriers": [L.K13910T],
    }
    ac = L.group_counts()
    up, low = [], []
    for g in L.GCODE + ["Overall"]:
        gname = L.GROUP_NAME.get(g, "Overall")
        sub = s6[s6.Group == gname]
        Nk = int(sub.Count.sum())
        r = {"Group": gname}
        for lab, S in sets.items():
            r[lab] = int(sub[sub.set.apply(lambda s: len(s & set(S)) > 0)].Count.sum())
        r["N"] = Nk
        r["% with ≥1 of 5 functional alleles"] = round(100 * r[list(sets)[0]] / Nk, 2)
        up.append(r)
        a, b = r["-13915G carriers"], r["-13910T carriers"]
        ab = int(sub[sub.set.apply(lambda s: L.K13915G in s and L.K13910T in s)].Count.sum())
        e = a * b / Nk
        # expectation if the two alleles are never on the same haplotype: 2N pG pT (Hardy-Weinberg)
        if g in L.GCODE:
            pg = ac.loc["LCT-13915T>G", f"AC_{g}"] / (2 * Nk)
            pt = ac.loc["LCT-13910C>T", f"AC_{g}"] / (2 * Nk)
        else:
            pg = ac.loc["LCT-13915T>G"].sum() / (2 * Nk)
            pt = ac.loc["LCT-13910C>T"].sum() / (2 * Nk)
        low.append({"Group": gname, "N": Nk, "-13915G carriers": a, "-13910T carriers": b,
                    "Co-carriers observed": ab, "Expected if independent": e, "Observed/expected if independent": ab / e if e else np.nan,
                    "Expected if never on the same haplotype (2N·pG·pT)": 2 * Nk * pg * pt})
    up, low = pd.DataFrame(up), pd.DataFrame(low)
    up.to_csv(tpath("TableS5_upper_recomputed.csv"), index=False)
    low.to_csv(tpath("TableS5_lower_recomputed.csv"), index=False)
    last = {"Allele": "Carriers of ≥1 functional allele, %"}
    for c, v in zip(t3.columns[1:], up["% with ≥1 of 5 functional alleles"]):
        last[c] = f"{v:.1f}"
    t3 = pd.concat([t3, pd.DataFrame([last])], ignore_index=True)
    t3.to_csv(tpath("Table3.csv"), index=False)
    return up, low


# ------------------------------------------------------------------ Table S11 (ADMIXTURE summary, deconvolution)
def table_s11():
    t = L.admixture()
    comp = L.GPROXY
    summ = []
    for c, lab in zip(comp, L.GLABEL):
        s = t[t.main == c]
        summ.append(dict(component=c, label=lab, n_main=len(s), pct=100 * len(s) / L.N,
                         mean_prop_cohort=t[c].mean(), sd_prop_cohort=t[c].std(),
                         median_max_in_group=s["max"].median(), q1=s["max"].quantile(.25), q3=s["max"].quantile(.75),
                         n_gt90=int((s["max"] > 0.9).sum()), n_lt50=int((s["max"] < 0.5).sum()),
                         **{f"mean_{k}": s[k].mean() for k in comp}))
    adm = pd.DataFrame(summ)
    adm.to_csv(tpath("TableS11_upper_recomputed.csv"), index=False)

    # bounded least squares: group AF = sum_k (mean proportion of component k in group) x (AF on background k)
    ac = L.group_counts()
    M = adm[[f"mean_{c}" for c in comp]].values
    n = adm.n_main.values
    W = np.sqrt(n)
    rng = np.random.default_rng(1)
    rows = []
    for lab, nm in [("-13915G", "LCT-13915T>G"), ("-13910T", "LCT-13910C>T"), ("-14010C", "LCT-14010G>C")]:
        y = ac.loc[nm].values / (2 * n)
        est = lsq_linear(M * W[:, None], y * W, bounds=(0, 1)).x
        bs = np.array([lsq_linear(M * W[:, None], (rng.binomial((2 * n).astype(int), y) / (2 * n)) * W, bounds=(0, 1)).x
                       for _ in range(1000)])
        lo, hi = np.percentile(bs, [2.5, 97.5], axis=0)
        fit = M @ est
        for i, (c, gl) in enumerate(zip(comp, L.GLABEL)):
            rows.append(dict(allele=lab, component=f"{gl} ({c} proxy)", estimate=est[i], ci_low=lo[i], ci_high=hi[i],
                             group_AF_observed=y[i], group_AF_fitted=fit[i]))
    dec = pd.DataFrame(rows)
    dec.to_csv(tpath("TableS11_lower_recomputed.csv"), index=False)
    return adm, dec


# ------------------------------------------------------------------ Table S14 (carrier counts inferred from S8)
def table_s14():
    """Carrier numbers of the candidate variants from the co-detection fractions (Table S8), checked against the
    allele counts (AC) reported in Table S14: the smallest denominator n is the only one with n <= AC <= 2n."""
    s8 = L.supp("S8").set_index("Variants")
    given = L.supp("S14")[["variant", "desc", "AC"]]

    def denom(vals):
        vals = [v for v in vals if v > 0]
        for n in range(1, L.N + 1):
            if all(abs(v * n - round(v * n)) < 1e-4 * max(1, n / 1000) for v in vals):
                return n
        return None
    rows = []
    for k, d, ac in zip(given.variant, given.desc, given.AC.astype(int)):
        r = s8.loc[k].astype(float)
        n = denom(list(r.values)) or 1
        if not (n <= ac <= 2 * n):
            raise SystemExit(f"{k}: carrier number {n} is incompatible with allele count {ac}")
        hom = ac - n
        rows.append(dict(variant=k, desc=d, AC=ac, AN=L.AN, AF=ac / L.AN, carriers=n, heterozygous=n - hom, homozygous=hom,
                         **{c: int(round(v * n)) for c, v in r.items()}))
    out = pd.DataFrame(rows)
    out.to_csv(tpath("TableS14_recomputed.csv"), index=False)
    return out


# ------------------------------------------------------------------ Table S16 (nomenclature)
def table_s16():
    s16 = L.supp("S16")[["legacy", "rsid", "GRCh38", "legacy_distance"]].copy()
    s16["computed_distance"] = s16["GRCh38"].astype(int) - L.LCT_REF
    s16["difference"] = s16["computed_distance"] - s16["legacy_distance"].astype(int)
    s16.to_csv(tpath("TableS16_recomputed.csv"), index=False)
    return s16


# ------------------------------------------------------------------ Table S13 (regional comparison)
def table_s13(s3):
    s13 = L.supp("S13")[["Country", "Population", "chromosomes", "source", "AF_G", "AF_T"]].copy()
    af = s3.set_index("GRCh38 (chr_pos_REF_ALT, forward strand)")["Allele count"]
    uae = {"G": int(af[L.K13915G]), "T": int(af[L.K13910T])}
    out = []
    for _, r in s13.iterrows():
        row = r.to_dict()
        n2 = r["chromosomes"]
        for a in ("G", "T"):
            p = r[f"AF_{a}"]
            row[f"lo_{a}"] = row[f"hi_{a}"] = row[f"p_vs_UAE_{a}"] = np.nan
            if pd.notna(n2) and pd.notna(p):
                x = int(round(p * n2))
                lo, hi = L.wilson(x, n2)
                row[f"lo_{a}"], row[f"hi_{a}"] = float(lo), float(hi)
                row[f"p_vs_UAE_{a}"] = stats.fisher_exact([[x, n2 - x], [uae[a], L.AN - uae[a]]])[1]
        out.append(row)
    out = pd.DataFrame(out)[["Country", "Population", "chromosomes", "source", "AF_G", "lo_G", "hi_G", "p_vs_UAE_G",
                             "AF_T", "lo_T", "hi_T", "p_vs_UAE_T"]]
    out.to_csv(tpath("TableS13_recomputed.csv"), index=False)
    return out


# ------------------------------------------------------------------ Table S10 (ROH)
def table_s10():
    s10 = L.supp("S10")
    NG = 3202
    xu = s10["UAE n with ROH"].astype(int).values
    xg = s10["1000G n with ROH"].astype(int).values
    lu, hu = L.wilson(xu, L.N)
    lg, hg = L.wilson(xg, NG)
    p = (xu + xg) / (L.N + NG)
    z = (xu / L.N - xg / NG) / np.sqrt(p * (1 - p) * (1 / L.N + 1 / NG))
    out = pd.DataFrame({"Window start": s10["Window start"], "Window end": s10["Window end"],
                        "UAE n with ROH": xu, "UAE %": 100 * xu / L.N, "UAE 95% CI low": 100 * lu, "UAE 95% CI high": 100 * hu,
                        "1000G n with ROH": xg, "1000G %": 100 * xg / NG, "1000G 95% CI low": 100 * lg, "1000G 95% CI high": 100 * hg,
                        "Difference (pp)": 100 * (xu / L.N - xg / NG), "P": 2 * stats.norm.sf(np.abs(z))})
    out.to_csv(tpath("TableS10_recomputed.csv"), index=False)
    return out


if __name__ == "__main__":
    s3 = table_s3()
    table2(s3)
    s6 = L.s6_sets()
    s9, t3 = table_s9(s3, s6)
    table_s5(s6, t3)
    table_s11()
    table_s14()
    table_s16()
    table_s13(s3)
    table_s10()
    print("Derived tables written to", L.OUT_TABLES)
    for f in sorted(os.listdir(L.OUT_TABLES)):
        print("  ", f)
