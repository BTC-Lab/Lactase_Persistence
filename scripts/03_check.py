"""Compare the recomputed tables (outputs/tables) with the published Supplemental Tables.

For every derived numeric column the largest absolute difference is reported; a column passes when it is
below the tolerance (published values are rounded). Text columns (e.g. CI strings) must match exactly.
A summary is written to outputs/check_report.txt.
"""
import os
import sys

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
import lp_common as L  # noqa: E402

TOL = 1e-4
lines, fails = [], 0


def cmp(label, pub, new, cols, tol=TOL, rel=False):
    global fails
    for c in cols:
        a, b = pub[c].reset_index(drop=True), new[c].reset_index(drop=True)
        if a.isna().all():  # an empty column is read as text
            a = a.astype(float)
        if not (pd.api.types.is_numeric_dtype(a) and pd.api.types.is_numeric_dtype(b)):
            bad = int((a.astype(str) != b.astype(str)).sum())
            ok = bad == 0
            msg = f"{bad} mismatching cells"
        else:
            a, b = a.astype(float), b.astype(float)
            both_nan = a.isna() & b.isna()
            d = (a - b).abs()
            if rel:
                d = d / np.maximum(a.abs(), 1e-300)
            d = d[~both_nan]
            nan_mismatch = int((a.isna() != b.isna()).sum())
            m = float(d.max()) if len(d) and d.notna().any() else 0.0
            ok = (m <= tol) and nan_mismatch == 0
            msg = f"max {'rel. ' if rel else ''}diff {m:.2e}" + (f", {nan_mismatch} NaN mismatches" if nan_mismatch else "")
        fails += 0 if ok else 1
        lines.append(f"{'PASS' if ok else 'FAIL'}  {label:<12} {str(c)[:48]:<48} {msg}")


def new(name):
    return pd.read_csv(os.path.join(L.OUT_TABLES, name))


pub = L.supp("S3")
n = new("TableS3_recomputed.csv")
cmp("Table S3", pub, n, ["Carriers", "Allele count", "AF", "AF 95% CI low (Wilson)", "AF 95% CI high (Wilson)",
                          "Carriers (%)", "Homozygotes expected under HWE", "F (1 - Hobs/Hexp)",
                          "AF 95% CI low (relatedness/F-adjusted)", "AF 95% CI high (relatedness/F-adjusted)"])
cmp("Table S3", pub, n, ["HWE χ²"], tol=1e-6, rel=True)
cmp("Table S3", pub, n, ["HWE P"], tol=1e-6)

pub = L.supp("S9")
n = new("TableS9_recomputed.csv")
cmp("Table S9", pub, n, ["Weighted mean AF", "Fst_groups"], tol=1e-5)
cmp("Table S9", pub, n, ["F_IT_overall", "F_within_pred", "F_C1", "F_C2", "F_C3", "F_C4"], tol=2e-3)
cmp("Table S9", pub, n, [f"CI_{g}" for g in L.GCODE])

pub, n = L.supp("S11", 0), new("TableS11_upper_recomputed.csv")
cmp("Table S11a", pub, n, [c for c in pub.columns if c not in ("component", "label")])
pub, n = L.supp("S11", 1), new("TableS11_lower_recomputed.csv")
cmp("Table S11b", pub, n, ["estimate", "ci_low", "ci_high", "group_AF_observed", "group_AF_fitted"])

pub, n = L.supp("S5", 0), new("TableS5_upper_recomputed.csv")
cmp("Table S5a", pub, n, list(pub.columns[1:]), tol=0.006)
pub, n = L.supp("S5", 1), new("TableS5_lower_recomputed.csv")
cmp("Table S5b", pub, n, list(pub.columns[1:]))

pub, n = L.supp("S14"), new("TableS14_recomputed.csv")
cmp("Table S14", pub, n, [c for c in pub.columns if c not in ("variant", "desc")], tol=1e-9)

pub, n = L.supp("S16"), new("TableS16_recomputed.csv")
cmp("Table S16", pub, n, ["computed_distance", "difference"], tol=0)

pub, n = L.supp("S13"), new("TableS13_recomputed.csv")
cmp("Table S13", pub, n, ["lo_G", "hi_G", "lo_T", "hi_T"])
cmp("Table S13", pub, n, ["p_vs_UAE_G", "p_vs_UAE_T"], tol=1e-6, rel=True)

pub, n = L.supp("S10"), new("TableS10_recomputed.csv")
cmp("Table S10", pub, n, [c for c in pub.columns if c not in ("Window start", "Window end")], tol=2e-4)

rep = "\n".join(lines) + f"\n\n{len(lines) - fails} of {len(lines)} column checks passed.\n"
print(rep)
open(os.path.join(L.OUT, "check_report.txt"), "w", encoding="utf-8").write(rep)
sys.exit(1 if fails else 0)
