"""Shared constants, input loaders and statistics.

All inputs are published aggregate tables:
  data/Supplemental_Tables_S1-S16.xlsx  Supplemental Tables S1-S16 of this paper
  data/Mousa2025_SupplementaryTables.xlsx  Supplementary Tables of Mousa et al. (2025);
      only Supplementary Table 10 (ADMIXTURE proportions) is used, for Figure 4A, Table S11 and the graphical abstract
  data/ensembl_exons_GRCh38.json  exon coordinates of the canonical LCT and MCM6 transcripts
  data/naturalearth_region.json  country outlines for the graphical abstract (Natural Earth, public domain)
"""
import ast
import json
import os

import numpy as np
import openpyxl
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(ROOT, "data")
OUT = os.path.join(ROOT, "outputs")
OUT_TABLES = os.path.join(OUT, "tables")
OUT_FIGS = os.path.join(OUT, "figures")
CACHE = os.path.join(OUT, "cache")

SUPP_XLSX = os.path.join(DATA, "Supplemental_Tables_S1-S16.xlsx")
MOUSA_XLSX = os.path.join(DATA, "Mousa2025_SupplementaryTables.xlsx")
EXONS_JSON = os.path.join(DATA, "ensembl_exons_GRCh38.json")

N = 43608           # participants
AN = 2 * N          # allele number
LCT_REF = 135837166  # GRCh38 position used as the origin of the legacy LCT-xxxxx names

# Main ancestry components (Mousa et al. 2025): code, label, reference proxy, n
GROUPS = [
    ("C1", "Arabian I", "EUR", 23594),
    ("C2", "Eurasian", "SAS", 12204),
    ("C3", "Arabian II", "AMR", 4959),
    ("C4", "African", "AFR", 2625),
    ("C5", "East Asian", "EAS", 226),
]
GCODE = [g[0] for g in GROUPS]
GLABEL = [g[1] for g in GROUPS]
GPROXY = [g[2] for g in GROUPS]
GN = np.array([g[3] for g in GROUPS])
GROUP_NAME = {c: f"{l} ({c})" for c, l, _, _ in GROUPS}   # as written in Tables S5 and S6

# KING relationship pairs reported for this cohort (Mousa et al. 2025): kinship coefficient per pair
KIN_PAIRS = {"duplicate/MZ": (333, 0.5), "parent-offspring": (5607, 0.25), "full sibling": (13113, 0.25)}

# Functional (tier 1) enhancer alleles and the two linked markers, as forward-strand keys
TIER1 = ["chr2_135851073_G_C", "chr2_135851076_G_A", "chr2_135851081_A_C",
         "chr2_135851175_A_C", "chr2_135851176_C_G"]  # -13907G, -13910T, -13915G, -14009G, -14010C
LINKED = ["chr2_135840873_A_G", "chr2_135859184_C_T"]  # -3712C, -22018A
OTHER = ["chr2_135851079_A_G", "chr2_135851080_C_T"]   # -13913C, -13914A
ALT = ["chr2_135851081_A_G", "chr2_135851176_C_T"]     # second alternative alleles at -13915 and -14010
K13915G, K13910T = "chr2_135851081_A_C", "chr2_135851076_G_A"


# ---------------------------------------------------------------- statistics
def wilson(x, n, z=1.959964):
    """95% Wilson score interval for x successes out of n."""
    x = np.asarray(x, float)
    n = np.asarray(n, float)
    p = x / n
    d = 1 + z * z / n
    c = p + z * z / (2 * n)
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    # when x = 0 the lower bound is exactly 0; clip so floating-point rounding cannot make it negative
    return np.clip((c - h) / d, 0, 1), np.clip((c + h) / d, 0, 1)


# ---------------------------------------------------------------- loaders
def _check(path, what):
    if not os.path.exists(path):
        raise SystemExit(f"Missing input: {path}\n  {what}\n  See data/README.md")


def _rows(path, sheet):
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    rows = [list(r) for r in wb[sheet].iter_rows(values_only=True)]
    wb.close()
    return rows


def _blocks(rows):
    """Split a sheet into tables separated by empty rows; first row of each block is the header."""
    out, cur = [], []
    for r in rows:
        if all(v is None for v in r):
            if cur:
                out.append(cur)
                cur = []
        else:
            cur.append(r)
    if cur:
        out.append(cur)
    dfs = []
    for b in out:
        # a one-cell title row above a table (e.g. "Co-carriage of ...") is not the header
        if len(b) > 1 and sum(v is not None for v in b[0]) == 1 and sum(v is not None for v in b[1]) > 1:
            b = b[1:]
        hdr = [h for h in b[0]]
        k = max(i for i, h in enumerate(hdr) if h is not None) + 1
        dfs.append(pd.DataFrame([r[:k] for r in b[1:]], columns=hdr[:k]))
    return dfs


def supp(sheet, block=0):
    """Read one Supplemental Table (S1-S16). Multi-block sheets (S5, S11) via block index.
    A pickled copy is cached in outputs/cache so the large workbook is opened only once per sheet."""
    _check(SUPP_XLSX, "Supplemental Tables S1-S16 of this paper (xlsx)")
    os.makedirs(CACHE, exist_ok=True)
    cp = os.path.join(CACHE, f"{sheet}_{block}.pkl")
    if os.path.exists(cp) and os.path.getmtime(cp) > os.path.getmtime(SUPP_XLSX):
        return pd.read_pickle(cp)
    blocks = _blocks(_rows(SUPP_XLSX, sheet))
    for i, b in enumerate(blocks):
        b.to_pickle(os.path.join(CACHE, f"{sheet}_{i}.pkl"))
    return blocks[block]


def admixture():
    """Per-participant supervised ADMIXTURE proportions (Mousa et al. 2025, Supplementary Table 10)."""
    _check(MOUSA_XLSX, "Supplementary Tables of Mousa et al. (2025), file media-1.xlsx")
    cp = os.path.join(CACHE, "mousa_T10.pkl")
    os.makedirs(CACHE, exist_ok=True)
    if os.path.exists(cp) and os.path.getmtime(cp) > os.path.getmtime(MOUSA_XLSX):
        return pd.read_pickle(cp)
    t = pd.read_excel(MOUSA_XLSX, sheet_name="Supplementary Table 10", header=1)
    t.columns = ["sID", "EUR", "AMR", "EAS", "SAS", "AFR", "label"]
    comp = GPROXY
    t["max"] = t[comp].max(axis=1)
    t["main"] = t[comp].idxmax(axis=1)
    t.to_pickle(cp)
    return t


def exons():
    """{"LCT": [[start, end], ...], "MCM6": [...]} in exon-rank order (both genes on the minus strand)."""
    return json.load(open(EXONS_JSON))


def s6_sets():
    """Table S6 with a parsed set of forward-strand allele keys per combination."""
    s4 = supp("S6").copy()
    s4["Count"] = s4["Count"].astype(int)
    s4["set"] = s4["Variants"].apply(
        lambda v: frozenset() if (v is None or str(v).startswith("[no")) else frozenset(ast.literal_eval(v)))
    s4["names"] = s4["Variants ID"].apply(lambda v: [] if v is None or pd.isna(v) else ast.literal_eval(v))
    return s4


def group_counts():
    """Allele counts per main ancestry component (Table S9, AC_C1...AC_C5), indexed by legacy name."""
    s11 = supp("S9").set_index("name")
    return s11[[f"AC_{c}" for c in GCODE]].astype(float)


def ensure_dirs():
    for d in (OUT_TABLES, OUT_FIGS, CACHE):
        os.makedirs(d, exist_ok=True)
