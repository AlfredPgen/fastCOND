"""Two fastCOND runs of the same analysis (say from the text matrix and from the BCOR file) reach the same results: every
table has the same rows (matched by SNP; credible sets by signal and SNP, whatever the order of SNPs with tied
posterior probabilities), and the numbers agree within TOL (default 1e-3): effects in units of their SE (BETA_J against
SE_J, ...), p-values on the -log10 scale, posterior probabilities, r2 and z-scores absolutely, the rest relatively.
CUM_PP and CS_TOP_SNP depend on the order of tied SNPs and are not compared.

    python -P tests/compare_runs.py RUN_A RUN_B [TOL]    -> exit 1 if rows differ or a number by more than TOL"""
import glob
import math
import os
import sys

a, b = sys.argv[1], sys.argv[2]
tol = float(sys.argv[3]) if len(sys.argv) > 3 else 1e-3
SKIP = {"CUM_PP", "CS_TOP_SNP", "CS_TOP_INFO_LD"}


def table(p):
    L = [l.split("\t") for l in open(p).read().splitlines()]
    h = L[0]
    key = [h.index(k) for k in (("SIGNAL", "SNP") if "SIGNAL_SNP" in h else ("SIGNAL",) if h[0] == "SIGNAL" else ("SNP",))]
    return h, {tuple(r[k] for k in key): r for r in L[1:]}


def num(s):
    try:
        return float(s)
    except ValueError:
        return None


worst, where, bad = 0.0, "", []
exts = sorted(os.path.basename(p)[len(os.path.basename(a)):] for p in glob.glob(a + ".*.tsv"))
for ext in exts:
    if not os.path.exists(b + ext):
        bad.append(f"{ext} missing in {b}")
        continue
    (ha, ra), (hb, rb) = table(a + ext), table(b + ext)
    if ha != hb or set(ra) != set(rb):
        bad.append(f"{ext}: different columns or rows ({len(set(ra) ^ set(rb))} rows in one run only)")
        continue
    for k in ra:
        x, y = ra[k], rb[k]
        for i, c in enumerate(ha):
            if c in SKIP:
                continue
            u, w = num(x[i]), num(y[i])
            if u is None or w is None:
                if x[i] != y[i] and c not in ("SNP", "SIGNAL_SNP"):
                    bad.append(f"{ext} {k} {c}: {x[i]} vs {y[i]}")
                continue
            if math.isnan(u) or math.isnan(w):
                if not (math.isnan(u) and math.isnan(w)):
                    bad.append(f"{ext} {k} {c}: {x[i]} vs {y[i]}")
                continue
            if c.startswith("BETA") and ("SE" + c[4:]) in ha:            # effects in units of their SE
                se = num(x[ha.index("SE" + c[4:])])
                d = abs(u - w) / se if se and se > 0 else abs(u - w)
            elif (c == "P" or c.startswith("P_")) and u > 0 and w > 0:   # p-values as -log10 p
                d = abs(math.log10(u) - math.log10(w)) / max(-math.log10(min(u, w)), 1.0)
            elif c in ("PP", "CS_TOP_PP") or "R2" in c or c == "Z" or c.startswith("Z_"):   # probabilities, r2, z: absolutely
                d = abs(u - w)
            else:
                d = abs(u - w) / max(abs(u), abs(w), 1e-12)
            if d > worst:
                worst, where = d, f"{ext} {' '.join(k)} {c}"
print(f"{len(exts)} tables, the same rows; largest difference {worst:.2e} ({where})" + ("; " + "; ".join(bad[:3]) if bad else ""))
sys.exit(1 if bad or worst > tol else 0)
