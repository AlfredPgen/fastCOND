"""fastCOND on the SEs of different GWAS programs. From a test region's LD, noise-free summary statistics of two causal
SNPs, one that explains 60% of the variance and one that explains 1%, are written twice: with an ordinary regression's
SEs (PLINK, LDAK: the fitted model's residual variance) and with a score test's (REGENIE, BOLT-LMM, SAIGE, effgwas: the
null model's). fastCOND must select the two SNPs from either file, with their true joint effects and the same SEs.
GCTA's formulas (--gcta-compatible), which read every SE as an ordinary regression's, are shown beside it.

    python -P tests/check_se_types.py REGION FASTCOND OUTDIR

Prints one line per check, 'PASS ...' or 'FAIL ...'."""
import math
import os
import subprocess
import sys

import numpy as np

reg, exe, out = sys.argv[1], sys.argv[2], sys.argv[3]
os.makedirs(out, exist_ok=True)
ma = [l.split() for l in open(reg + ".ma").read().splitlines()[1:]]
z = [l.split() for l in open(reg + ".z").read().splitlines()[1:]]
R = np.loadtxt(reg + ".ld")
idx = {r[0]: i for i, r in enumerate(z)}
m = len(z)
names = [r[0] for r in z]
a1 = [r[3] for r in z]; a2 = [r[4] for r in z]
f = np.zeros(m)
for r in ma:   # the GWAS frequencies, as allele2's
    i = idx[r[0]]
    f[i] = float(r[3]) if r[1] == a2[i] else 1 - float(r[3])
h = 2 * f * (1 - f)
C = R * np.sqrt(np.outer(h, h))                     # genotype covariance (allele2 counts)

# the two causal SNPs: the strong one near the middle with MAF >= 0.2; the weak one with r^2 0.05-0.5 to it
ok = np.where(np.minimum(f, 1 - f) >= 0.2)[0]
k1 = int(ok[np.argmin(np.abs(ok - m // 2))])
r2 = R[k1] ** 2
cand = np.where((r2 > 0.05) & (r2 < 0.5) & (np.minimum(f, 1 - f) >= 0.1))[0]
k2 = int(cand[np.argmax(r2[cand])]) if len(cand) else int(np.argsort(-r2)[5])
N, s0 = 10000, 1.0
beta = np.zeros(m)
beta[k1] = math.sqrt(0.60 / h[k1])
beta[k2] = math.sqrt(0.01 / h[k2]) * (-1 if R[k1, k2] > 0 else 1)   # opposite sign: the hardest case for selection
cov = C @ beta                                      # cov(x_j, y)
b = cov / h                                         # marginal least-squares effects
se_score = np.sqrt(s0 / (N * h))
se_ols = np.sqrt(np.clip(s0 - h * b ** 2, 1e-12, None) / ((N - 2) * h))


def write(path, se):
    with open(path, "w", newline="\n") as o:
        o.write("SNP A1 A2 freq b se p N\n")
        for j in range(m):
            p = math.erfc(abs(b[j] / se[j]) / math.sqrt(2))
            o.write(f"{names[j]} {a2[j]} {a1[j]} {f[j]:.6g} {b[j]:.8g} {se[j]:.8g} {p:.4g} {N}\n")


def run(tag, ma_path, *extra):
    o = os.path.join(out, tag)
    r = subprocess.run([exe, "--cojo-file", ma_path, "--ld", reg + ".ld", "--ld-z", reg + ".z", "--cojo-slct", "--out", o] + list(extra),
                       capture_output=True, text=True)
    if r.returncode != 0:
        sys.exit(f"fastCOND failed ({tag}):\n{r.stdout[-2000:]}\n{r.stderr[-2000:]}")
    L = [l.split("\t") for l in open(o + ".joint.tsv").read().splitlines()]
    hd = {c: i for i, c in enumerate(L[0])}
    return {r[hd["SNP"]]: (float(r[hd["BETA_J"]]), float(r[hd["SE_J"]]), float(r[hd["N_EFF"]])) for r in L[1:]}


write(os.path.join(out, "ols.ma"), se_ols)
write(os.path.join(out, "score.ma"), se_score)
truth = {names[k1]: beta[k1], names[k2]: beta[k2]}
res = {}
for tag in ("ols", "score"):
    for resve in (False, True):
        key = tag + ("_resve" if resve else "")
        res[key] = run(key, os.path.join(out, tag + ".ma"), *(["--cojo-residual-ve"] if resve else []))
        sel = res[key]
        good = set(sel) == set(truth) and all(abs(sel[s][0] / truth[s] - 1) < 1e-4 for s in truth)
        dev = max(abs(sel[s][0] / truth[s] - 1) for s in truth) if set(sel) == set(truth) else float("nan")
        print(f"{'PASS' if good else 'FAIL'}  {tag} SEs{' --cojo-residual-ve' if resve else ''}: the two causal SNPs, true joint effects "
              f"(selected {len(sel)}; max rel diff {dev:.1e})")
for resve in ("", "_resve"):
    a_, b_ = res["ols" + resve], res["score" + resve]
    same = set(a_) == set(b_) and all(abs(a_[s][1] / b_[s][1] - 1) < 1e-3 for s in a_)
    d = max(abs(a_[s][1] / b_[s][1] - 1) for s in a_) if set(a_) == set(b_) else float("nan")
    print(f"{'PASS' if same else 'FAIL'}  ordinary-regression and score-test SEs give the same joint SEs{' (--cojo-residual-ve)' if resve else ''} "
          f"(max rel diff {d:.1e})")
g = run("score_gcta", os.path.join(out, "score.ma"), "--gcta-compatible")
n1 = g.get(names[k1], (0, 0, float("nan")))[2]
print(f"PASS  for contrast, GCTA's formulas misread score-test SEs ({len(g)} SNPs selected, N_EFF of the strong SNP {n1:.0f} of {N})"
      if n1 < 0.8 * N or names[k1] not in g else f"FAIL  for contrast, GCTA's formulas misread score-test SEs (N_EFF {n1:.0f} of {N})")
