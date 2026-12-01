"""numpy check of fastCOND's joint and conditional numbers (simulated data), in its own model or GCTA's.

    python -P tests/check_options.py REGION RUN [exact] [resve]

The selected set is read from RUN.joint.tsv.
- With 'exact' (fastCOND's default): the phenotypic variance is the median of N h se^2 over the SNPs with chi-square
  <= 2 (the 50 weakest when fewer); each SNP's information D_j = Vp / se_j^2 for score-test SEs, Vp / (se_j^2 + b_j^2 /
  (N_j - 2)) for an ordinary regression's (the kind whose N h se^2 / Vp, without or with h b^2 added, is nearer 1 at
  the SNPs with h b^2 >= 0.02 Vp; score without such SNPs); the cross term r_ij sqrt(D_i D_j) min(N_i, N_j) /
  sqrt(N_i N_j); the conditional effect of SNP j the joint-model effect nu_j / (D_j - Z_N,j' B_N^-1 Z_N,j),
  nu_j = D_j b_j - Z_N,j' bJ, with SE sqrt(Ve / (D_j - Z_N,j' B_N^-1 Z_N,j)).
- Without it (--gcta-compatible), GCTA's: Vp = median h (N se^2 + N b^2 / (N - 1)), N* = (Vp - h b^2) / (h se^2) + 1,
  the cross term r_ij min(N*_i, N*_j) sqrt(h_i h_j), the conditional effect b_j - Z_N,j' bJ / D_j with SE sqrt(Ve / D_j).
- With 'resve', the residual variance after the k selected SNPs, d the median effective N of them: fastCOND's
  ((d - 1) Vp - sum_k D_k bJ_k b_k) / (d - 1 - k), and each selected SNP's joint SE with the residual variance of the
  model without it; GCTA's ((d - 1) Vp - sum_k D_k bJ_k b_k) / (d - k) for all. Else Ve = Vp."""
import sys
import numpy as np

reg, run = sys.argv[1], sys.argv[2]
exact, resve = "exact" in sys.argv[3:], "resve" in sys.argv[3:]
ma = [l.split() for l in open(reg + ".ma").read().splitlines()[1:]]
z = [l.split() for l in open(reg + ".z").read().splitlines()[1:]]
R = np.loadtxt(reg + ".ld")
idx = {r[0]: i for i, r in enumerate(z)}
m = len(z)
sign = np.ones(m); f = np.zeros(m); b = np.zeros(m); se = np.zeros(m); N = np.zeros(m)
for r in ma:
    i = idx[r[0]]
    sign[i] = 1 if r[1] == z[i][4] else -1
    f[i], b[i], se[i], N[i] = float(r[3]), float(r[4]), float(r[5]), float(r[7])
Rs = R * np.outer(sign, sign)
h = 2 * f * (1 - f)
if exact:
    u, c2 = N * h * se ** 2, (b / se) ** 2
    u0 = u[c2 <= 2] if (c2 <= 2).sum() >= 50 else u[np.argsort(c2, kind="stable")[:50]]
    Vp = np.median(u0)
    st = h * b ** 2 >= 0.02 * Vp
    ols = bool(st.any()) and abs(np.log(np.median((u[st] + h[st] * b[st] ** 2) / Vp))) < abs(np.log(np.median(u[st] / Vp)))
    Nd = Vp / (h * (se ** 2 + (b ** 2 / (N - 2) if ols else 0)))
else:
    Vp = np.median(h * N * se ** 2 + h * b ** 2 * N / (N - 1))
    Nd = (Vp - h * b ** 2) / (h * se ** 2) + 1
D = h * Nd
def BN(a_, c_):
    if exact:
        return np.array([[D[i] if i == j else Rs[i, j] * np.sqrt(D[i] * D[j]) * min(N[i], N[j]) / np.sqrt(N[i] * N[j]) for j in c_] for i in a_])
    return np.array([[D[i] if i == j else Rs[i, j] * min(Nd[i], Nd[j]) * np.sqrt(h[i] * h[j]) for j in c_] for i in a_])
def table(p):   # header -> column index, rows
    L = [l.split("\t") for l in open(p).read().splitlines()]
    return {c: i for i, c in enumerate(L[0])}, L[1:]
hj, jma = table(run + ".joint.tsv")
S = [idx[r[hj["SNP"]]] for r in jma]
BNi = np.linalg.inv(BN(S, S))
bJ = BNi @ (D[S] * b[S])
Ve = Vp
seJ = np.sqrt(Ve * np.diag(BNi))
if resve:
    d, k, ss = np.median(Nd[S]), len(S), np.sum(D[S] * bJ * b[S])
    Ve = ((d - 1) * Vp - ss) / ((d - 1 - k) if exact else (d - k))
    seJ = np.sqrt(Ve * np.diag(BNi))
    if exact:   # each selected SNP against the residual variance of the model without it
        seJ = np.sqrt(np.array([((d - 1) * Vp - (ss - bJ[i] ** 2 / BNi[i, i])) / (d - k) for i in range(k)]) * np.diag(BNi))
gb = np.array([float(r[hj["BETA_J"]]) for r in jma]); gs = np.array([float(r[hj["SE_J"]]) for r in jma])
from math import erfc, sqrt
def pdiff(got, z):   # relative difference of a printed p-value from the p of z (both underflowing to 0: none)
    want = erfc(abs(z) / sqrt(2))
    return 0.0 if want == 0 and float(got) == 0 else abs(float(got) / want - 1)
gp = [r[hj["P_J"]] for r in jma]
dpJ = max(pdiff(gp[k], bJ[k] / seJ[k]) for k in range(len(S)))
print(f"joint ({len(S)} SNPs, Ve {Ve:.6g}): max rel diff bJ {np.max(np.abs(gb / bJ - 1)):.1e}, SE {np.max(np.abs(gs / seJ - 1)):.1e}, P {dpJ:.1e}")
db, ds, dp = [0.0], [0.0], [0.0]
hc, cma = table(run + ".cond.tsv")
for r in cma:
    if r[hc["BETA_C"]] == "NA":
        continue
    j = idx[r[hc["SNP"]]]
    zn = BN([j], S)[0]
    nu = D[j] * b[j] - zn @ bJ
    den = D[j] - zn @ BNi @ zn if exact else D[j]
    bc, sc = nu / den, np.sqrt(Ve / den)
    if abs(bc / sc) > 1:   # relative differences of near-zero effects say nothing
        db.append(abs(float(r[hc["BETA_C"]]) / bc - 1))
    ds.append(abs(float(r[hc["SE_C"]]) / sc - 1))
    dp.append(pdiff(r[hc["P_C"]], bc / sc))
print(f"conditional: max rel diff bC (|z| > 1) {max(db):.1e}, SE {max(ds):.1e}, P {max(dp):.1e}")
worst = max(np.max(np.abs(gb / bJ - 1)), np.max(np.abs(gs / seJ - 1)), dpJ, max(db), max(ds), max(dp))
sys.exit(0 if worst < 1e-5 else 1)
