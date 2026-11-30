"""Independent check of fastCOND's numbers with numpy (the COJO formulas written out directly, GCTA 1.94.1's form).

    python -P tests/check_formulas.py testdata/r600k out/t_fast [out/t_bcor]

Reads OUT.ma, OUT.ld and OUT.z of a test region and fastCOND's .jma.cojo and .cma.cojo; recomputes bJ, its SE and the
conditional bC and SE of every remaining SNP from the selected set; prints the largest relative differences."""
import sys
import numpy as np

reg, run = sys.argv[1], sys.argv[2]
ma = [l.split() for l in open(reg + ".ma").read().splitlines()[1:]]
z = [l.split() for l in open(reg + ".z").read().splitlines()[1:]]
R = np.loadtxt(reg + ".ld")
idx = {r[0]: i for i, r in enumerate(z)}
m = len(z)
sign = np.ones(m)
f = np.zeros(m); b = np.zeros(m); se = np.zeros(m); N = np.zeros(m)
for r in ma:
    i = idx[r[0]]
    sign[i] = 1 if r[1] == z[i][4] else -1
    f[i], b[i], se[i], N[i] = float(r[3]), float(r[4]), float(r[5]), float(r[7])
Rs = R * np.outer(sign, sign)
h = 2 * f * (1 - f)
vp_all = h * N * se ** 2 + h * b ** 2 * N / (N - 1)
Vp = np.median(vp_all)
Nd = (Vp - h * b ** 2) / (h * se ** 2) + 1
D = h * Nd
names = [r[0] for r in z]

jma = [l.split("\t") for l in open(run + ".jma.cojo").read().splitlines()[1:]]
S = [idx[r[1]] for r in jma]
k = len(S)
BN = np.empty((k, k))
for a_, i in enumerate(S):
    for c_, j in enumerate(S):
        BN[a_, c_] = D[i] if i == j else Rs[i, j] * min(Nd[i], Nd[j]) * np.sqrt(h[i] * h[j])
BNi = np.linalg.inv(BN)
bJ = BNi @ (D[S] * b[S])
seJ = np.sqrt(Vp * np.diag(BNi))
got_bJ = np.array([float(r[10]) for r in jma]); got_seJ = np.array([float(r[11]) for r in jma])
print(f"joint: {k} SNPs; max rel diff bJ {np.max(np.abs(got_bJ / bJ - 1)):.2e}, SE {np.max(np.abs(got_seJ / seJ - 1)):.2e}")

cma = [l.split("\t") for l in open(run + ".cma.cojo").read().splitlines()[1:]]
db, ds, na = [], [], 0
for r in cma:
    j = idx[r[1]]
    if r[10] == "NA":
        na += 1
        continue
    ZN = np.array([Rs[i, j] * min(Nd[i], Nd[j]) * np.sqrt(h[i] * h[j]) for i in S])
    bC = b[j] - ZN @ bJ / D[j]
    sC = np.sqrt(Vp / D[j])
    if abs(bC) > 1e-12:
        db.append(abs(float(r[10]) / bC - 1))
    ds.append(abs(float(r[11]) / sC - 1))
print(f"conditional: {len(cma)} SNPs ({na} NA); max rel diff bC {max(db):.2e} (median {np.median(db):.1e}), SE {max(ds):.2e}")
if len(sys.argv) > 3:
    other = sys.argv[3]
    a = {r[1]: r for r in jma}
    o = {l.split('\t')[1]: l.split('\t') for l in open(other + ".jma.cojo").read().splitlines()[1:]}
    print("selected sets equal:", set(a) == set(o))
    for key in a:
        if key in o:
            print(f"  {key}: bJ {a[key][10]} vs {o[key][10]}, pJ {a[key][12]} vs {o[key][12]}")
