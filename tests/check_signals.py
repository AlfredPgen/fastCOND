"""numpy check of fastCOND's signal outputs (simulated data): the joint variance explained, and each signal's
conditional dataset (every SNP given the other signals, exact joint-model form) at 20 SNPs.

    python -P tests/check_signals.py REGION RUN"""
import sys
import numpy as np

reg, run = sys.argv[1], sys.argv[2]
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
u, c2 = N * h * se ** 2, (b / se) ** 2   # fastCOND's model: Vp from the SNPs without association, D from each SE
Vp = np.median(u[c2 <= 2] if (c2 <= 2).sum() >= 50 else u[np.argsort(c2, kind="stable")[:50]])
st = h * b ** 2 >= 0.02 * Vp              # the kind of SE: score test unless the strong SNPs say ordinary regression
ols = bool(st.any()) and abs(np.log(np.median((u[st] + h[st] * b[st] ** 2) / Vp))) < abs(np.log(np.median(u[st] / Vp)))
D = Vp / (se ** 2 + (b ** 2 / (N - 2) if ols else 0))
def BN(a_, c_):
    return np.array([[D[i] if i == j else Rs[i, j] * np.sqrt(D[i] * D[j]) * min(N[i], N[j]) / np.sqrt(N[i] * N[j]) for j in c_] for i in a_])
L = [l.split("\t") for l in open(run + ".signals.tsv").read().splitlines()]
sig = [idx[r[L[0].index("SNP")]] for r in L[1:]]
bJ = np.linalg.solve(BN(sig, sig), D[sig] * b[sig])
C = Rs[np.ix_(sig, sig)] * np.sqrt(np.outer(h[sig], h[sig]))
r2 = bJ @ C @ bJ / Vp
log = open(run + ".log").read()
got = float(log.split("Variance explained jointly")[1].split()[0])
# each signal's R2_UNIQUE: the joint R2 lost when it is dropped and the others are refitted (cov(x, y) = C bJ)
def r2_of(o):
    if not o:
        return 0.0
    cy = (C @ bJ)[o]
    return cy @ np.linalg.solve(C[np.ix_(o, o)], cy) / Vp
uq = np.array([r2 - r2_of([x for x in range(len(sig)) if x != k]) for k in range(len(sig))])
gu = np.array([float(r[L[0].index("R2_UNIQUE")]) for r in L[1:]])
gm = np.array([float(r[L[0].index("R2_MARGINAL")]) for r in L[1:]])
mg = h[sig] * b[sig] ** 2 / Vp                  # each signal SNP alone
print(f"joint R2: numpy {r2:.6g}, fastCOND {got:.6g}, rel diff {abs(got / r2 - 1):.1e}; R2_UNIQUE max rel diff {np.max(np.abs(gu / uq - 1)):.1e}; "
      f"R2_MARGINAL max rel diff {np.max(np.abs(gm / mg - 1)):.1e}")
worst = 0.0
for k, s in enumerate(sig):
    given = [x for x in sig if x != s]
    T = [l.split("\t") for l in open(f"{run}.signal{k + 1}.tsv").read().splitlines()]
    cb, cse, rows = T[0].index("BETA"), T[0].index("SE"), T[1:]
    BNi = np.linalg.inv(BN(given, given)) if given else None
    bg = BNi @ (D[given] * b[given]) if given else None
    for r in rows[:: max(1, len(rows) // 20)]:
        if r[cb] == "NA":
            continue
        j = idx[r[0]]
        zn = BN([j], given)[0] if given else np.zeros(0)
        nu = D[j] * b[j] - (zn @ bg if given else 0)
        den = D[j] - (zn @ BNi @ zn if given else 0)
        worst = max(worst, abs(float(r[cb]) / (nu / den) - 1) if abs(nu / den) > 1e-6 else 0, abs(float(r[cse]) / np.sqrt(Vp / den) - 1))
print(f"signal datasets: max rel diff of BETA and SE {worst:.1e}")
# the credible sets: each SNP's r^2 and partial r^2 (given the other signals) with its signal SNP, and each set's
# largest r^2 with another set
cs = [l.split("\t") for l in open(run + ".cs.tsv").read().splitlines()]
hc = {c: i for i, c in enumerate(cs[0])}
mem, dcs = {}, 0.0
for r in cs[1:]:
    k, j = int(r[hc["SIGNAL"]]) - 1, idx[r[hc["SNP"]]]
    sk = sig[k]
    mem.setdefault(k, []).append(j)
    G = [x for x in sig if x != sk]
    p2 = Rs[j, sk] ** 2
    if G:
        RG = Rs[np.ix_(G, G)]
        rj, rk = Rs[j, G], Rs[sk, G]
        p2 = (Rs[j, sk] - rj @ np.linalg.solve(RG, rk)) ** 2 / ((1 - rj @ np.linalg.solve(RG, rj)) * (1 - rk @ np.linalg.solve(RG, rk)))
    dcs = max(dcs, abs(float(r[hc["R2_WITH_SIGNAL"]]) - Rs[j, sk] ** 2), abs(float(r[hc["PARTIAL_R2_WITH_SIGNAL"]]) - p2))
for k in range(len(sig)):
    others = [l for l in mem if l != k]
    if k in mem and others:
        mx = max(Rs[i, j] ** 2 for l in others for i in mem[k] for j in mem[l])
        dcs = max(dcs, abs(float(L[1 + k][L[0].index("MAX_R2_CS")]) - mx))
print(f"credible sets: max abs diff of R2_WITH_SIGNAL, PARTIAL_R2_WITH_SIGNAL and MAX_R2_CS {dcs:.1e}")
