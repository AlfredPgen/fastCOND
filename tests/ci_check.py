"""Self-contained check of a fastCOND binary (numpy only; used by the GitHub workflow before a release).

    python3 tests/ci_check.py FASTCOND [WORKDIR]

Simulates one region (4,000 people, 300 SNPs in LD blocks, 4 causal SNPs, a third of the SNPs reported for allele1),
writes its summary statistics, LD matrix (fastLD's text format) and Z file, runs fastCOND, and checks with numpy:
the joint effects and SEs under GCTA's rules and under the default (exact) conditional SE, the conditional effects,
the per-signal datasets and the variance explained. Exit status 1 unless every value agrees to 1e-5 (relative)."""
import os
import subprocess
import sys

import numpy as np

exe = os.path.abspath(sys.argv[1])
work = os.path.abspath(sys.argv[2] if len(sys.argv) > 2 else "ci_work")
here = os.path.dirname(os.path.abspath(__file__))
os.makedirs(work, exist_ok=True)
rng = np.random.default_rng(2026)
n, m = 4000, 300

# haplotypes from an AR(1) Gaussian process along the SNPs (LD decays with distance; blocks of 50 restart it)
def haplotypes():
    z = np.empty((n, m))
    for j in range(m):
        z[:, j] = rng.normal(size=n) if j % 50 == 0 else 0.92 * z[:, j - 1] + np.sqrt(1 - 0.92 ** 2) * rng.normal(size=n)
    return z
freq = rng.uniform(0.05, 0.5, m)
thr = np.quantile(np.random.default_rng(1).normal(size=200000), 1 - freq)
X = ((haplotypes() > thr) + (haplotypes() > thr)).astype(float)     # count of allele2
keep = X.std(0) > 0
X = X[:, keep]
m = X.shape[1]
causal = [20, 27, 140, 230]
beta = np.array([0.15, -0.10, 0.12, 0.08])
y = X[:, causal] @ beta
y = (y - y.mean()) / y.std() * np.sqrt(0.06) + rng.normal(size=n) * np.sqrt(0.94)

xc = X - X.mean(0)
yc = y - y.mean()
sxx = (xc * xc).sum(0)
b = (xc * yc[:, None]).sum(0) / sxx
se = np.sqrt(((yc * yc).sum() - b * b * sxx) / (n - 2) / sxx)
f2 = X.mean(0) / 2
from math import erfc, sqrt
p = np.array([erfc(abs(t) / sqrt(2)) for t in b / se])
names = [f"1:{1000 + 37 * j}:A:G" for j in range(m)]
flip = rng.random(m) < 0.33
reg = os.path.join(work, "region")
with open(reg + ".ma", "w", newline="\n") as o:   # SNP EA REF EA_FREQ BETA SE P N (EA = allele1 where flipped)
    o.write("SNP EA REF EA_FREQ BETA SE P N\n")
    for j in range(m):
        if flip[j]:
            o.write(f"{names[j]} A G {1 - f2[j]:.6g} {-b[j]:.6g} {se[j]:.6g} {p[j]:.6g} {n}\n")
        else:
            o.write(f"{names[j]} G A {f2[j]:.6g} {b[j]:.6g} {se[j]:.6g} {p[j]:.6g} {n}\n")
with open(reg + ".z", "w", newline="\n") as o:
    o.write("rsid chromosome position allele1 allele2\n")
    for j in range(m):
        o.write(f"{names[j]} 1 {1000 + 37 * j} A G\n")
R = np.corrcoef(X, rowvar=False)
np.fill_diagonal(R, 1.0)
with open(reg + ".ld", "w", newline="\n") as o:
    for i in range(m):
        o.write(" ".join(f"{v:.6g}" for v in R[i]) + " \n")

def run(tag, *extra):
    out = os.path.join(work, tag)
    r = subprocess.run([exe, "--cojo-file", reg + ".ma", "--ld", reg + ".ld", "--ld-z", reg + ".z", "--cojo-slct", "--out", out] + list(extra),
                       capture_output=True, text=True)
    if r.returncode != 0:
        sys.exit(f"fastCOND failed ({tag}):\n{r.stdout[-2000:]}\n{r.stderr[-2000:]}")
    return out

def check(script, *args):
    r = subprocess.run([sys.executable, os.path.join(here, script)] + list(args), capture_output=True, text=True)
    if r.returncode != 0:
        sys.exit(f"{script} failed:\n{r.stdout}\n{r.stderr}")
    return r.stdout.strip().splitlines()

bad = []
def worst(line, *keys):   # the largest of the 'KEY 1.2e-07' numbers in a check's line
    v = []
    for k in keys:
        if k in line:
            v.append(float(line.split(k)[1].split(",")[0].split(";")[0].split()[0].rstrip(")")))
    return max(v)

g = run("gcta_rules", "--gcta-compatible")
out = check("check_formulas.py", reg, g)
print("GCTA's rules:", " | ".join(out))
if worst(out[0], "bJ ", "SE ") > 1e-5 or worst(out[1], "bC ", "SE ") > 1e-5:
    bad.append("GCTA's rules")
d = run("default", "--cojo-signal-cond", "--cojo-cs")
out = check("check_options.py", reg, d, "exact")   # exits 1 (and so stops this check) unless every value agrees to 1e-5
print("default (exact SE):", " | ".join(out))
out = check("check_signals.py", reg, d)
print("signals:", " | ".join(out))
if worst(out[0], "rel diff ", "R2_UNIQUE max rel diff ", "R2_MARGINAL max rel diff ") > 1e-5 or worst(out[1], "SE ") > 1e-5 or worst(out[2], "MAX_R2_CS ") > 1e-5:
    bad.append("signals")
rv = run("resve", "--cojo-residual-ve")
out = check("check_options.py", reg, rv, "exact", "resve")
print("--cojo-residual-ve:", " | ".join(out))
# the SEs of different programs (ordinary regression, score test) must give the same selection and joint effects
st = subprocess.run([sys.executable, os.path.join(here, "check_se_types.py"), reg, exe, os.path.join(work, "se_types")],
                    capture_output=True, text=True)
print("SE types:\n  " + "\n  ".join(st.stdout.strip().splitlines()))
if st.returncode != 0 or "FAIL" in st.stdout or not st.stdout.strip():
    bad.append("SE types")
# synthetic regions for paths real data rarely reaches (backward elimination beside a rare SNP, a candidate refused at
# entry, --cojo-top-SNPs, 'nan', --cojo-gc names, the LD check with nothing selected and past 200 rounds)
ec = subprocess.run([sys.executable, os.path.join(here, "check_edge_cases.py"), exe, os.path.join(work, "edge")], capture_output=True, text=True)
print("edge cases:\n  " + "\n  ".join(ec.stdout.strip().splitlines()))
if ec.returncode != 0 or "FAIL" in ec.stdout or not ec.stdout.strip():
    bad.append("edge cases")
# INFO_LD: an --ld-freq file with an info column, as fastLD 1.2.0 writes it, carried into every output
fq = os.path.join(work, "info.freq")
with open(fq, "w", newline="\n") as o:
    o.write("rsid allele1 allele2 allele2_freq info\n")
    for j in range(m):
        o.write(f"{names[j]} A G {f2[j]:.6g} {0.3 + 0.7 * ((j * 37) % 101) / 100:.6g}\n")
inf = run("info", "--ld-freq", fq, "--cojo-signal-cond", "--cojo-cs")
out = check("check_info.py", fq, inf)
print("INFO_LD:", " | ".join(out))
if not out or " 0 mismatches" not in out[-1]:
    bad.append("INFO_LD")
sel = [l.split("\t")[0] for l in open(d + ".joint.tsv").read().splitlines()[1:]]
print(f"selected {len(sel)}: {' '.join(sel)} (causal {' '.join(names[c] for c in causal)})")
if not sel:
    bad.append("no SNP selected")
if bad:
    sys.exit("FAILED: " + ", ".join(bad))
print("all checks passed")
