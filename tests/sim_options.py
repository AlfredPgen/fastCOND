"""Simulation for fastCOND's options (simulated genotypes only): which conditional SE and residual variance to use.

    python -P tests/sim_options.py --geno DIR --reps 40 --out out/sim

Each replicate: a 2-Mb region of a simulated chromosome (DIR/test.chrNN.bed, .bim, .fam; 20,000 people), 2 to 6 causal SNPs (some pairs in moderate LD), a phenotype whose
causal SNPs explain 3% of the variance; the GWAS on people 0-9,999; the LD from the same people (in sample) or from
people 10,000-19,999 (a reference panel). fastCOND is run in several settings:
  selection   --cojo-slct: causal signals found (a selected SNP with r^2 >= 0.8 to a causal SNP) and false ones
              (selected SNPs with r^2 < 0.5 to every causal SNP)
  calibration --cojo-cond on the true causal SNPs: every other SNP is then null; the mean conditional chi-square and
              the share below p 0.05, for SNPs with r^2 < 0.8 to every causal SNP
Writes OUT.tsv (one row per replicate and setting) and prints the means."""
import argparse, os, subprocess, sys
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("--geno", help="folder with the PLINK files test.chrNN.bed, .bim, .fam")
ap.add_argument("--reuse", action="store_true", help="reuse the inputs already in OUT_work: only fastCOND runs again")
ap.add_argument("--exe", default=os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                                              "fastCOND.exe" if os.name == "nt" else "fastCOND"))
ap.add_argument("--reps", type=int, default=40)
ap.add_argument("--seed", type=int, default=2026)
ap.add_argument("--out", required=True)
a = ap.parse_args()
if not a.reuse and not a.geno:
    sys.exit("--geno is required (or --reuse)")
rng = np.random.default_rng(a.seed)
work = a.out + "_work"
os.makedirs(work, exist_ok=True)

SETTINGS = [  # name, LD sample, fastCOND options (the exact SE is the default; --gcta-compatible gives GCTA's rules)
    ("gcta_default", "in", ["--gcta-compatible"]),
    ("exact", "in", []),
    ("exact_resve", "in", ["--cojo-residual-ve"]),
    ("ref_gcta_default", "ref", ["--gcta-compatible"]),
    ("ref_exact", "ref", []),
    ("ref_exact_ridge", "ref", ["--ld-ridge", "0.02"]),
]
cache = {}

def chrom(c):
    if c not in cache:
        pre = os.path.join(a.geno, f"test.chr{c:02d}")
        bim = [l.split() for l in open(pre + ".bim")]
        n = sum(1 for _ in open(pre + ".fam"))
        raw = np.fromfile(pre + ".bed", dtype=np.uint8)[3:].reshape(len(bim), (n + 3) // 4)
        cache.clear()
        cache[c] = (bim, n, raw)
    return cache[c]

def region(c, start):
    bim, n, raw = chrom(c)
    sel = [j for j, b in enumerate(bim) if start <= int(b[3]) < start + 2_000_000]
    blk = raw[sel]
    codes = np.unpackbits(blk[:, :, None], axis=2, bitorder="little").reshape(len(sel), blk.shape[1], 4, 2)
    codes = (codes[..., 0] + 2 * codes[..., 1]).reshape(len(sel), -1)[:, :n]
    X = np.array([0.0, np.nan, 1.0, 2.0])[codes].T
    ok = ~np.isnan(X).any(0)
    f = np.nanmean(X, 0) / 2
    ok &= np.minimum(f, 1 - f) >= 0.02
    return X[:, ok], [bim[j] for j, k in zip(sel, ok) if k]

def write_inputs(tag, X, snps, y, ga, la):
    """GWAS on people ga, LD from people la"""
    Xg, yg = X[ga], y[ga]
    xc = Xg - Xg.mean(0); yc = yg - yg.mean()
    sxx = (xc * xc).sum(0)
    b = (xc * yc[:, None]).sum(0) / sxx
    se = np.sqrt(((yc * yc).sum() - b * b * sxx) / (len(ga) - 2) / sxx)
    f = Xg.mean(0) / 2
    with open(f"{work}/{tag}.ma", "w", newline="\n") as o:
        o.write("SNP A1 A2 freq b se p N\n")
        for j, s in enumerate(snps):
            o.write(f"{s[1]} {s[5]} {s[4]} {f[j]:.6g} {b[j]:.6g} {se[j]:.6g} 1 {len(ga)}\n")
    with open(f"{work}/{tag}.z", "w", newline="\n") as o:
        o.write("rsid chromosome position allele1 allele2\n")
        for s in snps:
            o.write(f"{s[1]} {s[0]} {s[3]} {s[4]} {s[5]}\n")
    for nm, people in (("in", ga), ("ref", la)):
        Xl = X[people]
        Xs = (Xl - Xl.mean(0)) / Xl.std(0)
        R = Xs.T @ Xs / len(people)
        np.fill_diagonal(R, 1.0)
        np.savetxt(f"{work}/{tag}.{nm}.ld", R, fmt="%.6g")
    return b / se

def run(tag, ld, opts, mode, extra):
    out = f"{work}/{tag}.{mode}"
    cmd = [a.exe, "--cojo-file", f"{work}/{tag}.ma", "--ld", f"{work}/{tag}.{ld}.ld", "--ld-z", f"{work}/{tag}.z", "--out", out] + opts + extra
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        return None
    return out

def simulate(rep, tag):
    """a new replicate (region, causal SNPs, phenotype, inputs); returns what the scoring needs"""
    c = 1 + rep % 12
    start = int(rng.integers(0, 8_000_000))
    X, snps = region(c, start)
    n_people, m = X.shape
    Xs = (X - X.mean(0)) / X.std(0)
    # causal: k clusters; in each, one SNP and possibly a second in moderate LD with it
    k = int(rng.integers(2, 7))
    causal = []
    for c0 in rng.choice(m, size=(k + 1) // 2, replace=False):
        causal.append(int(c0))
        if len(causal) < k:
            near = [j for j in range(max(0, c0 - 80), min(m, c0 + 80)) if j != c0 and 0.1 < np.mean(Xs[:, c0] * Xs[:, j]) ** 2 < 0.6]
            if near:
                causal.append(int(rng.choice(near)))
    causal = sorted(set(causal))
    beta = rng.normal(size=len(causal))
    g = Xs[:, causal] @ beta
    g *= np.sqrt(0.03 / g.var())
    y = g + rng.normal(size=n_people) * np.sqrt(0.97)
    ga, la = np.arange(0, n_people // 2), np.arange(n_people // 2, n_people)
    write_inputs(tag, X, snps, y, ga, la)
    Rin = (Xs[ga].T @ Xs[ga]) / len(ga)
    with open(f"{work}/{tag}.causal", "w", newline="\n") as o:
        o.write("\n".join(snps[j][1] for j in causal) + "\n")
    return c, start, m, causal, Rin[:, causal] ** 2, {s[1]: j for j, s in enumerate(snps)}   # r2c: m x causal

rows = []
for rep in range(a.reps):
    tag = f"r{rep:03d}"
    if a.reuse and os.path.exists(f"{work}/{tag}.causal"):
        z = [l.split() for l in open(f"{work}/{tag}.z").read().splitlines()[1:]]   # rsid chromosome position allele1 allele2
        ids = {r[0]: j for j, r in enumerate(z)}
        causal = [ids[l.strip()] for l in open(f"{work}/{tag}.causal") if l.strip()]
        r2c = np.loadtxt(f"{work}/{tag}.in.ld")[:, causal] ** 2
        c, start, m = int(z[0][1]), int(z[0][2]), len(z)
    else:
        c, start, m, causal, r2c, ids = simulate(rep, tag)
    for name, ld, opts in SETTINGS:
        rec = {"rep": rep, "setting": name, "m": m, "n_causal": len(causal)}
        out = run(tag, ld, opts, "slct_" + name, ["--cojo-slct"])
        if out and os.path.exists(out + ".joint.tsv"):
            sel = [ids[l.split("\t")[0]] for l in open(out + ".joint.tsv").read().splitlines()[1:]]
        else:
            sel = []
        found = int(sum((r2c[sel, q] >= 0.8).any() for q in range(len(causal)))) if sel else 0
        false = int(sum(r2c[j].max() < 0.5 for j in sel))
        rec.update(selected=len(sel), found=found, false=false)
        out = run(tag, ld, opts, "cond_" + name, ["--cojo-cond", f"{work}/{tag}.causal"])
        chis, n05 = [], 0
        if out and os.path.exists(out + ".cond.tsv"):
            T = open(out + ".cond.tsv").read().splitlines()
            hc = T[0].split("\t")
            cb, cs, cp = hc.index("BETA_C"), hc.index("SE_C"), hc.index("P_C")
            for l in T[1:]:
                w = l.split("\t")
                if w[cb] == "NA":
                    continue
                j = ids[w[0]]
                if r2c[j].max() >= 0.8:
                    continue
                z = float(w[cb]) / float(w[cs])
                chis.append(z * z)
                n05 += float(w[cp]) < 0.05
        rec.update(null_snps=len(chis), mean_chisq=float(np.mean(chis)) if chis else float("nan"), p05=n05 / max(1, len(chis)))
        rows.append(rec)
    print(f"rep {rep + 1}/{a.reps}: chr{c} {start}, {m} SNPs, {len(causal)} causal", flush=True)

keys = ["rep", "setting", "m", "n_causal", "selected", "found", "false", "null_snps", "mean_chisq", "p05"]
with open(a.out + ".tsv", "w", newline="\n") as o:
    o.write("\t".join(keys) + "\n")
    for r in rows:
        o.write("\t".join(str(r[k]) for k in keys) + "\n")
print("\nsetting              causal  found  false  mean null chi2  p<0.05 (null)")
for name, _, _ in SETTINGS:
    rs = [r for r in rows if r["setting"] == name]
    print(f"{name:20s} {np.mean([r['n_causal'] for r in rs]):6.2f} {np.mean([r['found'] for r in rs]):6.2f} {np.mean([r['false'] for r in rs]):6.2f}"
          f" {np.nanmean([r['mean_chisq'] for r in rs]):14.3f} {np.mean([r['p05'] for r in rs]):14.3f}")
