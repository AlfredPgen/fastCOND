"""Simulated test data for fastCOND (from simulated genotypes; nothing real).

    python -P tests/make_test_region.py --geno DIR --chr 1 --start 2000000 --end 2600000 --out testdata/r600k

From PLINK files of simulated genotypes (DIR/test.chrNN.bed, .bim, .fam) it writes, for one region:
  OUT.ma          GCTA-format summary statistics (SNP A1 A2 freq b se p N); about 30% of SNPs reported for allele1,
                  so that the tool must align them to the LD matrix
  OUT.bcor        the LD matrix as fastLD writes it (BCOR v1.1, 4-byte values, sign of the Z file's allele2)
  OUT.ld, OUT.z   the same matrix as text (6 significant digits, trailing space) and its Z file
  OUT.bed/bim/fam the region's genotypes (for GCTA on the cluster)
  OUT.truth       the causal SNPs and their effects
The phenotype: a few causal SNPs, some in moderate LD with each other, plus noise; marginal linear regression."""
import argparse, os, struct, sys
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("--geno", required=True, help="folder with the PLINK files test.chrNN.bed, .bim, .fam")
ap.add_argument("--chr", type=int, default=1)
ap.add_argument("--start", type=int, default=2_000_000)
ap.add_argument("--end", type=int, default=4_000_000)
ap.add_argument("--causal", type=int, default=6)
ap.add_argument("--h2", type=float, default=0.03, help="variance explained by the causal SNPs together")
ap.add_argument("--min-maf", type=float, default=0.01)
ap.add_argument("--seed", type=int, default=11)
ap.add_argument("--no-text", action="store_true", help="skip the text matrix (large regions)")
ap.add_argument("--out", required=True)
a = ap.parse_args()
rng = np.random.default_rng(a.seed)

pre = os.path.join(a.geno, f"test.chr{a.chr:02d}")
bim = [l.split() for l in open(pre + ".bim")]
fam = open(pre + ".fam").read().splitlines()
n = len(fam)
nb = (n + 3) // 4
sel = [j for j, b in enumerate(bim) if a.start <= int(b[3]) < a.end]
if not sel:
    sys.exit("no SNP in the region")
raw = np.fromfile(pre + ".bed", dtype=np.uint8)
if raw[:3].tolist() != [0x6C, 0x1B, 0x01]:
    sys.exit("not a SNP-major .bed")
blk = raw[3:].reshape(len(bim), nb)[sel]                      # SNP-major blocks of the region
# 2-bit codes -> count of allele2 (.bim column 6): 00 -> 0, 10 -> 1, 11 -> 2, 01 -> missing
codes = np.unpackbits(blk[:, :, None], axis=2, bitorder="little").reshape(len(sel), nb, 4, 2)
codes = (codes[..., 0] + 2 * codes[..., 1]).reshape(len(sel), nb * 4)[:, :n]
lut = np.array([0.0, np.nan, 1.0, 2.0])
X = lut[codes].T                                              # n x m, dosage of allele2
miss = np.isnan(X).any(axis=0)
f = np.nanmean(X, axis=0) / 2
keep = (~miss) & (np.minimum(f, 1 - f) >= a.min_maf)
X = X[:, keep]
f = f[keep]
snps = [bim[j] for j, k in zip(sel, keep) if k]
m = X.shape[1]
print(f"region chr{a.chr}:{a.start}-{a.end}: {len(sel)} SNPs, {m} kept (MAF >= {a.min_maf}, no missing); {n} people", flush=True)

# causal SNPs: spread over the region, the second of each pair close to the first (moderate LD)
Xs = (X - X.mean(0)) / X.std(0)
causal = []
starts = rng.choice(m, size=(a.causal + 1) // 2, replace=False)
for c in starts:
    causal.append(int(c))
    if len(causal) < a.causal:
        near = [j for j in range(max(0, c - 60), min(m, c + 60)) if j != c and 0.1 < np.mean(Xs[:, c] * Xs[:, j]) ** 2 < 0.5]
        causal.append(int(rng.choice(near)) if near else int(rng.integers(m)))
causal = sorted(set(causal))
beta = rng.normal(size=len(causal))
g = Xs[:, causal] @ beta
g *= np.sqrt(a.h2 / g.var())
y = g + rng.normal(size=n) * np.sqrt(1 - a.h2)

# marginal regressions of y on each SNP's allele2 dosage
xc = X - X.mean(0)
yc = y - y.mean()
sxx = (xc * xc).sum(0)
b = (xc * yc[:, None]).sum(0) / sxx
resid = (yc * yc).sum() - b * b * sxx
se = np.sqrt(resid / (n - 2) / sxx)
from math import erfc, sqrt
p = np.array([erfc(abs(z) / sqrt(2)) for z in b / se])

# summary statistics, about 30% reported for allele1 (b negated, frequency 1 - f)
flip = rng.random(m) < 0.3
with open(a.out + ".ma", "w", newline="\n") as o:
    o.write("SNP A1 A2 freq b se p N\n")
    for j, s in enumerate(snps):
        a1, a2 = s[4], s[5]
        if flip[j]:
            o.write(f"{s[1]} {a1} {a2} {1 - f[j]:.6g} {-b[j]:.6g} {se[j]:.6g} {p[j]:.4g} {n}\n")
        else:
            o.write(f"{s[1]} {a2} {a1} {f[j]:.6g} {b[j]:.6g} {se[j]:.6g} {p[j]:.4g} {n}\n")
with open(a.out + ".truth", "w", newline="\n") as o:
    o.write("SNP bp beta_std z_marginal\n")
    for c, bt in zip(causal, beta * np.sqrt(a.h2 / (Xs[:, causal] @ beta).var())):
        o.write(f"{snps[c][1]} {snps[c][3]} {bt:.6g} {b[c] / se[c]:.4g}\n")

# LD: correlations of the allele2 dosages, in-sample
R = (Xs.T @ Xs) / n
np.fill_diagonal(R, 1.0)
with open(a.out + ".z", "w", newline="\n") as o:
    o.write("rsid chromosome position allele1 allele2\n")
    for s in snps:
        o.write(f"{s[1]} {s[0]} {s[3]} {s[4]} {s[5]}\n")
if not a.no_text:
    with open(a.out + ".ld", "w", newline="\n") as o:
        for i in range(m):
            o.write(" ".join(f"{v:.6g}" for v in R[i]) + " \n")

# BCOR v1.1 with 4-byte values (fastLD's "medium"): header, SNP records, the strict lower triangle by column
meta = bytearray()
for i, s in enumerate(snps):
    rec = struct.pack("<I", i) + struct.pack("<H", len(s[1])) + s[1].encode() + struct.pack("<I", int(s[3])) \
        + struct.pack("<H", len(s[0])) + s[0].encode() + struct.pack("<I", len(s[4])) + s[4].encode() \
        + struct.pack("<I", len(s[5])) + s[5].encode()
    meta += struct.pack("<I", len(rec)) + rec
off = 32 + len(meta)
vals = []
scale = 2.0 ** 30
for x in range(m - 1):
    v = np.floor((R[x + 1:, x] + 1.0) * scale)
    vals.append(np.clip(v, 0, 2 ** 31).astype("<u4").tobytes())
body = b"".join(vals)
size = off + len(body)
with open(a.out + ".bcor", "wb") as o:
    o.write(b"bcor1.1" + struct.pack("<Q", size) + struct.pack("<I", n) + struct.pack("<I", m) + struct.pack("<B", 1) + struct.pack("<Q", off))
    o.write(meta)
    o.write(body)

# the region's PLINK files (allele codes as in the input), for GCTA
kept = [j for j, k in zip(sel, keep) if k]
with open(a.out + ".bed", "wb") as o:
    o.write(bytes([0x6C, 0x1B, 0x01]))
    o.write(raw[3:].reshape(len(bim), nb)[kept].tobytes())
with open(a.out + ".bim", "w", newline="\n") as o:
    for s in snps:
        o.write("\t".join(s) + "\n")
with open(a.out + ".fam", "w", newline="\n") as o:
    o.write("\n".join(fam) + "\n")
print(f"causal SNPs: {len(causal)}; max |z| {np.abs(b / se).max():.1f}; files {a.out}.(ma, bcor, z{', ld' if not a.no_text else ''}, bed/bim/fam, truth)")
