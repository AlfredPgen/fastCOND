"""Large simulated loci for timing fastCOND (from simulated genotypes; nothing real).

    python -P tests/make_perf_loci.py --geno DIR --fastld FASTLD --out testdata/perf [--effects strong]

DIR holds simulated genotypes of two chromosomes as PLINK files and BGEN files of the same people
(test.chr01.bed/.bim/.fam/.bgen/.bgen.bgi, test.chr02.*, test.sample). One phenotype is simulated for both chromosomes
(a few causal SNPs each, some in LD), every SNP with MAF >= 0.0005 is tested by linear regression, and fastLD computes
the LD of the same people. Written to OUT:
  c1.tsv, c1.z, c1.bcor, c1.bcor.freq, c1.ld.gz, c1.ld    chromosome 1 as one locus
  c12.tsv, c12.bcor, c12.freq                             both chromosomes as one locus twice the size: chromosome 2
                                                          renamed to chromosome 1 at positions + 10 Mb, its LD with
                                                          chromosome 1 written as 0
  truth.txt                                               the causal SNPs and their effects
--effects weak (default): signals of z 8 to 10, with credible sets of tens of SNPs; strong: one SNP explaining 8%
and many secondary signals around it."""
import argparse
import os
import sqlite3
import struct
import subprocess

import numpy as np
from scipy.special import erfc

ap = argparse.ArgumentParser()
ap.add_argument("--geno", required=True)
ap.add_argument("--fastld", required=True)
ap.add_argument("--out", required=True)
ap.add_argument("--effects", choices=["weak", "strong"], default="weak")
ap.add_argument("--threads", type=int, default=8)
a = ap.parse_args()
out = os.path.abspath(a.out)
os.makedirs(out, exist_ok=True)
n = sum(1 for _ in open(os.path.join(a.geno, "test.chr01.fam")))
nb = (n + 3) // 4
rng = np.random.default_rng(7)
LUT = np.array([0.0, np.nan, 1.0, 2.0], dtype=np.float32)   # bed codes -> count of the .bim's column-6 allele


def bed_chunks(c, cols=None, chunk=1024):
    pre = os.path.join(a.geno, f"test.chr{c:02d}")
    m = sum(1 for _ in open(pre + ".bim"))
    mm = np.memmap(pre + ".bed", dtype=np.uint8, mode="r", offset=3, shape=(m, nb))
    idx = np.arange(m) if cols is None else np.asarray(cols)
    for s in range(0, len(idx), chunk):
        sel = idx[s:s + chunk]
        bits = np.unpackbits(np.asarray(mm[sel])[:, :, None], axis=2, bitorder="little").reshape(len(sel), nb, 4, 2)
        codes = (bits[..., 0] + 2 * bits[..., 1]).reshape(len(sel), nb * 4)[:, :n]
        yield sel, LUT[codes].T                                  # n x len(sel)


info = {}
for c in (1, 2):
    db = sqlite3.connect(os.path.join(a.geno, f"test.chr{c:02d}.bgen.bgi"))
    v = db.execute("SELECT chromosome, position, rsid, allele1, allele2 FROM Variant ORDER BY file_start_position").fetchall()
    bim = [l.split() for l in open(os.path.join(a.geno, f"test.chr{c:02d}.bim"))]
    assert len(v) == len(bim) and all(x[2] == y[1] for x, y in zip(v, bim)), "the BGEN index and the .bim list different SNPs"
    f = np.empty(len(v))
    ok = np.ones(len(v), dtype=bool)
    for sel, X in bed_chunks(c):
        ok[sel] = ~np.isnan(X).any(axis=0)
        f[sel] = np.nanmean(X, axis=0) / 2
    keep = np.where(ok & (np.minimum(f, 1 - f) >= 0.0005))[0]
    info[c] = dict(v=v, bim=bim, keep=keep)
    print(f"chr{c}: {len(v)} SNPs, {len(keep)} kept; {n} people", flush=True)

# causal SNPs: (place among the kept SNPs, variance explained); some have a neighbour as a second signal in LD
PLAN = {"strong": {1: [(0.07, 0.08), (0.20, 0.02), (0.201, 0.012), (0.42, 0.015), (0.55, 0.01), (0.552, 0.01), (0.70, 0.02), (0.86, 0.01), (0.861, 0.006)],
                   2: [(0.10, 0.02), (0.30, 0.01), (0.302, 0.008), (0.60, 0.012), (0.80, 0.006), (0.95, 0.004)]},
        "weak": {1: [(0.07, 0.004), (0.20, 0.003), (0.201, 0.0025), (0.42, 0.003), (0.55, 0.0025), (0.70, 0.003), (0.86, 0.0025)],
                 2: [(0.10, 0.003), (0.30, 0.0025), (0.60, 0.003), (0.80, 0.0025)]}}[a.effects]
g = np.zeros(n)
truth = []
for c in (1, 2):
    keep = info[c]["keep"]
    cols = sorted({int(keep[min(len(keep) - 1, int(round(p * len(keep))))]) for p, _ in PLAN[c]})
    h2 = [h for _, h in PLAN[c]][:len(cols)]
    for sel, X in bed_chunks(c, cols):
        sign = rng.choice([-1.0, 1.0], size=len(sel))
        g += ((X - X.mean(0)) / X.std(0) * (sign * np.sqrt(h2))).sum(1)
        truth += [(c, info[c]["v"][j][2], float(sign[k] * np.sqrt(h2[k]))) for k, j in enumerate(sel)]
y = g + rng.normal(size=n) * np.sqrt(max(0.05, 1 - g.var()))
y = (y - y.mean()) / y.std()
with open(os.path.join(out, "truth.txt"), "w", newline="\n") as o:
    o.writelines(f"chr{t[0]} {t[1]} {t[2]:.4f}\n" for t in truth)

stats = {}
for c in (1, 2):
    keep = info[c]["keep"]
    b, se, fr = np.empty(len(keep)), np.empty(len(keep)), np.empty(len(keep))
    pos = 0
    for sel, X in bed_chunks(c, keep):
        X = X.astype(np.float64)
        xc = X - X.mean(0)
        sxx = (xc * xc).sum(0)
        bb = xc.T @ y / sxx
        b[pos:pos + len(sel)] = bb
        se[pos:pos + len(sel)] = np.sqrt(((y * y).sum() - bb * bb * sxx) / (n - 2) / sxx)
        fr[pos:pos + len(sel)] = X.mean(0) / 2
        pos += len(sel)
    stats[c] = (b, se, fr)
    print(f"chr{c}: GWAS done, largest |z| {np.abs(b / se).max():.1f}", flush=True)


def joined(c, v):   # the SNP's name and position in the joined locus
    return (v[2], v[1]) if c == 1 else (f"1:{v[1] + 10_000_000}:{v[3]}:{v[4]}", v[1] + 10_000_000)


def write_sumstats(path, chroms, join):
    with open(path, "w", newline="\n") as o:
        o.write("SNP\tCHR\tBP\tEA\tREF\tEA_FREQ\tBETA\tSE\tP\tN\n")
        for c in chroms:
            b, se, fr = stats[c]
            p = erfc(np.abs(b / se) / np.sqrt(2))
            for k, j in enumerate(info[c]["keep"]):
                v, bm = info[c]["v"][j], info[c]["bim"][j]
                nm, bp = joined(c, v) if join else (v[2], v[1])
                o.write(f"{nm}\t{1 if join else v[0]}\t{bp}\t{bm[5]}\t{bm[4]}\t{fr[k]:.6g}\t{b[k]:.6g}\t{se[k]:.6g}\t{p[k]:.6g}\t{n}\n")


write_sumstats(os.path.join(out, "c1.tsv"), [1], False)
write_sumstats(os.path.join(out, "c12.tsv"), [1, 2], True)
P, D = out.replace("\\", "/"), os.path.abspath(a.geno).replace("\\", "/")
for c in (1, 2):
    with open(os.path.join(out, f"c{c}.z"), "w", newline="\n") as o:
        o.write("rsid chromosome position allele1 allele2\n")
        o.writelines("%s %s %s %s %s\n" % (v[2], v[0], v[1], v[3], v[4]) for v in (info[c]["v"][j] for j in info[c]["keep"]))
    for tag, cols, vals in (("", "bcor;ld", f"{P}/c{c}.bcor;{P}/c{c}.ld.gz"), ("t", "ld", f"{P}/c{c}.ld")):
        with open(os.path.join(out, f"c{c}{tag}.master"), "w", newline="\n") as o:
            o.write(f"z;bgen;bgi;sample;{cols};n_samples\n")
            o.write(f"{P}/c{c}.z;{D}/test.chr{c:02d}.bgen;{D}/test.chr{c:02d}.bgen.bgi;{D}/test.sample;{vals};{n}\n")
    subprocess.run([a.fastld, "--in-files", f"{P}/c{c}.master", "--write-bcor", "--write-freq", "--n-threads", str(a.threads)], check=True, stdout=subprocess.DEVNULL)
for master in ("c1.master", "c1t.master"):   # the text matrix of chromosome 1, gzipped and plain
    subprocess.run([a.fastld, "--in-files", f"{P}/{master}", "--write-text", "--n-threads", str(a.threads)], check=True, stdout=subprocess.DEVNULL)
print("LD written", flush=True)


# the joined locus's BCOR: chromosome 1's columns with zeros for chromosome 2 below them, then chromosome 2's columns
def bcor_parts(path):
    h = open(path, "rb").read(32)
    assert h[:7] == b"bcor1.1" and h[23] == 1, path + ": not a BCOR v1.1 file with 4-byte values"
    return struct.unpack_from("<I", h, 15)[0], struct.unpack_from("<I", h, 19)[0], struct.unpack_from("<Q", h, 24)[0]


(ns, m1, off1), (_, m2, off2) = bcor_parts(os.path.join(out, "c1.bcor")), bcor_parts(os.path.join(out, "c2.bcor"))
meta, k = b"", 0
for c in (1, 2):
    for j in info[c]["keep"]:
        v = info[c]["v"][j]
        nm, bp = joined(c, v)
        rec = struct.pack("<H", len(nm)) + nm.encode() + struct.pack("<I", bp) + struct.pack("<H", 1) + b"1"
        rec += struct.pack("<I", len(v[3])) + v[3].encode() + struct.pack("<I", len(v[4])) + v[4].encode()
        meta += struct.pack("<II", len(rec) + 8, k) + rec
        k += 1
M, corr_off = m1 + m2, 32 + len(meta)
fsize = corr_off + M * (M - 1) // 2 * 4
a1 = np.memmap(os.path.join(out, "c1.bcor"), dtype="<u4", mode="r", offset=off1)
a2 = np.memmap(os.path.join(out, "c2.bcor"), dtype="<u4", mode="r", offset=off2)
zeros = np.full(m2, 1 << 30, dtype="<u4").tobytes()
with open(os.path.join(out, "c12.bcor"), "wb", buffering=1 << 24) as o:
    o.write(b"bcor1.1" + struct.pack("<QIIBQ", fsize, ns, M, 1, corr_off) + meta)
    p = 0
    for x in range(m1):
        o.write(a1[p:p + m1 - x - 1].tobytes())
        o.write(zeros)
        p += m1 - x - 1
    o.write(a2[:m2 * (m2 - 1) // 2].tobytes())
assert os.path.getsize(os.path.join(out, "c12.bcor")) == fsize
with open(os.path.join(out, "c12.freq"), "w", newline="\n") as o:
    for c in (1, 2):
        L = open(os.path.join(out, f"c{c}.bcor.freq")).read().splitlines()
        if c == 1:
            o.write(L[0] + "\n")
        for l, j in zip(L[1:], info[c]["keep"]):
            w = l.split()
            assert w[0] == info[c]["v"][j][2]
            o.write(" ".join([joined(c, info[c]["v"][j])[0]] + w[1:]) + "\n")
del a1, a2   # the maps hold the files open
for f in ("c1.master", "c1t.master", "c2.master", "c2t.master", "c2.z", "c2.bcor", "c2.bcor.freq"):
    os.remove(os.path.join(out, f))
print(f"{out}: c1 with {m1} SNPs, c12 with {M} SNPs (BCOR {fsize / 1e9:.2f} GB)", flush=True)
