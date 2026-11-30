"""Inputs for fastCOND's QC checks, from a test region made by make_test_region.py (simulated data).

    python -P tests/make_qc_inputs.py testdata/r600k

OUT.freq          rsid allele1 allele2 allele2_freq: the LD sample's frequencies (here the GWAS people's), with 5 SNPs
                  given a frequency 0.3 away and 1 SNP made monomorphic (all should be dropped)
OUT.nan.ld        the text matrix with the strongest marginal SNP's row and column set to "nan" (no LD for it)
OUT.qc.txt        the SNP names of those cases"""
import sys
import numpy as np

reg = sys.argv[1]
z = [l.split() for l in open(reg + ".z").read().splitlines()[1:]]
ma = {r[0]: r for r in (l.split() for l in open(reg + ".ma").read().splitlines()[1:])}
idx = {r[0]: i for i, r in enumerate(z)}
f2 = np.zeros(len(z))
chis = np.zeros(len(z))
for i, r in enumerate(z):
    m = ma[r[0]]
    f = float(m[3])
    f2[i] = f if m[1] == r[4] else 1 - f          # the frequency of allele2
    chis[i] = (float(m[4]) / float(m[5])) ** 2
rng = np.random.default_rng(5)
off = rng.choice(len(z), 6, replace=False)
bad_freq, mono = off[:5], off[5]
with open(reg + ".freq", "w", newline="\n") as o:
    o.write("rsid allele1 allele2 allele2_freq\n")
    for i, r in enumerate(z):
        v = f2[i]
        if i in bad_freq:
            v = v + 0.3 if v < 0.5 else v - 0.3
        if i == mono:
            v = 0.0
        o.write(f"{r[0]} {r[3]} {r[4]} {v:.6g}\n")
top = int(np.argmax(chis))
with open(reg + ".ld") as i, open(reg + ".nan.ld", "w", newline="\n") as o:
    for k, line in enumerate(i):
        v = line.split()
        if k == top:
            v = ["nan"] * len(v)
        else:
            v[top] = "nan"
        o.write(" ".join(v) + " \n")
with open(reg + ".qc.txt", "w", newline="\n") as o:
    o.write("bad_freq " + " ".join(z[i][0] for i in bad_freq) + "\n")
    o.write("mono " + z[mono][0] + "\n")
    o.write("nan_top " + z[top][0] + "\n")
print("bad frequency:", [z[i][0] for i in bad_freq], "monomorphic:", z[mono][0], "no LD (strongest marginal SNP):", z[top][0])
