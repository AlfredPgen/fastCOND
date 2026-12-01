"""fastCOND on synthetic regions built for code paths that real data rarely reaches (the bugs of the 0.4.0 review).

    python -P tests/check_edge_cases.py FASTCOND OUTDIR

Each region has a few special SNPs with given LD, dosage variance h and z (score-test SEs, N = 10,000, Vp = 1) and
120 unlinked null SNPs. Prints one line per check, 'PASS ...' or 'FAIL ...'."""
import math
import os
import subprocess
import sys

import numpy as np

exe, out = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
os.makedirs(out, exist_ok=True)
N = 10000


def region(tag, special, Rsp, n_null=120, null_z=None, extra_lines=()):
    """special: (name, h, z) of the special SNPs in file order; Rsp their LD. Writes TAG.{z,ld,freq,tsv}."""
    rng = np.random.default_rng(7)
    names = [s[0] for s in special] + [f"null{k:03d}" for k in range(n_null)]
    h = np.array([s[1] for s in special] + [0.42] * n_null)
    z = np.array([s[2] for s in special] + list(null_z if null_z is not None else np.clip(rng.normal(size=n_null), -2.5, 2.5)))
    m = len(names)
    R = np.eye(m)
    R[:len(special), :len(special)] = Rsp
    f = (1 - np.sqrt(1 - 2 * h)) / 2
    se = np.sqrt(1.0 / (N * h))
    snp = [f"1:{1000 * (i + 1)}:A:G" for i in range(m)]
    p = os.path.join(out, tag)
    with open(p + ".z", "w", newline="\n") as o:
        o.write("rsid chromosome position allele1 allele2\n")
        o.writelines(f"{snp[i]} 1 {1000 * (i + 1)} A G\n" for i in range(m))
    with open(p + ".ld", "w", newline="\n") as o:
        o.writelines(" ".join(f"{v:.6g}" for v in R[i]) + " \n" for i in range(m))
    with open(p + ".freq", "w", newline="\n") as o:
        o.write("rsid allele1 allele2 allele2_freq allele2_var info\n")
        o.writelines(f"{snp[i]} A G {f[i]:.10g} {h[i]:.10g} 0.9\n" for i in range(m))
    with open(p + ".tsv", "w", newline="\n") as o:
        o.write("SNP\tCHR\tBP\tEA\tREF\tEA_FREQ\tN\tBETA\tSE\tP\n")
        for i in range(m):
            o.write(f"{snp[i]}\t1\t{1000 * (i + 1)}\tG\tA\t{f[i]:.10g}\t{N}\t{z[i] * se[i]:.12g}\t{se[i]:.12g}\t{math.erfc(abs(z[i]) / math.sqrt(2)):.6g}\n")
        o.writelines(extra_lines)
    return p, snp


def run(p, tag, *args):
    o = os.path.join(out, tag)
    r = subprocess.run([exe, "--cojo-file", p + ".tsv", "--ld", p + ".ld", "--ld-z", p + ".z", "--ld-freq", p + ".freq", "--out", o] + list(args),
                       capture_output=True, text=True)
    return r.returncode, o


def table(path):
    if not os.path.exists(path):
        return None
    L = [l.split("\t") for l in open(path).read().splitlines()]
    return [dict(zip(L[0], r)) for r in L[1:]], L[0]


def check(ok, name, detail=""):
    print(f"{'PASS' if ok else 'FAIL'}  {name}" + (f" ({detail})" if detail else ""))


# 1. backward elimination that lowers a rare SNP's pivot ratio: X (h 0.2) tags Y and W (h 0.5; r 0.6 each, r_YW 0); Z is
#    rare (h 0.00045) and unlinked. X enters first and is removed once Y, W and Z are in (0.4.0 stopped there)
Rsp = np.eye(4); Rsp[0, 1] = Rsp[1, 0] = Rsp[0, 2] = Rsp[2, 0] = 0.6
p, snp = region("erase", [("X", 0.2, 23.5), ("Y", 0.5, 20.0), ("W", 0.5, 20.0), ("Z", 0.00045, 15.0)], Rsp)
rc, o = run(p, "erase", "--cojo-slct", "--cojo-residual-ve")
jt = table(o + ".joint.tsv")
sel = sorted(r["SNP"] for r in jt[0]) if jt else []
check(rc == 0 and sel == sorted(snp[1:4]), "a rare SNP stays when backward elimination removes its LD partner's tag",
      f"exit {rc}, selected {len(sel)}: {' '.join(sel)}")
ct = table(o + ".cond.tsv")
check(ct is not None and any(r["SNP"] == snp[0] for r in ct[0]), "the removed SNP is in .cond.tsv")
with open(os.path.join(out, "erase.extract"), "w") as f:
    f.write("\n".join(snp[:4]) + "\n")
rc, o = run(p, "erase_bw", "--cojo-backward", "--extract", os.path.join(out, "erase.extract"))
check(rc == 0, "--cojo-backward from the same four SNPs runs", f"exit {rc}")

# 2. a candidate refused at entry: A, B, C with r_AB 0.31, r_AC 0.9, r_BC 0. C given {A, B} has R2 0.896 (estimable), but
#    adding C makes A's R2 0.906; C must still be reported in .cond.tsv, given the final set
Rsp = np.array([[1, .31, .9], [.31, 1, 0], [.9, 0, 1]])
p, snp = region("skip", [("A", .42, 20.0), ("B", .42, 14.0), ("C", .42, 19.5)], Rsp)
rc, o = run(p, "skip", "--cojo-slct", "--cojo-residual-ve")
ct = table(o + ".cond.tsv")
row = [r for r in ct[0] if r["SNP"] == snp[2]] if ct else []
check(rc == 0 and len(row) == 1 and row[0]["P_C"] != "NA", "a candidate refused as collinear is in .cond.tsv with its conditional P",
      f"exit {rc}, row {row[0]['BETA_C'] + ' ' + row[0]['P_C'] if row else 'missing'}")

# 3. --cojo-top-SNPs 1 selects one SNP
rc, o = run(p, "top1", "--cojo-top-SNPs", "1")
jt = table(o + ".joint.tsv")
check(rc == 0 and jt is not None and len(jt[0]) == 1, "--cojo-top-SNPs 1 selects one SNP", f"exit {rc}, {len(jt[0]) if jt else 'no'} selected")

# 4. BETA 'nan' and SE '0.0' are skipped as missing
extra = ["1:999001:A:G\t1\t999001\tG\tA\t0.3\t10000\tnan\t0.01\t0.5\n", "1:999002:A:G\t1\t999002\tG\tA\t0.3\t10000\t0.01\t0.0\t0.5\n"]
p, snp = region("nan", [("A", .42, 20.0)], np.eye(1), extra_lines=extra)
rc, o = run(p, "nan", "--cojo-slct")
log = open(o + ".log").read() if os.path.exists(o + ".log") else ""
miss = [l for l in log.splitlines() if "Missing BETA, SE or P" in l]
check(rc == 0 and miss and miss[0].split()[-1] == "2", "BETA 'nan' and SE '0.0' count as missing", miss[0].strip() if miss else f"exit {rc}")

# 5. --cojo-gc names every P column with _GC, and the per-signal Z is adjusted too
p, snp = region("gc", [("A", .42, 20.0), ("B", .42, 12.0)], np.array([[1, .3], [.3, 1]]))
rc, o = run(p, "gc", "--cojo-slct", "--cojo-gc", "--cojo-signal-cond")
heads = {s: (table(o + s) or (None, []))[1] for s in (".joint.tsv", ".cond.tsv", ".signals.tsv", ".signal1.tsv")}
want = {".joint.tsv": ["P_GC", "P_J_GC"], ".cond.tsv": ["P_GC", "P_C_GC"], ".signals.tsv": ["P_J_GC"], ".signal1.tsv": ["Z_GC", "P_GC"]}
miss = [f"{s}:{c}" for s, cs in want.items() for c in cs if c not in heads[s]]
with open(os.path.join(out, "gc.given"), "w") as f:
    f.write(snp[0] + "\n")
rc2, o2 = run(p, "gc_cond", "--cojo-cond", os.path.join(out, "gc.given"), "--cojo-gc")
gh = (table(o2 + ".given.tsv") or (None, []))[1]
if "P_GC" not in gh:
    miss.append(".given.tsv:P_GC")
check(rc == 0 and rc2 == 0 and not miss, "--cojo-gc: every P column is named _GC", "missing " + " ".join(miss) if miss else "")

# 6. the LD check runs when nothing is selected
p, snp = region("null", [("A", .42, 2.0)], np.eye(1))
rc, o = run(p, "null", "--cojo-slct", "--ld-check")
check(rc == 0 and os.path.exists(o + ".ldcheck.tsv"), "--ld-check runs when no SNP is selected", f"exit {rc}")

# 7. the LD check goes on past 200 removals: 300 pairs in LD (r 0.98) with z of opposite signs (3, -3). A pair is
#    inconsistent, a lone z of 3 is not, so exactly one SNP of every pair goes; afterwards no SNP kept is below 5e-8
k = 300
Rsp = np.eye(2 * k)
for i in range(k):
    Rsp[2 * i, 2 * i + 1] = Rsp[2 * i + 1, 2 * i] = 0.98
p, snp = region("flips", [(f"s{i}", .42, 3.0 if i % 2 == 0 else -3.0) for i in range(2 * k)], Rsp, n_null=0, null_z=[])
rc, o = run(p, "flips", "--cojo-slct", "--ld-check")
lt = table(o + ".ldcheck.tsv")
rem = sum(1 for r in lt[0] if r["REMOVED_IN_ROUND"] != "0") if lt else 0
pairs = sum(1 for i in range(k) if lt and (lt[0][2 * i]["REMOVED_IN_ROUND"] != "0") != (lt[0][2 * i + 1]["REMOVED_IN_ROUND"] != "0"))
kept_bad = sum(1 for r in lt[0] if r["REMOVED_IN_ROUND"] == "0" and r["P"] != "NA" and float(r["P"]) < 5e-8) if lt else -1
check(rc == 0 and rem == k and pairs == k and kept_bad == 0, "the LD check removes until no SNP is below 5e-8 (300 rounds, one SNP per pair)",
      f"exit {rc}, removed {rem}, pairs with one removed {pairs}, kept below 5e-8 {kept_bad}")

# 9 (below 8). one signal: its joint result is its marginal one (BETA_J = BETA, SE_J = SE, P_J = P), also with
#    --cojo-residual-ve, although each SNP's SE carries its own adjustment for the GWAS's covariates (here 0 to 3% above
#    1 / sqrt(N h), z kept); an SNP unlinked to it keeps its marginal result as its conditional one
def one_signal():
    p, snp = region("one", [("A", .42, 12.0)], np.eye(1))
    L = open(p + ".tsv").read().splitlines()
    out_l = [L[0]]
    for i, line in enumerate(L[1:]):
        v = line.split("\t")
        k = 1 + 0.03 * ((i * 37) % 101) / 100
        v[8] = f"{float(v[8]) * k:.12g}"   # BETA (z kept)
        v[9] = f"{float(v[9]) * k:.12g}"   # SE
        out_l.append("\t".join(v))
    open(p + ".tsv", "w", newline="\n").write("\n".join(out_l) + "\n")
    worst, worst_c = 0.0, 0.0
    for tag, extra in (("one", []), ("one_resve", ["--cojo-residual-ve"])):
        rc, o = run(p, tag, "--cojo-slct", *extra)
        jt = table(o + ".joint.tsv")
        if rc != 0 or not jt or len(jt[0]) != 1:
            return False, f"{tag}: exit {rc}, {len(jt[0]) if jt else 'no'} selected"
        r = jt[0][0]
        worst = max(worst, abs(float(r["BETA_J"]) / float(r["BETA"]) - 1), abs(float(r["SE_J"]) / float(r["SE"]) - 1),
                    abs(float(r["P_J"]) / float(r["P"]) - 1))
        if not extra:
            ct = table(o + ".cond.tsv")
            for c in ct[0]:
                if c["BETA_C"] != "NA" and abs(float(c["BETA"]) / float(c["SE"])) > 1:
                    worst_c = max(worst_c, abs(float(c["BETA_C"]) / float(c["BETA"]) - 1), abs(float(c["SE_C"]) / float(c["SE"]) - 1))
    return worst < 1e-5 and worst_c < 1e-5, f"max rel diff joint/marginal {worst:.1e}, unlinked conditional/marginal {worst_c:.1e}"


ok9, det9 = one_signal()

# 8. chromosome names: the Z file's "01" (a BGEN index padded to two digits) matches the GWAS's CHR "1", and
#    the outputs keep the GWAS's "1"
p, snp = region("chr0", [("A", .42, 20.0)], np.eye(1))
zl = open(p + ".z").read().splitlines()
with open(p + ".z", "w", newline="\n") as f:
    f.write(zl[0] + "\n" + "".join(" ".join([q[0], "01"] + q[2:]) + "\n" for q in (l.split() for l in zl[1:])))
rc, o = run(p, "chr0", "--cojo-slct")
jt = table(o + ".joint.tsv")
log = open(o + ".log").read() if os.path.exists(o + ".log") else ""
pos = [l.split()[-1] for l in log.splitlines() if "Position differs" in l]
check(rc == 0 and jt is not None and jt[0] and jt[0][0]["CHR"] == "1" and pos == ["0"],
      "the Z file's chromosome 01 matches CHR 1, and the outputs keep CHR 1",
      f"exit {rc}, position differs {pos}, joint CHR {jt[0][0]['CHR'] if jt and jt[0] else 'none'}")
check(ok9, "one signal: joint = marginal (also --cojo-residual-ve); unlinked SNPs: conditional = marginal", det9)


# 10. --plot: an SVG that parses, with the three panels and a dot for every SNP; --plot png: a valid PNG (signature,
#     IHDR, the IDAT stream of the right size, CRCs) of the same 7-inch figure at 150 dpi, not blank
def plot_check():
    import struct
    import xml.dom.minidom
    import zlib
    p, snp = region("plot", [("A", .42, 20.0), ("B", .42, 12.0)], np.array([[1, .3], [.3, 1]]))
    rc, o = run(p, "plot", "--cojo-slct", "--cojo-cs", "--plot")
    if rc != 0 or not os.path.exists(o + ".plot.svg"):
        return False, f"svg: exit {rc}"
    doc = xml.dom.minidom.parse(o + ".plot.svg")
    texts = " ".join(t.toxml() for t in doc.getElementsByTagName("text"))
    n_dot = len(doc.getElementsByTagName("circle")) + len(doc.getElementsByTagName("path"))
    panels = all(k in texts for k in ("GWAS", "Conditional", "Credible sets"))
    rc2, o2 = run(p, "plot_png", "--cojo-slct", "--cojo-cs", "--plot", "png")
    if rc2 != 0 or not os.path.exists(o2 + ".plot.png"):
        return False, f"png: exit {rc2}"
    b = open(o2 + ".plot.png", "rb").read()
    if b[:8] != b"\x89PNG\r\n\x1a\n":
        return False, "png: no PNG signature"
    pos, chunks = 8, {}
    while pos < len(b):
        n, = struct.unpack(">I", b[pos:pos + 4])
        t, data, crc = b[pos + 4:pos + 8], b[pos + 8:pos + 8 + n], struct.unpack(">I", b[pos + 8 + n:pos + 12 + n])[0]
        if zlib.crc32(t + data) != crc:
            return False, f"png: bad CRC in {t}"
        chunks[t] = chunks.get(t, b"") + data
        pos += 12 + n
    w, h = struct.unpack(">II", chunks[b"IHDR"][:8])
    raw = zlib.decompress(chunks[b"IDAT"])
    dark = sum(1 for i in range(0, len(raw), 3) if raw[i] < 128)
    ok = panels and n_dot >= 2 * len(snp) and w == 1050 and len(raw) == h * (3 * w + 1) and dark > 2000
    return ok, f"svg: panels {panels}, {n_dot} dots for {len(snp)} SNPs; png {w} x {h}, {len(raw)} bytes, {dark} dark samples"


okp, detp = plot_check()
check(okp, "--plot: SVG with the three panels and every SNP; --plot png: a valid 150-dpi PNG", detp)

# 11. a credible set takes only SNPs in LD with its signal SNP: A (z 5.8) is the signal; C, unlinked to it, has z 5.4
#     (P 6.7e-8: not selected). By default A's set leaves C out; with --cs-min-r2 0 it takes C in (PP about 0.1)
p, snp = region("csld", [("A", .42, 5.8), ("C", .42, 5.4)], np.eye(2))
rc, o = run(p, "csld", "--cojo-slct", "--cojo-cs")
rc0, o0 = run(p, "csld0", "--cojo-slct", "--cojo-cs", "--cs-min-r2", "0")
cs1, cs0 = table(o + ".cs.tsv"), table(o0 + ".cs.tsv")
in1 = [r["SNP"] for r in cs1[0]] if cs1 else []
in0 = [r["SNP"] for r in cs0[0]] if cs0 else []
check(rc == 0 and rc0 == 0 and snp[0] in in1 and snp[1] not in in1 and snp[1] in in0,
      "a credible set takes only SNPs in LD with its signal SNP (--cs-min-r2 0: every SNP)", f"default {in1}, --cs-min-r2 0 {in0}")


# 12. chromosome X written as 23 (as some GWAS programs and file names do) in the GWAS and the Z file: the plot's axis
#     says chrX
def chrx_check():
    import xml.dom.minidom
    p, snp = region("chrx", [("A", .42, 20.0)], np.eye(1))
    for path, sep in ((p + ".tsv", "\t"), (p + ".z", " ")):
        L = open(path).read().splitlines()
        with open(path, "w", newline="\n") as f:
            f.write(L[0] + "\n" + "".join(sep.join([q[0], "23"] + q[2:]) + "\n" for q in (l.split(sep) for l in L[1:])))
    rc, o = run(p, "chrx", "--cojo-slct", "--plot")
    if rc != 0 or not os.path.exists(o + ".plot.svg"):
        return False, f"exit {rc}"
    texts = " ".join(t.toxml() for t in xml.dom.minidom.parse(o + ".plot.svg").getElementsByTagName("text"))
    return "chrX position" in texts and "chr23" not in texts, "axis " + ("chrX" if "chrX position" in texts else "not chrX")


okx, detx = chrx_check()
check(okx, "chromosome 23 is labelled chrX in the plot", detx)
