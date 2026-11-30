"""fastCOND's INFO_LD columns against the info column of the --ld-freq file: every row of RUN.joint.tsv, .cond.tsv,
.signals.tsv (INFO_LD and CS_TOP_INFO_LD), .cs.tsv and .signalK.tsv must carry its SNP's info score.

    python -P tests/check_info.py FREQ RUN

Prints one line; exit status 1 on any mismatch."""
import glob
import sys

freq, run = sys.argv[1], sys.argv[2]
L = [l.split() for l in open(freq).read().splitlines()]
h = L[0]
info = {r[h.index("rsid")]: r[h.index("info")] for r in L[1:]}


def same(a, b):
    if a == "NA" or b == "NA":
        return a == b
    return abs(float(a) - float(b)) <= 1e-6 * max(1.0, abs(float(b)))


files = [run + s for s in (".joint.tsv", ".cond.tsv", ".signals.tsv", ".cs.tsv")] + sorted(glob.glob(run + ".signal[0-9]*.tsv"))
rows = bad = 0
for f in files:
    T = [l.split("\t") for l in open(f).read().splitlines()]
    c = {x: i for i, x in enumerate(T[0])}
    pairs = [("SNP", "INFO_LD")] + ([("CS_TOP_SNP", "CS_TOP_INFO_LD")] if "CS_TOP_INFO_LD" in c else [])
    for snp_col, info_col in pairs:
        if info_col not in c:
            sys.exit(f"check_info: {f} has no {info_col} column")
        for r in T[1:]:
            rows += 1
            if not same(r[c[info_col]], info.get(r[c[snp_col]], "NA")):
                bad += 1
                if bad <= 5:
                    print(f"  {f}: {r[c[snp_col]]} {info_col} {r[c[info_col]]}, the file {info.get(r[c[snp_col]])}")
print(f"INFO_LD: {rows} rows in {len(files)} files, {bad} mismatches")
sys.exit(1 if bad else 0)
