"""A BCOR file (v1.1) as a text matrix at full precision, decoded as fastCOND decodes it (value / 2^(8b-2) - 1), with
the region's .ma and .z beside it: the numpy checks then use exactly the r values a BCOR run of fastCOND uses.

    python -P tests/bcor_to_text.py BCOR REGION OUT      -> OUT.ld, OUT.ma, OUT.z"""
import shutil
import struct
import sys

import numpy as np

bcor, reg, out = sys.argv[1:4]
b = open(bcor, "rb").read()
if b[:7] != b"bcor1.1":
    sys.exit(f"{bcor}: not a BCOR v1.1 file")
_, _, m, code, off = struct.unpack_from("<QIIBQ", b, 7)
nb = {0: 2, 1: 4, 2: 8, 3: 1}[code]
dt = {1: np.uint8, 2: np.uint16, 4: np.uint32, 8: np.uint64}[nb]
v = np.frombuffer(b, dtype=dt, count=m * (m - 1) // 2, offset=off)
r = v.astype(np.float64) / 2.0 ** (8 * nb - 2) - 1.0
r[v == (0xD0 << (8 * (nb - 1)))] = np.nan
R = np.eye(m)
k = 0
for x in range(m - 1):        # the strict lower triangle by column: (y, x) for y = x+1 .. m-1
    n = m - x - 1
    R[x + 1:, x] = r[k:k + n]
    R[x, x + 1:] = r[k:k + n]
    k += n
np.savetxt(out + ".ld", R, fmt="%.17g")
for e in (".ma", ".z"):
    shutil.copyfile(reg + e, out + e)
print(f"{out}.ld: {m} SNPs, {nb}-byte values")
