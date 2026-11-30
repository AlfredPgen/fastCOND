"""Write a text LD matrix as fastLD writes .ld.gz: every row one gzip member, members concatenated.
    python -P tests/gzip_rows.py IN.ld OUT.ld.gz"""
import gzip, sys
with open(sys.argv[1], "rb") as i, open(sys.argv[2], "wb") as o:
    for line in i:
        o.write(gzip.compress(line, compresslevel=6))
