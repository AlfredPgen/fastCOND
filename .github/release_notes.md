fastCOND: conditional and joint analysis of GWAS summary statistics with an LD matrix (the model of GCTA-COJO, the LD
from a matrix that fastLD or LDstore v2 writes).

**Install:** download `fastCOND_linux_x86_64` and run `chmod +x fastCOND_linux_x86_64`. A static binary for x86-64
Linux, with no dependencies.

The binary was built by the repository's GitHub Actions workflow from the tagged source, and passed there a check
against numpy on a simulated region: the joint and conditional effects and SEs under the default (exact conditional
SE) and under GCTA's rules, the per-signal datasets and the variance explained. Its sha256 is in
`fastCOND_linux_x86_64.sha256`.

See the README for the options and outputs, and `docs/fastCOND_vs_GCTA.pdf` for the comparison with GCTA.
