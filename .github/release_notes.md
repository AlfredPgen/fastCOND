fastCOND: conditional and joint analysis of GWAS summary statistics with an LD matrix (the model of GCTA-COJO, the LD
from a matrix that fastLD or LDstore v2 writes).

**Install:** download `fastCOND_linux_x86_64` and run `chmod +x fastCOND_linux_x86_64`. A static binary for x86-64
Linux, with no dependencies.

**New in 0.2.0**
- `--n-from-column`: each SNP's effective N from the N column instead of its SE. The SE formula assumes an ordinary
  regression; with score-test SEs (effgwas, REGENIE, BOLT-LMM) it gives N(1 - R2), so a lead SNP that explains much of
  the variance gets too large a joint SE and can be removed by backward elimination. For such summary statistics and
  an LD matrix of the GWAS's own people, use `--n-from-column --cojo-residual-ve`.
- The log lists each step of the selection: the SNP that entered or was removed, and on which statistic. SNPs removed
  by backward elimination are in `.cond.tsv`, conditional on the final set.
- `.signals.tsv`: `R2_UNIQUE`, the variance explained that is lost when the signal is dropped from the joint model,
  replaces `R2_ALONE`, which ignored the LD between signals and could exceed 1.

The binary was built by the repository's GitHub Actions workflow from the tagged source, and passed there a check
against numpy on a simulated region: the joint and conditional effects and SEs under the default (exact conditional
SE), under GCTA's rules and with `--n-from-column --cojo-residual-ve`, the per-signal datasets, the variance explained
and `R2_UNIQUE`. Its sha256 is in `fastCOND_linux_x86_64.sha256`.

See the README for the options and outputs, and `docs/fastCOND_vs_GCTA.pdf` for the comparison with GCTA.
