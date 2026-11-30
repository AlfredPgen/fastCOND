fastCOND: conditional and joint analysis of GWAS summary statistics with an LD matrix (the model of GCTA-COJO, the LD
from a matrix that fastLD or LDstore v2 writes).

**Install:** download `fastCOND_linux_x86_64` and run `chmod +x fastCOND_linux_x86_64`. A static binary for x86-64
Linux, with no dependencies.

**New in 0.5.2**
- Fixed: a Z file whose chromosome names have leading zeros (`09`, as LDstore and fastLD need for a BGEN index that
  pads them) did not match summary statistics with `9`, so every SNP was dropped as "Position differs". Chromosome
  names are now compared without a leading `chr` or leading zeros (23, 24, 25 and 26 read as X, Y, XY and MT), and
  the outputs keep the summary statistics' own CHR.

**New in 0.5.0**
- `INFO_LD`, each SNP's info score in the LD sample (the `info` column that fastLD 1.2.0 `--write-freq` writes), in
  every output: `.joint.tsv`, `.cond.tsv`, `.given.tsv`, `.signals.tsv` (also `CS_TOP_INFO_LD`), `.signalK.tsv` and
  `.cs.tsv`; the log's joint-model and credible-set tables show it too.
- Fixed (a review of 0.4.0): backward elimination beside a very rare selected SNP stopped the run (the reduced set was
  checked again and its inverses left empty); candidates refused as collinear at entry were missing from `.cond.tsv`;
  `--cojo-top-SNPs 1` selected two SNPs; BETA or SE written `nan` or `0.0` were not treated as missing; with
  `--cojo-gc` three P columns lacked the `_GC` name; the LD check stopped after 200 removals, reported first-round
  statistics, used each SNP's own SE (so ordinary-regression SEs gave false flags) and did not run when nothing was
  selected; the credible-set note on collinearity ignored `--ld-ridge`.
- The pivot-ratio check of GCTA (which refuses a rare SNP for its small variance alone) applies only with
  `--gcta-compatible`; fastCOND's own rule is the collinearity check, which implies it on the correlation scale.

**New in 0.4.0**
- `.signals.tsv`: `R2_MARGINAL`, the variance each signal SNP explains on its own; with `--cojo-cs`, `MAX_R2_CS`, the
  largest r2 between a SNP of the signal's credible set and a SNP of another set, and `MAX_R2_CS_SIGNAL`, that set.
- `.cs.tsv`: `PARTIAL_R2_WITH_SIGNAL`, each SNP's r2 with the signal SNP given the other signals, the LD that counts in
  the signal's conditional dataset (a SNP in no plain LD with the signal SNP can carry its conditional association).
- The log: a table of the credible sets (signal SNP, size, top SNP, largest r2 with another set).

**New in 0.3.0**
- Summary statistics from any GWAS program serve as they are: ordinary regression (PLINK, LDAK), score tests and mixed
  models (REGENIE, BOLT-LMM, SAIGE, fastGWA, effgwas). Each SNP enters the model with its N column and its dosage
  variance (the LD sample's from `fastLD --write-freq`, else 2p(1-p) x INFO, else 2p(1-p)). The SEs give only the
  phenotypic variance, from the SNPs without association (chi-square <= 2), where every kind of SE agrees. GCTA's
  formulas read every SE as an ordinary regression's; with score-test SEs they shrink a strong SNP's N to N(1 - R2) and
  can remove a lead SNP that explains much of the variance. They remain with `--gcta-compatible`.
- `--n-from-column` (0.2.0) is gone: the N column is now the model's.
- An `INFO` column is used when present.

**New in 0.2.0**
- The log lists each step of the selection: the SNP that entered or was removed, and on which statistic. SNPs removed
  by backward elimination are in `.cond.tsv`, conditional on the final set.
- `.signals.tsv`: `R2_UNIQUE`, the variance explained that is lost when the signal is dropped from the joint model,
  replaces `R2_ALONE`, which ignored the LD between signals and could exceed 1.

The binary was built by the repository's GitHub Actions workflow from the tagged source, and passed there a check
against numpy on a simulated region: the joint and conditional effects and SEs in fastCOND's model, in GCTA's and with
`--cojo-residual-ve`, the per-signal datasets, the variance explained, and the credible sets' r2; the same selection
and joint effects from ordinary-regression and score-test SEs of one noise-free GWAS; and `INFO_LD` in every output.
Its sha256 is in
`fastCOND_linux_x86_64.sha256`.

See the README for the options and outputs, and `docs/fastCOND_vs_GCTA.pdf` for the comparison with GCTA.
