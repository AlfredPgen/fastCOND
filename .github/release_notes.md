fastCOND: conditional and joint analysis of GWAS summary statistics with an LD matrix (the model of GCTA-COJO, the LD
from a matrix that fastLD or LDstore v2 writes).

**Install:** download `fastCOND_linux_x86_64` and run `chmod +x fastCOND_linux_x86_64`. A static binary for x86-64
Linux, with no dependencies.

**New in 0.6.1** (the same results as 0.6.0, faster and with more checks)
- Faster with less memory. Simulated loci, one thread, selection with per-signal datasets, credible sets and plot:
  18,864 SNPs from BCOR 1.25 s to 0.28 s, from gzipped text 5.3 s to 0.7 s (82 MB to 25 MB); 38,186 SNPs from BCOR
  10.6 s to 0.9 s (80 MB to 43 MB). A candidate refused as collinear no longer costs a row of the LD file, the LD
  between credible sets is read pair by pair, the per-signal datasets come from the full joint model by leaving one
  signal out, the members of a gzipped matrix are found by their headers, and a BCOR row is read by eight threads.
- Summary statistics: a genome-wide file is read in a stream and only the SNPs of the LD matrix are kept (8 million
  lines: 10 s and 2.3 GB before, 0.4 s and 7 MB now). Fixed: a file gzipped in many members (bgzip) took hours, and a
  byte-order mark at the start of the file stopped the run.
- A line whose EA_FREQ, BETA, SE or N is not a number is skipped and counted; before, a BETA or EA_FREQ that was not a
  number was read as 0.
- A run removes the result files an earlier run left under its prefix (a run that selects nothing left the old
  tables in place), and writes each file under a temporary name until it is complete. A failed write stops the run.
- The command line is checked: a value that is not a number, `--cojo-wind 0`, `--extract` with a stepwise selection,
  and `--cojo-cs` or `--cojo-signal-cond` with `--cojo-cond` stop the run with a message.
- A BCOR file that is cut short or has a damaged header is refused when opened (a damaged header crashed), and a text
  matrix without 1 on a row's diagonal stops the run. Running out of memory ends with a message.
- Credible sets: SNPs with the same posterior probability are listed with the signal SNP first, then in the matrix's
  order (the order was unspecified).

**New in 0.6.0**
- Each SNP's information now comes from its own SE: Vp / SE^2 for a score test's SE (REGENIE, BOLT-LMM, SAIGE,
  fastGWA, effgwas), Vp / (SE^2 + BETA^2 / (N - 2)) for an ordinary regression's (PLINK, LDAK). fastCOND reads the kind
  off the SNPs that explain at least 2% and reports it in the log. The SE carries what the GWAS adjusted for
  (covariates, relatedness), so a lone signal's joint result is its marginal one: in 0.5 its SE could differ by about
  a percent where the raw dosage variance ignores what the GWAS adjusted for.
- `--cojo-residual-ve`: each selected SNP is tested against the residual variance of the model without it (a lone
  signal keeps its marginal SE); the conditional tests use the residual variance after all selected SNPs.
- Credible sets take only SNPs in LD with their signal SNP (r2 >= 0.1, partial given the other signals;
  `--cs-min-r2`, 0 for every SNP). Before, an association just below the p cut-off that no signal took up could enter
  the set of a signal it is independent of.
- `--plot [svg|png]`: the region in up to three panels over position (the GWAS, the results conditional on the signals,
  the credible sets), coloured by r2 with the signal SNPs; SVG by default, PNG at 150 dpi with a built-in font.
  Chromosome 23 is labelled X.
- `--help` lists one option per row, aligned.
- The tests run the analyses from a BCOR file too, against numpy with the BCOR's own values.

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
