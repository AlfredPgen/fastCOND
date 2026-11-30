# fastCOND

Conditional and joint analysis of GWAS summary statistics with an LD matrix. fastCOND finds the independent
association signals of a region, their joint effects, and every SNP's effect conditional on them, with the model of
GCTA-COJO (Yang et al. 2012). The LD comes from a precomputed matrix: the text or BCOR files of fastLD or LDstore v2.
GCTA computes it from genotype files instead. Only the rows of the SNPs that enter the model are read.

- **No genotypes.** A 10-Mb region of 11,448 SNPs is analysed in 0.6 s with 28 MB of memory.
- **Cheaper selection.** Selecting $K$ of $m$ SNPs costs $O(mK^2)$. GCTA's cost is $O(Knm + mK^3)$, with a
  reference sample of $n$ people.
- **Exact conditional standard errors by default.** In simulation they are calibrated with in-sample LD, where GCTA's
  are conservative. `--gcta-compatible` gives GCTA's rules.
- **Stricter input checks.** Both alleles and the position are matched, and GCTA's frequency check is kept. Four
  faults found in GCTA 1.94.1's source are not carried over.
- **More per signal.** Every SNP conditioned on the other signals (for colocalisation and Mendelian randomisation),
  credible sets, the variance explained, and a check of each SNP's z against the LD.
- **A log with every stage's time and memory.**

A comparison with GCTA, with the formulas, is in [docs/fastCOND_vs_GCTA.pdf](docs/fastCOND_vs_GCTA.pdf).

## Build

The [releases](https://github.com/AlfredPgen/fastCOND/releases) carry `fastCOND_linux_x86_64`, a static binary for
x86-64 Linux built and checked by the repository's workflow (`chmod +x` it). To build:

    make                      # Linux: g++ with C++17 and OpenMP
    make CC=gcc CXX=g++       # Windows: from the bash of Rtools 4.4

The default build runs on any x86-64 CPU with AVX2; `make ARCH=-march=native` builds for the CPU at hand. Eigen 3.4.0
and libdeflate 1.22 are included in `third_party/`.

## Run

    fastCOND --cojo-file SUMSTATS --ld REGION.ld.gz --ld-z REGION.z --cojo-slct --out OUT

Each run analyses one region: its LD matrix, and the summary statistics. The summary statistics may hold any SNPs;
those outside the matrix are ignored. The options follow GCTA's `--cojo-*` options, with `--ld` and `--ld-z` in place
of `--bfile`.

| Analysis | Option | Outputs |
|---|---|---|
| Select the independent signals (stepwise) | `--cojo-slct` (`--cojo-forward`, `--cojo-backward`, `--cojo-top-SNPs N`) | `OUT.joint.tsv`, `OUT.cond.tsv`, `OUT.joint_ld.tsv`, `OUT.signals.tsv` |
| Condition on given SNPs | `--cojo-cond SNPLIST` | `OUT.given.tsv`, `OUT.cond.tsv` |
| Joint analysis of SNPs | `--cojo-joint` (all SNPs, or `--extract SNPLIST`) | `OUT.joint.tsv`, `OUT.joint_ld.tsv`, `OUT.signals.tsv` |

Every run writes `OUT.log`. It records the inputs, the SNP matching, the model, each step of the selection (the SNP
that entered or was removed, and on which statistic), the results as tables, the output files, and the time and
memory of each stage.

Summary statistics from any GWAS program can be used as they are: ordinary regression (PLINK, LDAK), score tests and
mixed models (REGENIE, BOLT-LMM, SAIGE, fastGWA, effgwas). fastCOND's model uses no SNP's SE except to estimate the
phenotypic variance (see [The model](#the-model)). With an LD matrix of the GWAS's own people, add
`--cojo-residual-ve`.

## Output files

The outputs are tab-separated, with the column names of effgwas. `N_EFF` is the sample size each SNP enters the model
with: its N column (with `--gcta-compatible`, GCTA's estimate from its SE). `EA_FREQ_LD` is the effect allele's
frequency in the LD sample (`NA` without `--ld-freq`).

| File | Columns |
|---|---|
| `OUT.joint.tsv` | `SNP CHR BP EA REF EA_FREQ N_EFF BETA SE P EA_FREQ_LD BETA_J SE_J P_J R_NEXT`: the marginal and joint effects of the selected SNPs; `R_NEXT` is the LD r with the next SNP of the file |
| `OUT.cond.tsv` | `SNP CHR BP EA REF EA_FREQ N_EFF BETA SE P EA_FREQ_LD BETA_C SE_C P_C`: every other SNP's effect conditional on the selected (or given) SNPs, including SNPs removed by backward elimination; `NA` where it is collinear with them or has no LD |
| `OUT.joint_ld.tsv` | `SNP` and one column per selected SNP: their LD matrix |
| `OUT.given.tsv` | `SNP CHR BP EA REF EA_FREQ BETA SE P`: the given SNPs of `--cojo-cond` |
| `OUT.signals.tsv` | `SIGNAL SNP CHR BP EA REF EA_FREQ BETA_J SE_J P_J R2_UNIQUE`, and with `--cojo-cs` `CS_SIZE CS_TOP_SNP CS_TOP_PP SNP_IN_CS` |
| `OUT.badsnps.tsv`, `OUT.freq_badsnps.tsv` | the SNPs dropped for their alleles or position, and by the frequency check |

With `--cojo-gc`, the P columns are named `P_GC`, `P_J_GC` and `P_C_GC`.

## Inputs

**Summary statistics** (`--cojo-file`) have one SNP per line and a header. Columns are found by name, in either
convention:

    SNP EA REF EA_FREQ BETA SE P N        (CHR and BP are used when present)
    SNP A1 A2 freq b se p N               (GCTA's .ma)

EA (A1) is the effect allele, EA_FREQ its frequency and BETA its effect. An `INFO` column (imputation quality) is
used when present. Lines with BETA, SE or P missing, or SE 0, are skipped. An N below 10 stops the run.

**LD matrix** (`--ld`) is the region's matrix as fastLD writes it, in one of two forms:
- text, plain or gzipped (`.ld.gz` with one gzip member per row, as fastLD writes it). `--ld-z` gives the Z file
  that fastLD was given (`rsid chromosome position allele1 allele2`); its order is the matrix's row order;
- or a BCOR file, which carries its own SNP list.

The sign of r refers to the Z file's allele2. Each SNP of the summary statistics is matched to its matrix row by
name and both alleles. When the summary statistics have CHR and BP, the position must match too. The sign of r is
flipped where the effect allele is allele1. Mismatches are listed in `OUT.badsnps.tsv`.

**LD sample frequencies** (`--ld-freq FILE`) come from fastLD: `fastLD --write-freq` writes them beside the matrix
(`rsid allele1 allele2 allele2_freq allele2_var`, from the same samples and sums as the LD). They enable GCTA's
frequency check: SNPs whose frequency differs from the GWAS's by more than `--diff-freq` (0.2) are dropped, and so are
SNPs monomorphic in the LD sample (`OUT.freq_badsnps.tsv`). Each SNP's variance then comes from the LD sample: the
dosage variance `allele2_var` (which also covers chromosome X with males coded 0/2). Without it, the variance is
$2p(1-p) \times$ INFO, or $2p(1-p)$ without an INFO column.

A SNP whose LD is NA in the matrix (fastLD: monomorphic or missing in the LD sample) is never selected or conditioned
on. Its conditional result is NA.

## Options

| Option | Default | Meaning |
|---|---|---|
| `--cojo-p` | 5e-8 | p cut-off of the selection |
| `--cojo-collinear` | 0.9 | largest $R^2$ of a SNP with the selected ones |
| `--cojo-wind` | 10000 (kb) | LD beyond it, and between chromosomes, taken as 0 |
| `--cojo-gc [VAL]` | off | genomic control |
| `--gcta-compatible` | off | GCTA's rules: each SNP's N and the phenotypic variance from its SE, read as an ordinary regression's SE; the next SNP is the one with the smallest p; conditional SEs are those of a SNP unlinked to the selected ones. By default the next SNP has the largest conditional $z^2$. That is the same choice except where p underflows to 0 (z above 37), where GCTA takes the first such SNP in position order. The default conditional effects and SEs are those of the joint model of the SNP and the selected ones; `--cojo-exact` keeps them with `--gcta-compatible` |
| `--cojo-residual-ve` | off | the residual variance after the selected SNPs instead of the phenotypic variance; for an LD matrix of the GWAS's own people. It matters where the signals explain much of the variance, as at a strong cis-pQTL |
| `--ld-ridge L` | 0 | off-diagonal r multiplied by $1/(1+L)$, for an LD panel that is not the GWAS sample |
| `--ld-in-memory` | off | BCOR: hold the whole matrix (fastest when many rows are needed) |
| `--algo gcta` | fast | GCTA's own matrix steps, for timing comparisons; the results are the same |
| `--threads N` | 1 | |

## The model

The summary statistics give each SNP $j$ its effect $b_j$, standard error $s_j$, effect-allele frequency $f_j$ and
sample size $N_j$. Let $h_j$ be the SNP's dosage variance: the LD sample's (`fastLD --write-freq`), else
$2f_j(1-f_j)\times$INFO, else $2f_j(1-f_j)$. Each SNP enters the model with its sum of squares $D_j = N_j h_j$, and
$D_j b_j$ is its cross-product with the phenotype.

The SEs are used for one number only: the phenotypic variance $V_p$, the median of $N_j h_j s_j^2$ over the SNPs with
$\chi^2 \le 2$ (the 50 weakest when there are fewer). The reason is that GWAS programs differ in their SEs.
- An ordinary regression (PLINK, LDAK) uses the fitted model's residual variance, $N h s^2 = V_p - h b^2$.
- A score test or mixed model (REGENIE, BOLT-LMM, SAIGE, fastGWA, effgwas) uses the null model's, $N h s^2 = V_p$,
  sometimes with a correction for relatedness.

For a SNP without association, $h b^2 \approx 0$, and every kind of SE gives the same $V_p$. A SNP's SE is never
needed otherwise. The same GWAS with either kind of SE therefore gives the same results (`tests/check_se_types.py`).

GCTA (`--gcta-compatible`) instead takes every SNP's sample size from its SE, $N_j^* = (V_p - h_j b_j^2)/(h_j s_j^2) +
1$, with $V_p = \mathrm{median}_j\, h_j(N_j s_j^2 + N_j b_j^2/(N_j-1))$. That inverts an ordinary regression's SE. A
score-test SE then gives $N_j^* \approx N_j(1 - R_j^2)$ for a SNP that explains $R_j^2$ of the variance: a quarter
of $N_j$ for a SNP that explains 75%, as at a strong cis-pQTL. Its joint effect then has too large an SE, and
backward elimination can remove it.

For the selected set $S$, $B_N$ has $D_j$ on its diagonal and $r_{ij}\min(N_i,N_j)\sqrt{h_i h_j}$ off it. The joint
effects are $b_J = B_N^{-1}D_S b_S$, with variances $V_p\,\mathrm{diag}(B_N^{-1})$. For a SNP $j$ outside $S$, with
$z_{N,j}$ its column of the same cross terms:

- **fastCOND's default** is the effect of $j$ in the joint model of $S$ and $j$,
  $(D_j b_j - z_{N,j}^\top b_J)/d_j$, with SE $\sqrt{V_p/d_j}$, where $d_j = D_j - z_{N,j}^\top B_N^{-1} z_{N,j}$.
- **GCTA's form** (`--gcta-compatible`) is $b_j - z_{N,j}^\top b_J/D_j$ with SE $\sqrt{V_p/D_j}$. Since 2017 GCTA uses
  this SE, which is conservative by the factor $1-R^2$ of the SNP's LD with $S$.

Selection adds the strongest candidate while its p-value is below the cut-off and it passes GCTA's two checks. Its
$R^2$ with the selected SNPs must be at most 0.9, and the selected SNPs' LD matrix must have a condition number of at
most 900. After each addition, selected SNPs whose joint p-value exceeds the cut-off are removed; they do not enter
again, and `OUT.cond.tsv` gives their effects conditional on the final set. Above a cut-off of $10^{-3}$ the selection
is forward only.

## Per-signal outputs

With `--cojo-slct` or `--cojo-joint`, `OUT.signals.tsv` lists each signal's joint effect and `R2_UNIQUE`: the
variance explained that is lost when the signal is dropped from the joint model and the others are refitted,
$b_{J,k}^2 / (C^{-1})_{kk} / V_p$, with $C$ the signals' genotype covariance. The log gives the variance the signals
explain jointly, LD included, $b_J^\top C b_J/V_p$.

| Option | Output | Use |
|---|---|---|
| `--cojo-signal-cond` | `OUT.signal1.tsv`, ... (`SNP CHR BP EA REF EA_FREQ N_EFF BETA SE Z P`) | Per signal, every SNP conditioned on the other signals (joint-model effects and SEs): the input of per-signal colocalisation and Mendelian randomisation |
| `--cojo-cs` (`--cs-prior-sd 0.15`, `--cs-coverage 0.95`) | `OUT.cs.tsv` | Per signal, each SNP's posterior probability from Wakefield Bayes factors of those conditional effects, and the credible set |
| `--ld-check` (`--ld-check-lambda 0.1`) | `OUT.ldcheck.tsv` | Each SNP's z against the z its neighbours and the LD predict. The worst SNP is removed and the rest tested again while P < 5e-8 (as DENTIST does). It finds allele flips and a mismatched LD panel, and reads the whole matrix |

## Compared with GCTA-COJO

| | GCTA 1.94.1 | fastCOND |
|---|---|---|
| LD | Computed from the reference genotypes held in memory: for each added SNP, its covariance with every SNP in the window | Read from the LD matrix: only the rows of selected SNPs |
| Matching | SNP names; the effect allele checked against the `.bim` | The Z file gives row order and alleles; both alleles, and the position when given, must match; a name twice in the Z file stops the run |
| A SNP's variance in $B$ | The reference genotypes' sample variance | $2p(1-p)$ from the LD sample's frequencies (else the GWAS's), or the dosage variance when given |
| Sample size and phenotypic variance | From each SNP's SE, read as an ordinary regression's; with score-test or mixed-model SEs a strong SNP's N shrinks to $N(1-R^2)$ | The N column and the SNP's dosage variance; the SEs give only the phenotypic variance, from SNPs without association, so any program's SEs serve |
| Next SNP | Smallest conditional p | Largest conditional $z^2$ |
| Conditional SE | As if the SNP were unlinked to the selected ones | Exact, from the joint model |
| LD panel other than the GWAS sample | No option | `--ld-ridge` |
| Output files | `.jma.cojo`, `.cma.cojo`, `.ldr.cojo`, `.given.cojo` with GCTA's column names | `.joint.tsv`, `.cond.tsv`, `.joint_ld.tsv`, `.given.tsv` with effgwas's column names |

These faults were found by reading GCTA 1.94.1's source (`main/joint_meta.cpp`), and fastCOND does not have them:

- **`--cojo-backward` uses a stale inverse.** Removing a SNP refreshes the inverse matrices only once the conditional
  matrices exist. Backward-only selection never builds them, so every later joint fit uses an inverse of the wrong
  size.
- **Conditional rows shift.** When collinear SNPs are dropped in the last round, the rows of `.cma.cojo` after them
  carry the next SNP's results.
- **The last line of the summary statistics is skipped** when the file does not end with a line break.
- **Ties at p = 0.** Where z exceeds about 37, as at a strong cis-pQTL, p underflows to 0, and the first such SNP in
  position order is taken, not the strongest.

## Speed and memory

The table gives the cost of each selected SNP. Here $n$ is the number of reference people, $m$ the region's SNPs, and
$k$ the SNPs selected so far.

| Step | GCTA | fastCOND |
|---|---|---|
| LD of the added SNP with all SNPs | From the genotypes, $O(nm)$ | One row read, $O(m)$ |
| The selected set's matrices | Rebuilt and inverted, $O(k^3)$ | One new row of the Cholesky factor, $O(k^2)$ |
| Conditional statistics of all candidates | $O(mk^2)$ per step | $O(mk)$ per step |
| Memory | The genotypes ($nm/4$ bytes) | The selected SNPs' rows ($8Km$ bytes) |

The next table times a simulated 10-Mb region of 11,448 SNPs, with 23 SNPs selected, on one thread:

| LD input | Run time | Peak memory |
|---|---|---|
| Text matrix, 1.39 GB (rows indexed, 23 parsed) | 0.63 s | 28 MB |
| fastLD gzip, 464 MB (one member per row) | 1.68 s | 77 MB |
| BCOR, 250 MB, rows read when needed | 1.06 s | 25 MB |
| BCOR held in memory (`--ld-in-memory`) | 0.21 s | 275 MB |

## The conditional standard error in simulation

The simulation used 40 regions of 2 Mb with simulated genotypes. Each had 2 to 6 causal SNPs, 4.1 on average, some
pairs in moderate LD, explaining 3% of the variance. The GWAS was on 10,000 people. The LD came from the same people
or from 10,000 others.
- **Found:** a causal SNP with a selected SNP at $r^2 \ge 0.8$.
- **False:** a selected SNP with $r^2 < 0.5$ to every causal SNP.
- **Calibration:** conditioning on the true causal SNPs, over the SNPs then null.

| LD | Conditional SE | Causal found | False signals | Mean null $\chi^2$ | Null P < 0.05 |
|---|---|---|---|---|---|
| In sample | GCTA's | 2.05 | 0.10 | 0.957 | 0.044 |
| In sample | Exact (default) | 2.08 | 0.07 | 1.008 | 0.048 |
| Reference panel | GCTA's | 2.05 | 0.07 | 1.002 | 0.050 |
| Reference panel | Exact (default) | 2.12 | 0.07 | 1.057 | 0.055 |

With in-sample LD, as fastLD computes it, the exact SE is calibrated and GCTA's is conservative. With a reference
panel the exact SE is slightly liberal. The selection itself changes little: in single regions either form can pick
the better SNP.

## Validation and tests

The checks in `tests/` run on simulated regions:
- Joint and conditional effects, SEs and p-values, in fastCOND's model and GCTA's and with `--cojo-residual-ve`,
  match an independent implementation of the formulas to the six printed digits. So do the joint variance explained
  and `R2_UNIQUE`.
- The same noise-free GWAS (one SNP explaining 60% of the variance, one 1%) with ordinary-regression SEs and with
  score-test SEs gives the same two SNPs, their true joint effects, and joint SEs equal to 1e-4. GCTA's formulas
  shrink the strong SNP's N to about half on the score-test SEs.
- The fast and GCTA forms of the matrix steps give byte-identical files.
- Text, gzipped text and BCOR select the same SNPs.
- Conditioning on the selected SNPs, and their joint analysis, reproduce the selection's own files.
- The frequency check drops exactly the SNPs with wrong frequencies, and a SNP without LD is never selected.
- The LD check flags exactly a planted allele flip and nothing on clean data.

`make_test_region.py` writes a test region from PLINK files of simulated genotypes, and `run_checks.ps1` runs the
checks; its header gives the commands. `sim_options.py` is the simulation above.

## Licence and citation

GPL-3.0 (`LICENSE`). fastCOND implements the conditional and joint analysis of Yang et al. as GCTA 1.94.1 does; its
code is new. Eigen is under MPL-2.0 and libdeflate under the MIT licence; their licence files are in `third_party/`.

Yang J, Ferreira T, Morris AP, et al. Conditional and joint multiple-SNP analysis of GWAS summary statistics identifies
additional variants influencing complex traits. Nat Genet 2012;44:369-375.
