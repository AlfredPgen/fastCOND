# fastCOND

Conditional and joint analysis of GWAS summary statistics with an LD matrix. fastCOND finds the independent
association signals of a region, their joint effects, and every SNP's effect conditional on them, with the model of
GCTA-COJO (Yang et al. 2012). It reads the LD from a precomputed matrix (fastLD's or LDstore v2's) instead of genotype
files, and only the rows of the SNPs that enter the model.

- **Fast.** A region of 18,864 SNPs with seven signals takes 0.3 s and 24 MB of memory, per-signal datasets, credible
  sets and plot included.
- **Any GWAS program.** Summary statistics from ordinary regression (PLINK, LDAK) and from score tests and mixed
  models (REGENIE, BOLT-LMM, SAIGE, fastGWA, effgwas) go in as they are, and both kinds of SE give the same results.
- **Exact conditional standard errors.** With in-sample LD they are calibrated in simulation; GCTA's are conservative.
- **Per signal.** Every SNP's effect conditional on the other signals (the input for colocalisation and Mendelian
  randomisation), a credible set, and the variance the signal explains. A separate check flags SNPs whose z
  disagrees with the LD.

[docs/fastCOND_vs_GCTA.pdf](docs/fastCOND_vs_GCTA.pdf) compares fastCOND with GCTA and gives the formulas.

## Install

Each [release](https://github.com/AlfredPgen/fastCOND/releases) has `fastCOND_linux_x86_64`, a static binary for
x86-64 Linux that the repository's workflow builds and tests; make it executable with `chmod +x`. To build from source:

    make                      # Linux: g++ with C++17 and OpenMP
    make CC=gcc CXX=g++       # Windows: from the bash of Rtools 4.4

The default build runs on any x86-64 CPU with AVX2; `make ARCH=-march=native` builds for the CPU at hand. Eigen 3.4.0
and libdeflate 1.22 are included in `third_party/`.

## Quick start

With LD that fastLD 1.2.0 or later computed from the GWAS's own people (an LD file named `.ld.gz` is written gzipped):

    fastLD --write-text --write-freq --in-files MASTER     # REGION.ld.gz; REGION.ld.gz.freq with frequencies and info
    fastCOND --cojo-file SUMSTATS --ld REGION.ld.gz --ld-z REGION.z --ld-freq REGION.ld.gz.freq \
             --cojo-slct --cojo-residual-ve --cojo-signal-cond --cojo-cs --plot --out OUT

Each run analyses one region. The summary statistics may be a genome-wide file, plain or gzipped: fastCOND keeps only
the SNPs of the matrix, and 8 million lines take half a second.

`--plot` on the simulated test region of `tests/` (three signals): the GWAS, the results conditional on the signals,
and the credible sets.

![fastCOND --plot of a simulated region with three signals](docs/example_plot.svg)

## Inputs

**Summary statistics** (`--cojo-file`): one SNP per line, with a header. fastCOND finds the columns by name, in either
convention:

    SNP EA REF EA_FREQ BETA SE P N        (effgwas; CHR and BP are used when present)
    SNP A1 A2 freq b se p N               (GCTA's .ma)

EA (A1) is the effect allele, EA_FREQ its frequency and BETA its effect. fastCOND tests BETA against SE; a P column
that comes from another test (effgwas's weighted score test, for example) is not used. An `INFO` column, when present,
scales the SNP's variance where there is no `--ld-freq` (see [The model](#the-model)). A line of a SNP in the matrix is
skipped when EA_FREQ, BETA, SE or N is not a number, SE is 0 or P is missing, and an N below 10 stops the run. The log
counts these lines, the lines of SNPs that are not in the matrix, and repeated SNPs (the first line is kept).

**LD matrix** (`--ld`): fastLD's text matrix, plain or gzipped, with `--ld-z`, the Z file fastLD was given
(`rsid chromosome position allele1 allele2`, in the matrix's row order); or a BCOR file, which carries its own SNP
list. fastLD writes each row of a gzipped matrix as its own gzip member, and fastCOND decompresses only the rows it
needs; a matrix gzipped as one member is decompressed whole. From a BCOR file it reads the rows of the SNPs that enter
the model and, for the credible sets, the values between their SNPs. A BCOR file that is cut short, and a text matrix
whose rows do not have 1 on the diagonal, stop the run. The sign of r refers to allele2, and fastCOND flips it
where the effect allele is allele1. Each SNP is matched to its row by name and both alleles, and by position when the
summary statistics have CHR and BP. Chromosome names are compared without a leading `chr` or leading zeros, so `chr9`,
`09` and `9` match, as do 23 and X; the outputs keep the summary statistics' CHR. A SNP whose LD is NA (fastLD: monomorphic or missing in
the LD sample) is never selected or conditioned on.

**LD sample frequencies** (`--ld-freq`): the file `fastLD --write-freq` writes (`rsid allele1 allele2 allele2_freq
allele2_var info`, from the same people and sums as the LD). SNPs whose frequency differs from the GWAS's by more than
`--diff-freq` (0.2) are dropped, and so are SNPs monomorphic in the LD sample. `allele2_var`, the dosage variance, is
each SNP's variance in the model; on chromosome X, with males coded 0/2, it is the right variance where $`2f(1-f)`$ is
not. `info`, IMPUTE's info score in the LD sample (fastLD 1.2.0 or later), is reported as `INFO_LD` in every output.

## Analyses and options

| Analysis | Option | Outputs |
|---|---|---|
| Select the independent signals | `--cojo-slct` (stepwise; `--cojo-forward` for forward only) | `OUT.joint.tsv`, `OUT.cond.tsv`, `OUT.joint_ld.tsv`, `OUT.signals.tsv` |
| Backward elimination | `--cojo-backward`: from all SNPs, or those of `--extract SNPLIST` | `OUT.joint.tsv`, `OUT.joint_ld.tsv`, `OUT.signals.tsv` |
| Condition on given SNPs | `--cojo-cond SNPLIST` | `OUT.given.tsv`, `OUT.cond.tsv` |
| Joint analysis | `--cojo-joint` (all SNPs, or those of `--extract SNPLIST`) | `OUT.joint.tsv`, `OUT.joint_ld.tsv`, `OUT.signals.tsv` |

| Option | Default | Meaning |
|---|---|---|
| `--cojo-p P` | 5e-8 | p cut-off of the selection |
| `--cojo-top-SNPs N` | | select at most N SNPs, with a p cut-off of 0.5 (as GCTA) |
| `--cojo-collinear R2` | 0.9 | largest $`R^2`$ of any selected SNP with the others (see [The model](#the-model)) |
| `--cojo-wind KB` | 10000 | LD beyond it, and between chromosomes, taken as 0 |
| `--cojo-residual-ve` | off | residual variance after the selected SNPs instead of the phenotypic variance, for an LD matrix of the GWAS's own people; it matters where the signals explain much of the variance. Each selected SNP is tested against the residual variance without it, so a lone signal keeps its marginal SE |
| `--cojo-gc [VAL]` | off | genomic control (VAL, or the median chi-square / 0.455) |
| `--restrict-output-pC P` | | only conditional rows with pC below P |
| `--gcta-compatible` | off | GCTA's rules (see [Compared with GCTA-COJO](#compared-with-gcta-cojo)); `--cojo-exact` keeps the exact conditional SE with them |
| `--ld-n N` | | people in the LD sample (BCOR files carry it); a joint model may not have more SNPs |
| `--ld-ridge L` | 0 | off-diagonal r multiplied by $`1/(1+L)`$, for an LD panel that is not the GWAS sample |
| `--ld-in-memory` | off | BCOR: hold the whole matrix (fastest when many rows are needed) |
| `--cojo-signal-cond` | off | per signal, every SNP conditioned on the other signals: `OUT.signal1.tsv`, ... |
| `--cojo-cs` | off | per signal, posterior probabilities and a credible set: `OUT.cs.tsv` |
| `--cs-prior-sd SD` | 0.15 | prior SD of a signal's effect, in phenotype SDs (coloc's default for a quantitative trait) |
| `--cs-coverage C` | 0.95 | coverage of the credible sets |
| `--cs-min-r2 R2` | 0.1 | a set takes only SNPs with at least this $`r^2`$ with its signal SNP (partial, given the other signals); 0 takes every SNP |
| `--ld-check` | off | each SNP's z against the z its neighbours and the LD predict: `OUT.ldcheck.tsv` (reads the whole matrix) |
| `--ld-check-lambda L` | 0.1 | ridge of that prediction |
| `--plot [svg\|png]` | off | the region over position, `OUT.plot.svg` (or `OUT.plot.png`, 150 dpi): the GWAS, the results conditional on the signals, and with `--cojo-cs` the credible sets; each dot coloured by its largest $`r^2`$ with a signal SNP |
| `--algo gcta` | fast | GCTA's own matrix steps, for timing; the results are the same |
| `--threads N` | 1 | |

## Output files

All outputs are tab-separated, with effgwas's column names. Every run also writes `OUT.log`: the inputs, the SNP
matching, the model, each step of the selection, the results as tables, the output files, and each stage's time and
memory. With `--cojo-gc` every P column is named with `_GC` (`P_GC`, `P_J_GC`, `P_C_GC`), and the per-signal files'
Z is `Z_GC`, the z divided by $`\sqrt{\lambda}`$.

A run first removes the result files that an earlier run left under the same prefix, so every file of a prefix
belongs to its last run. Each file is written under a temporary name and renamed when it is complete.

| File | Columns |
|---|---|
| `OUT.joint.tsv` | `SNP CHR BP EA REF EA_FREQ N_EFF BETA SE P EA_FREQ_LD INFO_LD BETA_J SE_J P_J R_NEXT` |
| `OUT.cond.tsv` | `SNP CHR BP EA REF EA_FREQ N_EFF BETA SE P EA_FREQ_LD INFO_LD BETA_C SE_C P_C` |
| `OUT.joint_ld.tsv` | `SNP` and one column per selected SNP: their LD r, as the model uses it (with `--ld-ridge`, shrunk) |
| `OUT.given.tsv` | `SNP CHR BP EA REF EA_FREQ INFO_LD BETA SE P` |
| `OUT.signals.tsv` | `SIGNAL SNP CHR BP EA REF EA_FREQ INFO_LD BETA_J SE_J P_J R2_MARGINAL R2_UNIQUE`; with `--cojo-cs` also `CS_SIZE CS_TOP_SNP CS_TOP_PP CS_TOP_INFO_LD SNP_IN_CS MAX_R2_CS MAX_R2_CS_SIGNAL` |
| `OUT.signal1.tsv`, ... | `SNP CHR BP EA REF EA_FREQ INFO_LD N_EFF BETA SE Z P` |
| `OUT.cs.tsv` | `SIGNAL SIGNAL_SNP SNP BP INFO_LD PP CUM_PP R2_WITH_SIGNAL PARTIAL_R2_WITH_SIGNAL` |
| `OUT.ldcheck.tsv` | `SNP CHR BP Z Z_PREDICTED T P REMOVED_IN_ROUND` |
| `OUT.badsnps.tsv` | `SNP EA REF LD_ALLELE1 LD_ALLELE2 LD_CHR LD_BP PROBLEM`: SNPs dropped for their alleles or position |
| `OUT.freq_badsnps.tsv` | `SNP EA EA_FREQ EA_FREQ_LD PROBLEM`: SNPs dropped by the frequency check |
| `OUT.plot.svg` (`--plot`) | the region in up to three panels over position: the GWAS's $`-\log_{10} P`$ (from BETA and SE), the same conditional on the signals (the signals at their joint P), and the credible sets' posterior probabilities |

The columns that are not the GWAS's own:

| Column | Meaning |
|---|---|
| `N_EFF` | the sample size the SNP enters the model with, $`D_j/h_j`$ from its SE (see [The model](#the-model)): its N less what the GWAS's covariates and relatedness correction take (with `--gcta-compatible`, GCTA's estimate) |
| `EA_FREQ_LD` | the effect allele's frequency in the LD sample (`NA` without `--ld-freq`) |
| `INFO_LD` | the SNP's info score in the LD sample (`info` of `--ld-freq`; `NA` without it). With LD from the GWAS's own people it is the imputation quality of the GWAS's genotypes |
| `BETA_J SE_J P_J` | the joint effect of each selected SNP, beside the other selected SNPs |
| `R_NEXT` | LD r with the next SNP of `OUT.joint.tsv`, as the model uses it (with `--ld-ridge`, shrunk) |
| `BETA_C SE_C P_C` | the effect of each SNP not selected, conditional on the final set of selected (or given) SNPs, including SNPs removed by backward elimination and candidates refused as collinear at entry; `NA` where its $`R^2`$ with them exceeds `--cojo-collinear` or it has no LD |
| `R2_MARGINAL` | the variance the signal SNP explains on its own, $`h b^2/V_p`$ (its marginal effect, which includes what it carries of other variants through LD) |
| `R2_UNIQUE` | the variance lost when the signal is dropped from the joint model and the others are refitted, $`b_{J,k}^2/(C^{-1})_{kk}/V_p`$ |
| `CS_SIZE CS_TOP_SNP CS_TOP_PP CS_TOP_INFO_LD` | the signal's credible set: its SNPs, and the one with the largest posterior probability, with its info score. `CS_TOP_SNP` can differ from `SNP`: the selection conditions on the SNPs selected before it and skips SNPs whose $`R^2`$ with them exceeds `--cojo-collinear`, while the set conditions on all other signals and has no such cut-off. The log names a top SNP that the cut-off keeps out of the joint model |
| `SNP_IN_CS` | 1 when the signal SNP is in its own credible set |
| `MAX_R2_CS` | the largest $`r^2`$ between a SNP of this signal's credible set and a SNP of another signal's set (this and the two `R2_..._SIGNAL` columns use the LD matrix's r as it is, without `--ld-ridge`) |
| `MAX_R2_CS_SIGNAL` | that other signal. A high value means the two signals may be one |
| `BETA SE Z P` (`OUT.signalK.tsv`) | each SNP's effect conditional on all signals except K: the joint-model effect beside them, with its exact SE (no collinearity cut-off: a SNP is `NA` only when the other signals explain all of its variance) |
| `PP CUM_PP` | each SNP's posterior probability of being signal K's variant (among the SNPs in LD with its signal SNP, `--cs-min-r2`), and the cumulative sum down the set. SNPs with the same probability are listed with the signal SNP first, then in the matrix's order |
| `R2_WITH_SIGNAL` | $`r^2`$ between the SNP and the signal SNP |
| `PARTIAL_R2_WITH_SIGNAL` | their $`r^2`$ given the other signals (the partial correlation, with the other signal SNPs regressed out of both). The credible set comes from the signal's conditional dataset, in which the other signals are held fixed, and this is the LD that counts there. A SNP with a low `R2_WITH_SIGNAL` can carry the same conditional association through the haplotypes of the other signals, and a close proxy can carry less of it |
| `Z Z_PREDICTED T P REMOVED_IN_ROUND` (`OUT.ldcheck.tsv`) | the SNP's z under the model, the z that the other SNPs and the LD predict, the test of the difference (from the round in which the LD check removed the SNP, or the last round if it stayed), and that round (0: kept) |

The log also gives the variance all signals explain jointly, LD included, $`b_J^\top C\, b_J/V_p`$. The joint variance
is not the sum of the per-signal values: where signals are in LD, the parts overlap.

## The model

For each SNP $`j`$ the summary statistics give the effect $`b_j`$, standard error $`s_j`$, effect-allele frequency $`f_j`$
and sample size $`N_j`$. Let $`h_j`$ be the SNP's dosage variance: `allele2_var` from `--ld-freq`, else
$`2f_j(1-f_j)\,\mathrm{INFO}_j`$, else $`2f_j(1-f_j)`$. The phenotypic variance $`V_p`$ is the median of $`N_j h_j s_j^2`$
over the SNPs with $`\chi^2 \le 2`$ (the 50 weakest when there are fewer).

The SNP enters the model with its information $`D_j`$ and its cross-product with the phenotype, $`D_j b_j`$. $`D_j`$ is
the SNP's sum of squares in the GWAS regression, after the GWAS's covariates and with its correction for relatedness,
and it comes from the SE. GWAS programs give two kinds of SE. A score test's or mixed model's (REGENIE, BOLT-LMM,
SAIGE, fastGWA, effgwas) uses the null model's residual variance; an ordinary regression's (PLINK, LDAK) the residual
variance with the SNP in the model:

```math
D_j = \frac{V_p}{s_j^2} \ \text{(score test)}, \qquad D_j = \frac{V_p}{s_j^2 + b_j^2/(N_j - 2)} \ \text{(ordinary regression)} .
```

The two differ by the SNP's $`R^2`$, so fastCOND reads the kind off the SNPs that explain at least 2%: their
$`N h s^2/V_p`$ is about 1 for a score test and $`1 - R^2`$ for an ordinary regression, and the log gives both
medians. Without such SNPs the formulas differ by less than 2% and the score test's is used. A lone signal's joint
result is then its marginal one, and a SNP unlinked to the signals keeps its marginal result as its conditional one.
`N_EFF` is $`D_j / h_j`$. The first SNP of a selection enters on its $`(b/s)^2`$.

For a selected set $`S`$, $`B_N`$ has $`D_j`$ on its diagonal and the cross terms off it, scaled by the share of people
two SNPs have in common; the joint effects and their variances are

```math
(B_N)_{ij} = r_{ij}\,\sqrt{D_i D_j}\,\frac{\min(N_i,N_j)}{\sqrt{N_i N_j}}, \qquad b_J = B_N^{-1} D_S b_S, \qquad \mathrm{Var}(b_{J,i}) = V_{e,i}\,(B_N^{-1})_{ii},
```

where $`V_{e,i} = V_p`$. With `--cojo-residual-ve` the residual variance after $`k`$ SNPs is
$`((d-1)V_p - \sum D b_J b)/(d-1-k)`$, with $`d`$ the median `N_EFF` of the selected SNPs. Each selected SNP is tested
against the residual variance of the model without it (its own sum of squares, $`b_{J,i}^2/(B_N^{-1})_{ii}`$, put back),
as a score test does, and the conditional tests use the residual variance after all of $`S`$. For a SNP $`j`$ outside $`S`$, with
$`z_{N,j}`$ its column of the same cross terms, the conditional effect is the effect of $`j`$ in the joint model of $`S`$
and $`j`$:

```math
b_{C,j} = \frac{D_j b_j - z_{N,j}^\top b_J}{d_j}, \qquad \mathrm{SE}_{C,j} = \sqrt{V_e / d_j}, \qquad d_j = D_j - z_{N,j}^\top B_N^{-1} z_{N,j} .
```

Selection adds the candidate with the largest conditional $`z^2`$ while its p-value is below the cut-off. A candidate
whose $`R^2`$ with the selected SNPs exceeds `--cojo-collinear` (0.9) has no conditional statistic and is never chosen.
The chosen one enters only if, in the enlarged set, every SNP's $`R^2`$ with the others is at most 0.9; a candidate
refused here is not tried again. GCTA (`--gcta-compatible`) also requires the pivots of the set's genotype covariance
matrix to differ by at most a factor of 900; on that variance scale the rule refuses a rare SNP for its small
variance alone, even without LD. After each addition, selected SNPs whose joint p-value exceeds the cut-off are
removed; they do not enter again. Above a cut-off of $`10^{-3}`$ the selection is forward only.

**Credible sets.** Each signal's dataset holds every SNP's conditional effect given the other signals. Assuming one
variant behind the signal, each SNP's posterior probability is proportional to its Wakefield approximate Bayes
factor, with the effect's prior $`N(0, W)`$, $`W = (0.15\,\mathrm{SD}_y)^2`$ by default. The candidates are the SNPs with
$`r^2 \ge 0.1`$ with the signal SNP, partial given the other signals (`--cs-min-r2`): a SNP in no LD with it cannot be
the variant behind its association. Without that rule an association just below the p cut-off, which no signal takes
up, enters the set of a signal it is independent of. The credible set takes candidates in decreasing order of
probability until their sum reaches 95%.

**LD check.** Each SNP's z under the model (its score-test z, whichever kind of SE was given) is compared with the z
that all other SNPs predict under $`z \sim N(R\theta, R + \lambda I)`$:

```math
z_j = b_j \sqrt{D_j / V_p}, \qquad T_j = \frac{(\Omega z)_j^2}{\Omega_{jj}}, \qquad \Omega = (R + \lambda I)^{-1},
```

a chi-square with 1 df where there is no effect. The SNP with the largest $`T`$ is removed and the rest are tested
again until none has $`P < 5\times10^{-8}`$, as DENTIST does. It finds allele flips and an LD panel that does not match
the GWAS. A strong signal that its neighbours tag poorly can be flagged too.

## Compared with GCTA-COJO

| | GCTA 1.94.1 | fastCOND |
|---|---|---|
| LD | computed from reference genotypes held in memory: for each added SNP, its covariance with every SNP in the window | read from the LD matrix: only the rows of selected SNPs |
| Matching | SNP names; the effect allele checked against the `.bim` | name, both alleles, and position when given; a name twice in the Z file stops the run |
| Sample size and phenotypic variance | from each SNP's SE, read as an ordinary regression's: $`N_j^* = (V_p - h_j b_j^2)/(h_j s_j^2) + 1`$, $`V_p = \mathrm{median}_j\, h_j(N_j s_j^2 + N_j b_j^2/(N_j-1))`$. A score-test or mixed-model SE then gives $`N_j^* \approx N_j(1-R_j^2)`$: a quarter of $`N`$ for a SNP that explains 75% of the variance, as at a strong cis-pQTL, whose joint effect then has too large an SE and can be removed by backward elimination | from each SNP's SE, read as a score test's or an ordinary regression's, whichever the SNPs that explain at least 2% show; $`V_p`$ from the SNPs without association |
| Next SNP | smallest conditional p; where p underflows to 0 (z above 37) the first such SNP in position order | largest conditional $`z^2`$ |
| Conditional SE | $`\sqrt{V_p/D_j}`$, as if the SNP were unlinked to $`S`$: conservative by the factor $`1-R^2`$ of its LD with $`S`$ | exact, from the joint model |
| LD panel other than the GWAS sample | no option | `--ld-ridge` |
| Outputs | `.jma.cojo`, `.cma.cojo`, `.ldr.cojo`, `.given.cojo` with GCTA's column names; SNPs removed by backward elimination left out | `.joint.tsv`, `.cond.tsv`, `.joint_ld.tsv`, `.given.tsv` with effgwas's column names; removed SNPs in `.cond.tsv` |

`--gcta-compatible` gives GCTA's rules in the first four rows that differ: sample size and $`V_p`$ from the SE, the next
SNP by p, and the conditional SE of an unlinked SNP.

GCTA 1.94.1's source (`main/joint_meta.cpp`) has these faults, which fastCOND does not:
- **`--cojo-backward` uses a stale inverse.** Removing a SNP refreshes the inverse matrices only once the conditional
  matrices exist. Backward-only selection never builds them, so every later joint fit uses an inverse of the wrong
  size.
- **Conditional rows shift.** When collinear SNPs are dropped in the last round, the rows of `.cma.cojo` after them
  carry the next SNP's results.
- **The last line of the summary statistics is skipped** when the file does not end with a line break.
- **Ties at p = 0** are broken by position, not by strength (above).

## Speed and memory

The cost of each selected SNP, with $`n`$ reference people, $`m`$ SNPs in the region and $`k`$ SNPs selected so far:

| Step | GCTA | fastCOND |
|---|---|---|
| LD of the added SNP with all SNPs | from the genotypes, $`O(nm)`$ | one row read, $`O(m)`$ |
| The selected set's $`k \times k`$ matrices | rebuilt and inverted, $`O(k^3)`$ | the same, $`O(k^3)`$ (small) |
| Conditional statistics of all candidates | $`O(mk^2)`$ | one new row of $`U = L^{-1}Z`$, then each candidate from running sums: $`O(mk)`$ |
| Memory | the genotypes, $`nm/4`$ bytes | per selected SNP its LD row and its rows of $`U`$: about $`24m`$ bytes |

The per-signal datasets and the credible sets come from the full joint model by leaving one signal out at a time,
$`O(mk^2)`$ for all $`k`$ signals together. The LD between two credible sets is read pair by pair, without the rows of
their SNPs.

Simulated loci (20,000 people; `tests/make_perf_loci.py`, timed by `tests/perf_inputs.ps1`) with `--cojo-slct
--cojo-residual-ve --cojo-signal-cond --cojo-cs --plot`, one thread, the LD file in the system's file cache:

| LD input | SNPs | Signals | Run time | Peak memory |
|---|---|---|---|---|
| BCOR, 679 MB, rows read when needed | 18,864 | 7 | 0.28 s | 24 MB |
| gzipped text, one member per row, 1.2 GB | 18,864 | 7 | 0.70 s | 25 MB |
| text matrix, 3.8 GB | 18,864 | 7 | 1.8 s | 32 MB |
| BCOR held in memory (`--ld-in-memory`) | 18,864 | 7 | 0.52 s | 701 MB |
| BCOR, 2.8 GB, rows read when needed | 38,186 | 11 | 0.9 s | 43 MB |

A text matrix is read through once to find its rows, which is most of its time. A row of a BCOR file is one value from
each earlier SNP's column, read by eight threads: with nothing in the file cache, a row of the 38,186-SNP locus takes
about 0.1 s.

## Simulation

The simulation has forty 2-Mb regions of simulated genotypes, each with 2 to 6 causal SNPs (4.1 on average, some pairs
in moderate LD) that explain 3% of the variance. The GWAS has 10,000 people, and the LD comes from the same people (in
sample) or from 10,000 others (reference panel). A causal SNP counts as found when a selected SNP has $`r^2 \ge 0.8`$
with it, and a selected SNP as false when its $`r^2`$ with every causal SNP is below 0.5. Calibration conditions on the
true causal SNPs and tests the SNPs that are then null.

| LD | Conditional SE | Causal found | False signals | Mean null $`\chi^2`$ | Null P < 0.05 |
|---|---|---|---|---|---|
| in sample | GCTA's | 2.05 | 0.10 | 0.957 | 0.044 |
| in sample | exact | 2.08 | 0.07 | 1.009 | 0.049 |
| reference panel | GCTA's | 2.05 | 0.07 | 1.002 | 0.050 |
| reference panel | exact | 2.12 | 0.07 | 1.058 | 0.055 |

With in-sample LD the exact SE is calibrated and GCTA's is conservative; with a reference panel the exact SE is
slightly liberal.

## Tests

`tests/run_checks.ps1` runs the checks on a simulated region (its header gives the commands that make the region), and
the repository's workflow runs `tests/ci_check.py` on every build:
- joint and conditional effects, SEs and p-values, in fastCOND's model and GCTA's, with and without
  `--cojo-residual-ve`, the variance explained, the per-signal datasets, and the credible sets' $`r^2`$ match an
  independent implementation to the six printed digits;
- one noise-free GWAS (a SNP that explains 60% of the variance and one that explains 1%) with ordinary-regression and
  with score-test SEs gives the same two SNPs, their true joint effects and the same SEs;
- GCTA's and fastCOND's matrix steps give byte-identical files, and text, gzipped text and BCOR select the same SNPs;
- conditioning on the selected SNPs, and their joint analysis, reproduce the selection's own files;
- the frequency check drops exactly the SNPs given wrong frequencies, a SNP without LD is never selected, and the LD
  check flags exactly a planted allele flip and nothing on clean data;
- every output's `INFO_LD` equals the info score of the `--ld-freq` file;
- a Z file's chromosome `01` matches the summary statistics' `1`, and the outputs keep `1`;
- a lone signal's joint result equals its marginal one to the printed digits, with and without `--cojo-residual-ve`,
  also when every SNP's SE carries its own covariate adjustment, and SNPs unlinked to it keep their marginal results;
- `--plot` writes an SVG with the three panels and a valid PNG;
- a credible set leaves out a strong SNP in no LD with its signal SNP, and takes it in with `--cs-min-r2 0`;
- plain, gzipped (one member, or many members that end in the middle of lines) and genome-wide summary statistics
  give the same files, and lines whose values are not numbers count as missing;
- a run removes the result files an earlier run left under its prefix and leaves no temporary file;
- a wrong value or option combination on the command line stops the run, and so do a BCOR file that is cut short or
  has a damaged header and a text matrix without 1 on a row's diagonal;
- a SNP in two credible sets gives them a largest $`r^2`$ of 1, and among SNPs with the same posterior probability
  the signal SNP comes first.

`tests/sim_options.py` is the simulation above.

## Licence and citation

GPL-3.0 (`LICENSE`). fastCOND implements the conditional and joint analysis of Yang et al. as GCTA 1.94.1 does; its
code is new. Eigen is under MPL-2.0 and libdeflate under the MIT licence; the PNG plots' text uses glyphs of DejaVu
Sans (Bitstream Vera licence, `third_party/dejavu/`). Their licence files are in `third_party/`.

Yang J, Ferreira T, Morris AP, et al. Conditional and joint multiple-SNP analysis of GWAS summary statistics identifies
additional variants influencing complex traits. Nat Genet 2012;44:369-375.
