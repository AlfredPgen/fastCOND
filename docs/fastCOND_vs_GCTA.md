---
title: "fastCOND and GCTA-COJO"
subtitle: "Where they differ, and where fastCOND is faster"
date: "1 December 2026 (fastCOND 0.6.1, GCTA 1.94.1)"
---

# Summary

fastCOND fits the model of GCTA's conditional and joint analysis (COJO; Yang et al. 2012) to GWAS summary
statistics. Its options, outputs and selection rules are GCTA's. The difference is where the LD comes from. GCTA holds
the genotypes of a reference sample and computes the LD of every SNP it adds to the model. fastCOND reads a
precomputed LD matrix, as fastLD or LDstore v2 write it, and reads only the rows of the SNPs it selects. Its selection
also updates the selected set's matrices by one row per added SNP instead of rebuilding and inverting them.

With the same LD, fastCOND reproduces GCTA's formulas to the six printed digits. The check is against an independent
implementation; the comparison with GCTA's own output is still to come. fastCOND does not have four faults found in
GCTA 1.94.1's source. Its default conditional standard error is the exact one. In simulation that SE is calibrated
with in-sample LD, where GCTA's is conservative. Its model reads each SNP's SE as the kind the GWAS program wrote, a
score test's or an ordinary regression's, so that the summary statistics of any program serve as they are.
`--gcta-compatible` gives GCTA's rules.

# The shared model

For each SNP $j$ the summary statistics give the effect $b_j$, its standard error $s_j$, the effect-allele frequency
$f_j$ and the sample size $N_j$. GCTA estimates the phenotypic variance as the median over SNPs of
$$V_p = \operatorname{median}_j \; 2f_j(1-f_j)\left(N_j s_j^2 + \frac{N_j b_j^2}{N_j - 1}\right).$$
Each SNP's effective sample size, from its standard error, is
$$N_j^{*} = \frac{V_p - 2f_j(1-f_j)\, b_j^2}{2f_j(1-f_j)\, s_j^2} + 1, \qquad D_j = 2f_j(1-f_j)\, N_j^{*}.$$
Both invert the SE of an ordinary regression, whose residual variance excludes the SNP's own effect. A score test or
mixed model (REGENIE, BOLT-LMM, SAIGE, effgwas) uses the residual variance of the null model, and its SE gives
$N_j^* \approx N_j(1 - R_j^2)$ for a SNP that explains $R_j^2$ of the variance.

fastCOND takes $V_p$ from the SNPs without association: the median of $N_j h_j s_j^2$ over the SNPs with
$\chi^2 \le 2$, with $h_j$ the dosage variance (the LD sample's from `fastLD --write-freq`, else
$2f_j(1-f_j)\times$INFO, else $2f_j(1-f_j)$). For such SNPs $h_j b_j^2 \approx 0$, and every kind of SE gives the same.
It then inverts each SE as the kind it is: $D_j = V_p / s_j^2$ for a score test's, $V_p / (s_j^2 + b_j^2/(N_j-2))$ for
an ordinary regression's. The kind is read off the SNPs that explain at least 2%, whose $N h s^2 / V_p$ is about 1 for
a score test and $1 - R^2$ for an ordinary regression. The SE carries the GWAS's adjustment for covariates and
relatedness, so a lone signal's joint result is its marginal one. In fastCOND the cross terms are
$r_{ij}\sqrt{D_i D_j}\min(N_i, N_j)/\sqrt{N_i N_j}$.

For a selected set $S$, $B_N$ has $D_j$ on its diagonal and $r_{ij}\min(N_i^*, N_j^*)\sqrt{2f_i(1-f_i)\,2f_j(1-f_j)}$
off it. The joint effects are $b_J = B_N^{-1} D_S b_S$ with variances $V_p \operatorname{diag}(B_N^{-1})$. A candidate
$j$ outside $S$ has the conditional effect $b_{C,j} = b_j - z_{N,j}^\top b_J / D_j$, where $z_{N,j}$ is its column of
the same cross terms. Its standard error is $\sqrt{V_p / D_j}$.

Selection adds the candidate with the smallest conditional p-value while it is below the cut-off ($5\times10^{-8}$)
and the enlarged set passes two checks: every SNP's $R^2$ with the others must be at most 0.9, and the LDLT pivots of
the set's genotype covariance matrix may differ by at most a factor of 900. After each addition, selected SNPs whose
joint p-value exceeds the cut-off are removed. Above a cut-off of $10^{-3}$ the selection is forward only. fastCOND writes the same results as
tab-separated files with effgwas's column names: `.joint.tsv`, `.cond.tsv`, `.joint_ld.tsv` and `.given.tsv` (GCTA's
`.jma.cojo`, `.cma.cojo`, `.ldr.cojo` and `.given.cojo`).

# Where they differ

| | GCTA 1.94.1 | fastCOND 0.6.1 |
|---|---|---|
| LD | Computed from the reference genotypes (PLINK files), held in memory: for each added SNP, its covariance with every SNP within the window | Read from an LD matrix: fastLD's text matrix (plain, or gzip with one member per row) with its Z file, or BCOR; only the rows of selected SNPs |
| Row order and alleles | SNP names; the effect allele checked against the `.bim` | The Z file gives the matrix's row order and the alleles that r refers to; both alleles must match, and the position when the summary statistics have it; a name twice in the Z file stops the run |
| A SNP's variance in $B$ | The reference genotypes' sample variance | $2p(1-p)$ with $p$ from the LD sample's frequencies (or from the GWAS when not given), or the dosage variance itself when given (chromosome X, males coded 0/2) |
| Sample size and phenotypic variance | From each SNP's SE, read as an ordinary regression's. With score-test or mixed-model SEs (REGENIE, BOLT-LMM, SAIGE, effgwas) a SNP's N is $N(1 - R^2)$: a quarter of $N$ for a SNP that explains 75% of the variance, whose joint effect then has too large an SE and can be removed by backward elimination | From each SNP's SE, read as a score test's or an ordinary regression's, whichever the SNPs that explain at least 2% show; the phenotypic variance from the SNPs without association ($\chi^2 \le 2$), where every kind of SE agrees; any program's summary statistics serve as they are |
| Frequency check | SNPs whose GWAS and reference frequencies differ by more than 0.2 are dropped | The same, with the LD sample's frequencies that `fastLD --write-freq` writes beside the matrix; monomorphic SNPs are dropped too |
| A SNP without LD | Not applicable (LD computed from the genotypes) | NA rows in the matrix (fastLD: monomorphic or missing in the LD sample): never selected or conditioned on, its conditional result NA |
| Next SNP | The smallest conditional p; where p underflows to 0 (a chi-square above about 1,400), the first such SNP in position order | The largest conditional $z^2$, the same choice except at underflow; `--gcta-compatible` gives GCTA's rule (and GCTA's conditional SE) |
| Conditional SE | $\sqrt{V_p/D_j}$ since 2017, conservative by the factor $1 - R^2$ of the SNP's LD with the selected set | By default the joint-model effect and its exact SE, $\sqrt{V_p\,/\,(D_j - z_{N,j}^\top B_N^{-1} z_{N,j})}$; `--gcta-compatible` gives GCTA's |
| Residual variance | $V_p$ (except with `--cojo-actual-geno`) | $V_p$ by default; `--cojo-residual-ve` the variance left after the selected SNPs, each selected SNP tested against the residual variance without it |
| LD panel other than the GWAS sample | No option | `--ld-ridge L` shrinks the off-diagonal LD by $1/(1+L)$ |
| Collinearity checks | $R^2 \le 0.9$, and pivots within a factor of 900 on the variance scale, which refuses a rare SNP for its small variance alone; after a backward removal both are applied again, and when they fail the reduced set is kept unchecked | $R^2 \le 0.9$ only (on the correlation scale it implies the pivot rule); a set reduced by backward elimination is not checked again; `--gcta-compatible` applies GCTA's pivot rule too |
| Removed and refused SNPs | Not in `.cma.cojo` | In `.cond.tsv`, conditional on the final set, as are candidates refused as collinear at entry; the log lists each step of the selection |
| More per signal | None | Each signal's joint effect and the variance it explains on its own and beyond the other signals (`.signals.tsv`); every SNP conditioned on the other signals (`--cojo-signal-cond`, for colocalisation and Mendelian randomisation); 95% credible sets of the SNPs in LD with the signal SNP (partial $r^2 \ge 0.1$ given the other signals), with each SNP's $r^2$ and partial $r^2$ with the signal SNP and the largest $r^2$ between sets (`--cojo-cs`); a plot of the region (`--plot`); and a check of each SNP's z against the z its neighbours and the LD predict (`--ld-check`, as DENTIST) |
| Log | The analysis steps and the total time | Every stage's time and memory rise, the matching and quality-control counts, the joint model as a table |

# Faults in GCTA 1.94.1 that fastCOND does not have

These were found by reading `main/joint_meta.cpp`; the cluster run will test them on GCTA itself.

- **`--cojo-backward` uses a stale inverse.** Removing a SNP refreshes the inverse matrices only once the conditional
  matrices exist. Backward-only selection never builds them, so every later joint fit uses an inverse of the wrong
  size. The usual stepwise selection is not affected.
- **Conditional rows shifted.** When collinear SNPs are dropped in the last round, the rows of `.cma.cojo` after them
  carry the next SNP's results.
- **The last line of the summary statistics is skipped** when the file does not end with a line break.
- **Ties at p = 0.** Strong signals (z above about 37, as at a strong cis-pQTL) all have p = 0, and GCTA then takes
  the first such SNP in position order, not the strongest.

# Speed and memory

**Cost per selected SNP.** In the table, $n$ is the people of the reference sample, $m$ the SNPs of the region and
$k$ the SNPs selected so far.

| Step | GCTA | fastCOND |
|---|---|---|
| LD of the added SNP with all SNPs | From the genotypes, $O(nm)$ | One row read, $O(m)$ |
| The selected set's matrices | Rebuilt and inverted, $O(k^3)$ | One new row of the Cholesky factor, $O(k^2)$ |
| Conditional statistics of all candidates | Each candidate against the inverse, $O(mk^2)$ | From the joint effects, $O(mk)$ |
| In all, $K$ SNPs selected | Time $O(Knm + mK^3)$ | Time $O(mK^2)$ |
| Memory | The genotypes, $nm/4$ bytes, and the LD of the selected SNPs | The rows of the selected SNPs, $8Km$ bytes, and the reader's index |

**fastCOND on this PC.** Simulated loci (20,000 people) with the selection, the per-signal datasets, the credible sets
and the plot, one thread, the second of two runs:

| LD input | SNPs | Signals | Run time | Peak memory |
|---|---|---|---|---|
| BCOR, 679 MB, rows read when needed | 18,864 | 7 | 0.28 s | 24 MB |
| fastLD gzip, 1.2 GB (one member per row) | 18,864 | 7 | 0.70 s | 25 MB |
| Text matrix, 3.8 GB (rows indexed) | 18,864 | 7 | 1.8 s | 32 MB |
| BCOR held in memory (`--ld-in-memory`) | 18,864 | 7 | 0.52 s | 701 MB |
| BCOR, GCTA's matrix steps (`--algo gcta`) | 18,864 | 7 | 0.37 s | 22 MB |
| BCOR, 2.8 GB, rows read when needed | 38,186 | 11 | 0.9 s | 43 MB |

With so few SNPs selected, the matrix steps cost little in either form, and GCTA's give byte-identical files. The
text run's time is mostly the pass over the matrix file that finds its rows (1.6 s). The per-signal datasets and the
credible sets come from the full joint model by leaving one signal out at a time, $O(mK^2)$ for all signals.

**GCTA's time and memory** on the same regions, from the PLINK files of the same people, come from the cluster run.

# The conditional standard error: simulation

Forty 2-Mb regions of simulated genotypes (about 2,000 SNPs each) were used. Each had 2 to 6 causal SNPs (4.1 on
average), some pairs in moderate LD, explaining 3% of the variance. The GWAS was on 10,000 people. The LD came from
the same people (in sample) or from 10,000 others (a reference panel). A causal SNP counts as found when a selected
SNP has $r^2 \ge 0.8$ with it. A selected SNP counts as false when its $r^2$ with every causal SNP is below 0.5.
Calibration comes from conditioning on the true causal SNPs. It covers every SNP with $r^2 < 0.8$ to all of them,
which are then null.

| LD | Conditional SE | Causal found | False signals | Mean null $\chi^2$ | Null P < 0.05 |
|---|---|---|---|---|---|
| In sample | GCTA's | 2.05 | 0.10 | 0.957 | 0.044 |
| In sample | Exact | 2.08 | 0.07 | 1.009 | 0.049 |
| In sample | Exact, residual variance | 2.15 | 0.07 | 1.041 | 0.052 |
| Reference panel | GCTA's | 2.05 | 0.07 | 1.002 | 0.050 |
| Reference panel | Exact | 2.12 | 0.07 | 1.058 | 0.055 |
| Reference panel | Exact, ridge 0.02 | 2.12 | 0.07 | 1.055 | 0.055 |

With in-sample LD, the exact SE is calibrated, while GCTA's is conservative. The exact SE also finds slightly more
causal SNPs and fewer false ones. With a reference panel the exact SE is slightly liberal. GCTA's conservative SE
offsets the panel's sampling noise and lands near nominal. Using the residual variance adds about 3%, the variance the
causal SNPs explain, and a ridge of 0.02 changes little. The exact SE therefore suits LD from the GWAS people
themselves, as fastLD computes it in-sample, and it is fastCOND's default. The settings were compared on the same
replicates, so their differences are paired. Selection changes little on average. In a single region either form can
pick the better SNP: in the 600-kb test region the exact SE took a SNP with $r^2 = 0.26$ to the nearest causal SNP
where GCTA's form took the tag of a second causal SNP ($r^2 = 0.99$).

# Checks

- Joint and conditional effects, SEs and p-values match an independent implementation of the formulas, to the six
  printed digits, with and without `--cojo-residual-ve`. So do the joint variance explained and each signal's
  `R2_UNIQUE`.
- The same noise-free GWAS with ordinary-regression SEs and with score-test SEs gives the same selection, the true
  joint effects and the same joint SEs; GCTA's formulas on the score-test SEs halve the strong SNP's N.
- A lone signal's joint result equals its marginal one, with and without `--cojo-residual-ve`, also when every SNP's
  SE carries its own covariate adjustment.
- The fast and GCTA forms of the matrix steps give byte-identical files under every option.
- Text, gzipped text and BCOR select the same SNPs.
- Conditioning on the selected SNPs, and the joint analysis of them, reproduce the selection's own files.
- The frequency check drops exactly the SNPs given wrong frequencies. A SNP without LD is never selected.
- The LD check flags exactly one SNP whose allele was flipped, and nothing on clean data.

Reference: Yang J, Ferreira T, Morris AP, et al. Conditional and joint multiple-SNP analysis of GWAS summary
statistics identifies additional variants influencing complex traits. *Nat Genet* 2012;44:369–375.
