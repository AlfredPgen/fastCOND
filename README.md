# fastCOND

Conditional and joint analysis of GWAS summary statistics with an LD matrix: the independent association signals
of a region, their joint effects, and every SNP's effect conditional on them. The model is GCTA-COJO's (Yang et al.
2012); the LD comes from a matrix made by fastLD (or LDstore v2) instead of genotype files, so the analysis neither
holds genotypes nor recomputes LD.

## Build

`fastCOND_linux_x86_64` is a ready-made binary for x86-64 Linux (glibc 2.17 or later). To build:

    make                      # Linux: g++ with C++17 and OpenMP
    make CC=gcc CXX=g++       # Windows: from the bash of Rtools 4.4

The default build runs on any x86-64 CPU with AVX2; `make ARCH=-march=native` builds for the CPU at hand. Eigen 3.4.0
and libdeflate 1.22 are included in `third_party/`.

## Run

    fastCOND --cojo-file SUMSTATS --ld REGION.ld.gz --ld-z REGION.z --cojo-slct --out OUT

One region per run: the LD matrix of the region, and the summary statistics (any SNPs; those outside the matrix are
ignored). The options are GCTA's `--cojo-*` options; `--ld` and `--ld-z` replace `--bfile`.

| Analysis | Option | Outputs |
|---|---|---|
| select the independent signals (stepwise) | `--cojo-slct` (`--cojo-forward`, `--cojo-backward`, `--cojo-top-SNPs N`) | `OUT.jma.cojo` joint, `OUT.cma.cojo` conditional, `OUT.ldr.cojo` LD of the selected SNPs |
| condition on given SNPs | `--cojo-cond SNPLIST` | `OUT.given.cojo`, `OUT.cma.cojo` |
| joint analysis of SNPs | `--cojo-joint` (all SNPs, or `--extract SNPLIST`) | `OUT.jma.cojo`, `OUT.ldr.cojo` |

Every run writes `OUT.log`: the inputs, the matching, the model, the results, the time of each step and the peak
memory.

## Inputs

**Summary statistics** (`--cojo-file`), one SNP per line with a header; columns by name, in either convention:

    SNP EA REF EA_FREQ BETA SE P N        (effgwas's output works as it is; CHR and BP are used when present)
    SNP A1 A2 freq b se p N               (GCTA's .ma)

EA (A1) is the effect allele, EA_FREQ its frequency, BETA its effect. Lines with BETA, SE or P missing, or SE 0, are
skipped, and N below 10 stops the run, as in GCTA.

**LD matrix** (`--ld`), the region's matrix as fastLD writes it:
- text, plain or gzipped (`.ld.gz`, one gzip member per row as fastLD writes it), with `--ld-z` the Z file given to
  fastLD (`rsid chromosome position allele1 allele2`). The Z file's order is the matrix's row order;
- or a BCOR file, which carries its SNP list.

The sign of r refers to the Z file's allele2. Each summary-statistics SNP is matched to its matrix row by name, both
alleles and, when the summary statistics have CHR and BP, position; the sign of r is flipped where the effect allele
is allele1. Mismatches are listed in `OUT.badsnps`.

**LD sample frequencies** (`--ld-freq FILE`: `rsid allele1 allele2 allele2_freq`, or that column in the Z file):
SNPs whose frequency differs from the GWAS's by more than `--diff-freq` (0.2), and SNPs monomorphic in the LD sample,
are dropped (`OUT.freq.badsnps`), as GCTA does; each SNP's variance then comes from the LD sample, as in GCTA. A SNP
whose LD is NA in the matrix (fastLD: monomorphic or missing in the LD sample) is never conditioned on or selected;
its conditional result is NA.

## Options

| Option | Default | Meaning |
|---|---|---|
| `--cojo-p` | 5e-8 | p cut-off of the selection |
| `--cojo-collinear` | 0.9 | largest R^2 of a SNP with the selected ones |
| `--cojo-wind` | 10000 (kb) | LD beyond it, and between chromosomes, taken as 0 |
| `--cojo-gc [VAL]` | off | genomic control |
| `--gcta-compatible` | off | the next SNP is the one with the smallest p, as GCTA; by default the largest z^2, the same choice except where p underflows to 0 (z above 37), where GCTA takes the leftmost such SNP |
| `--cojo-exact` | off | conditional effects as a joint model of the SNP and the selected SNPs gives them, with their exact SE (see below) |
| `--cojo-residual-ve` | off | the residual variance after the selected SNPs instead of the phenotypic variance |
| `--ld-ridge L` | 0 | off-diagonal r x 1 / (1 + L), for an LD panel that is not the GWAS sample |
| `--ld-in-memory` | off | BCOR: hold the whole matrix (fastest when many rows are needed) |
| `--algo gcta` | fast | GCTA's own matrix steps, for timing comparisons; the same results |
| `--threads N` | 1 | |

## Beyond GCTA

With `--cojo-slct` or `--cojo-joint`, `OUT.signals.tsv` lists each signal's joint effect and the variance it
explains alone (2p(1-p) bJ^2 / Vp); the log gives the variance the signals explain jointly, LD included
(bJ' C bJ / Vp). Options, for testing:

| Option | Output | Use |
|---|---|---|
| `--cojo-signal-cond` | `OUT.signal1.cond`, ... | per signal, every SNP conditioned on the other signals (exact joint-model effects and SEs): the input of per-signal coloc and MR |
| `--cojo-cs` (`--cs-prior-sd 0.15`, `--cs-coverage 0.95`) | `OUT.cs.tsv` | per signal, each SNP's posterior probability from Wakefield Bayes factors of those conditional effects, and the credible set: the SNPs that could be the signal |
| `--ld-check` (`--ld-check-lambda 0.1`) | `OUT.ldcheck.tsv` | each SNP's z against the z its neighbours and the LD predict; the worst is removed and the rest tested again while P < 5e-8 (as DENTIST): allele flips, a mismatched LD panel. Reads the whole matrix |

Chromosome X: with males coded 0/2 a SNP's variance is not 2p(1-p). An `allele2_var` column in the `--ld-freq` file
(the dosage variance in the LD sample, on the GWAS's coding) is then used instead.

## How it relates to GCTA

The model, the selection and the checks are GCTA 1.94.1's: the phenotypic variance and each SNP's effective N from the
summary statistics, the joint effects B_N^-1 D b, the collinearity and condition-number checks, stepwise selection with
backward elimination, the output files and columns. The differences:

- **LD from a matrix**, not genotypes: only the rows of the selected SNPs are read (a text matrix is indexed by line,
  a fastLD gzip by member), so memory does not grow with the region's square and no LD is computed. The column
  `freq_geno` is the LD sample's frequency, NA when it is not given.
- **Faster selection**: each candidate's conditional statistic from the joint effects (O(k) per candidate per step)
  and its collinearity from a factor that grows by one row per selected SNP, instead of GCTA's rebuilt and
  re-inverted matrices (O(k^2) per candidate per step).
- **Stricter matching**: both alleles, and positions when given (GCTA checks the effect allele only).
- **GCTA faults not carried over**: conditional rows shifted after collinear SNPs are dropped in the last round;
  stale inverse matrices in `--cojo-backward`; the last line of the summary statistics skipped without a final line
  break.
- **The conditional SE.** GCTA (since 2017) gives bC an SE as if the SNP were unlinked to the selected SNPs, which is
  conservative by the factor 1 - R^2 of its LD with them. `--cojo-exact` gives the joint-model effect and its exact SE.

## Tests

`tests/` holds the checks on simulated data. `make_test_region.py` writes a test region from PLINK files of simulated
genotypes: the summary statistics, the LD matrix as text and BCOR, its Z file and the region's PLINK files.
`run_checks.ps1` runs fastCOND on it and checks the results against numpy and across options and LD formats; the
commands are in its header. `sim_options.py` is the simulation behind the choice of options.

## Licence

GPL-3.0 (`LICENSE`). fastCOND implements the conditional and joint analysis of Yang et al. as GCTA 1.94.1 does; its code
is new. Eigen is under MPL-2.0 and libdeflate under the MIT licence (their licence files are in `third_party/`).

Yang J, Ferreira T, Morris AP, et al. Conditional and joint multiple-SNP analysis of GWAS summary statistics identifies
additional variants influencing complex traits. Nat Genet 2012;44:369-375.
