// fastCOND: conditional and joint analysis of GWAS summary statistics with an LD matrix (GCTA-COJO's model).
#pragma once
#include "io.hpp"

struct CojoArgs {
    string out, cond, extract;
    bool slct = false, joint = false;
    int alg = 0;                    // 0 stepwise, 1 forward, 2 backward (GCTA's --cojo-stepwise/forward/backward)
    double p_cutoff = 5e-8, collinear = 0.9, out_pc = -1;
    long long wind = 10000000;      // bp: LD is taken as 0 beyond it and between chromosomes (GCTA's --cojo-wind)
    long long top = -1;
    bool gc = false;
    double gc_val = -1;
    bool by_p = false;              // --gcta-compatible: GCTA's rules (the next SNP has the smallest p; each SNP's N and the
                                    // phenotypic variance from its SE, as an ordinary regression's); default the largest z^2,
                                    // N from the N column, the phenotypic variance from the SNPs without association
    bool gcta_algo = false;         // --algo gcta: GCTA's matrices, rebuilt and inverted at every step (for timing)
    bool exact = true;              // joint-model conditional effects with their exact SE (default; false with --gcta-compatible)
    bool residual_ve = false;       // --cojo-residual-ve: residual variance after the selected SNPs (the review)
    double ld_ridge = 0;            // --ld-ridge L: off-diagonal r x 1 / (1 + L), for an LD panel other than the GWAS sample
    // beyond GCTA (the user, 2026-11-30: "all at least for testing purposes")
    bool signal_cond = false;       // --cojo-signal-cond: per selected signal, every SNP conditioned on the other signals
    bool cs = false;                // --cojo-cs: per signal, posterior probabilities and a credible set (implies signal_cond)
    double cs_prior_sd = 0.15;      // --cs-prior-sd: the effect's prior SD in phenotype SDs (coloc's default)
    double cs_coverage = 0.95;      // --cs-coverage
    double cs_min_r2 = 0.1;         // --cs-min-r2: a set takes only SNPs with at least this r^2 (partial, given the other
                                    // signals) with its signal SNP; 0 takes every SNP
    bool ld_check = false;          // --ld-check: each SNP's z against the z its neighbours and the LD predict
    double ld_check_lambda = 0.1;   // --ld-check-lambda: ridge of that prediction
    int plot = 0;                   // --plot [svg|png]: 1 SVG, 2 PNG (OUT.plot.svg / OUT.plot.png)
};
int run_cojo(const CojoArgs& a, const MaFile& ma, const Snps& s, LdRows& ld, long long ld_n);
