// Conditional and joint analysis of GWAS summary statistics with an LD matrix (GCTA-COJO's model).
#pragma once
#include "io.hpp"

// The analysis options, named after their command-line flags.
struct CojoArgs {
    string out, cond, extract;
    bool slct = false, joint = false;
    // 0 stepwise, 1 forward, 2 backward.
    int alg = 0;
    double p_cutoff = 5e-8, collinear = 0.9, out_pc = -1;
    // In bp: LD is taken as 0 beyond it and between chromosomes.
    long long wind = 10000000;
    long long top = -1;
    bool gc = false;
    double gc_val = -1;
    bool by_p = false;
    bool gcta_algo = false;
    bool exact = true;
    bool residual_ve = false;
    double ld_ridge = 0;
    bool signal_cond = false;
    bool cs = false;
    double cs_prior_sd = 0.15;
    double cs_coverage = 0.95;
    double cs_min_r2 = 0.1;
    bool ld_check = false;
    double ld_check_lambda = 0.1;
    // 0 none, 1 SVG, 2 PNG.
    int plot = 0;
};
int run_cojo(const CojoArgs& a, const MaFile& ma, const Snps& s, LdRows& ld, long long ld_n);
