// fastCOND --plot: the region in up to three panels over position: the GWAS, the results conditional on the signals,
// and the credible sets. SVG (default) or PNG.
#pragma once
#include <string>
#include <utility>
#include <vector>

struct PlotData {
    std::string chr;
    double p_cut = 5e-8;                  // the selection's p cut-off (dashed line)
    std::vector<double> mb;               // each SNP's position (Mb)
    std::vector<double> lp;               // -log10 P, marginal (NaN: not drawn)
    std::vector<double> lpc;              // -log10 P conditional on the signals (NaN: not estimable)
    std::vector<double> r2;               // largest r^2 with a signal SNP (NaN: no signal)
    std::vector<int> sig;                 // the signal SNPs (the given SNPs with --cojo-cond)
    std::vector<std::string> sig_name;
    std::vector<double> sig_lpc;          // their -log10 P in the conditional panel (joint P)
    std::vector<std::vector<std::pair<int, double>>> cs;   // per signal: its credible set (SNP, PP)
    bool cond = false;                    // draw the conditional panel
    bool cs_panel = false;                // draw the credible sets
    std::string cond_name = "Conditional";
};
// -log10 of the upper tail of a 1-df chi-square, without underflow
double neglog10p_chi2(double chi2);
// writes the figure; png: a 150-dpi PNG instead of SVG
void write_plot(const std::string& path, const PlotData& d, bool png);
