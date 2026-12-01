// The --plot figure: the region in up to three panels over position, as SVG or PNG.
#pragma once
#include <string>
#include <utility>
#include <vector>

// Per SNP its position, -log10 P (marginal and conditional) and largest r2 with a signal, and the credible sets.
struct PlotData {
    std::string chr;
    double p_cut = 5e-8;
    std::vector<double> mb;
    std::vector<double> lp;
    std::vector<double> lpc;
    std::vector<double> r2;
    std::vector<int> sig;
    std::vector<std::string> sig_name;
    std::vector<double> sig_lpc;
    std::vector<std::vector<std::pair<int, double>>> cs;
    bool cond = false;
    bool cs_panel = false;
    std::string cond_name = "Conditional";
};
// Returns -log10 of the upper tail of a 1-df chi-square, without underflow.
double neglog10p_chi2(double chi2);
// Writes the figure as SVG, or as a 150-dpi PNG.
void write_plot(const std::string& path, const PlotData& d, bool png);
