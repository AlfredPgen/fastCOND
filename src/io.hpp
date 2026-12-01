// Summary statistics, the LD file's SNP list, their matching, and LD rows.
#pragma once
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <memory>
#include <string>
#include <unordered_set>
#include <vector>

#include "util.hpp"

// One SNP of the LD file, in matrix order, where the sign of r refers to allele2.
struct LdSnp { string id, chr; long long bp; string a1, a2; };
// The LD file's SNP list, with the LD sample's frequencies, dosage variances and info scores when given.
struct LdInfo {
    vector<LdSnp> snps;
    vector<double> f2, var2, info;
    bool has_info = false;
    bool has_freq = false;
    long long freq_matched = 0;
    long long n_samples = 0;
    bool bcor = false;
    int nb = 0;
    uint64_t corr_off = 0;
    string path;
};
// A chromosome name for comparing files: no chr prefix or leading zeros, upper case, 23 to 26 as X, Y, XY and MT.
string chrom_norm(string c);
LdInfo read_bcor_header(const string& path);
LdInfo read_z_file(const string& path, const string& ld_text_path);

// Finds a SNP of the LD file's list by its name.
class NameIndex {
    const vector<LdSnp>& snps;
    vector<int> slot;
    uint64_t mask = 0;
public:
    explicit NameIndex(const vector<LdSnp>& snps, const string& path);
    int find(const char* p, size_t n) const;
};
// Reads the LD sample's allele2 frequencies, dosage variances and info scores by SNP name.
void read_ld_freq(const string& path, LdInfo& ld, const NameIndex& names);

// One usable summary-statistics line of a SNP that is in the LD file.
struct MaRow { string a1, a2; double freq, b, se, p, n; string chr; long long bp = -1; double info = NAN; };
// The kept lines (at_ld: each LD SNP's line, or -1), the counts for the log, and all lines' Vp and chi-square if asked.
struct MaFile {
    vector<MaRow> rows;
    vector<int> at_ld;
    vector<double> vp, chisq;
    long long lines = 0, skipped_na = 0, absent = 0, dup = 0;
    bool has_pos = false;
    bool has_info = false;
};
// Reads the summary statistics and keeps the first usable line of every SNP of the LD file.
MaFile read_ma(const string& path, const LdInfo& ld, const NameIndex& names, bool all_lines);
// Returns the first word of every line of a file.
std::unordered_set<string> read_name_list(const string& path);

// The SNPs analysed, in the LD file's order, with sign +1 where the effect allele is the LD file's allele2, else -1.
struct Snps {
    vector<int> lidx;
    vector<int8_t> sign;
    vector<string> id, chr, refA, other;
    vector<long long> bp;
    vector<double> freq, b, se, n_o, info;
    vector<double> ref_freq, ref_var, info_ld;
    size_t size() const { return lidx.size(); }
};
struct MatchCounts { long long bad_alleles = 0, bad_pos = 0, bad_freq = 0, mono = 0, flipped = 0; };
// Matches the kept lines to the LD file's SNPs by alleles, position and frequency, and writes the mismatches.
Snps match_snps(const MaFile& ma, const LdInfo& ld, const string& out, double diff_freq, MatchCounts& mc);

// The LD between analysed SNPs, with the signs of their effect alleles applied.
class LdRows {
public:
    virtual ~LdRows() {}
    // Fills out with r(i, j) for every analysed SNP j, and 1 for j = i.
    virtual void row(int i, vector<double>& out) = 0;
    // Fills out with r(i, j) for the analysed SNPs js, which are ascending and all after i.
    virtual void tail(int i, const vector<int>& js, vector<double>& out);
    virtual string describe() const = 0;
    long long rows_read = 0;
};
std::unique_ptr<LdRows> open_ld(const LdInfo& info, const Snps& s, bool in_memory);
