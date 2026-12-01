// fastCOND: summary statistics, the LD file's SNP list, matching, and LD rows.
#pragma once
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <memory>
#include <string>
#include <vector>

#include "util.hpp"

// one line of a GCTA .ma file (SNP A1 A2 freq b se p N); A1 is the effect allele
struct MaRow { string snp, a1, a2; double freq, b, se, p, n; string chr; long long bp = -1; double info = NAN; };   // chr/bp with CHR and BP; info with INFO
struct MaFile {
    vector<MaRow> rows;          // the usable lines, in file order
    vector<double> vp;           // each usable line's phenotypic variance, 2f(1-f)(N se^2 + N b^2 / (N - 1)) (GCTA's estimate)
    vector<double> chisq;        // (b / se)^2, for genomic control
    long long lines = 0, skipped_na = 0;
    bool by_name = true;         // false: the header named no known columns, read by GCTA's positions
    bool has_pos = false;        // CHR and BP columns present: matched against the LD file's positions too
    bool has_info = false;       // an INFO column (imputation quality: the dosage variance is about INFO x 2p(1-p))
};
MaFile read_ma(const string& path);

// one SNP of the LD file, in matrix order; the LD sign refers to allele2 (fastLD, LDstore v2)
struct LdSnp { string id, chr; long long bp; string a1, a2; };
struct LdInfo {
    vector<LdSnp> snps;
    vector<double> f2;           // allele2 frequency in the LD sample (NaN unknown): --ld-freq, or a Z-file column
    vector<double> var2;         // the dosage variance in the LD sample, when given (allele2_var: chromosome X, males 0/2)
    vector<double> info;         // the LD sample's info score (fastLD 1.2.0 --write-freq), NaN unknown
    bool has_info = false;       // the frequency file has an info column
    bool has_freq = false;
    long long n_samples = 0;
    bool bcor = false;
    int nb = 0;                  // BCOR bytes per value
    uint64_t corr_off = 0;
    string path;
};
// a chromosome name compared across files and shown in the plot: no "chr" prefix or leading zeros, upper case,
// 23/24/25/26 as X/Y/XY/MT (some GWAS programs and file names write X as 23)
string chrom_norm(string c);
LdInfo read_bcor_header(const string& path);
LdInfo read_z_file(const string& path, const string& ld_text_path);
// the LD sample's allele frequencies (rsid allele1 allele2 allele2_freq, by name; the order need not be the Z file's)
long long read_ld_freq(const string& path, LdInfo& ld);

// the SNPs analysed: in both files, effect allele one of the LD file's two alleles, in the LD file's order
struct Snps {
    vector<int> lidx;            // position in the LD file
    vector<int8_t> sign;         // +1 when the effect allele is the LD file's allele2, -1 when allele1
    vector<string> id, chr, refA, other;   // refA: the effect allele (EA); other: REF
    vector<long long> bp;
    vector<double> freq, b, se, n_o, info;   // info: NaN without an INFO column
    vector<double> ref_freq;     // the effect allele's frequency in the LD sample (NaN unknown)
    vector<double> ref_var;      // its dosage variance there (NaN unknown: 2p(1-p) is used)
    vector<double> info_ld;      // the LD sample's info score (NaN unknown)
    size_t size() const { return lidx.size(); }
};
// usable lines = dup + absent + bad_alleles + bad_pos + bad_freq + mono + analysed
struct MatchCounts { long long dup = 0, absent = 0, bad_alleles = 0, bad_pos = 0, bad_freq = 0, mono = 0, flipped = 0; };
// diff_freq: GCTA's --diff-freq; SNPs whose frequency differs from the LD sample's by more than it are dropped, and
// SNPs monomorphic in the LD sample too (only when the LD sample's frequencies are known)
Snps match_snps(const MaFile& ma, const LdInfo& ld, const string& out, double diff_freq, MatchCounts& mc);

// r(i, j) of analysed SNP i against every analysed SNP j, signs applied (effect alleles), r(i, i) = 1
class LdRows {
public:
    virtual ~LdRows() {}
    virtual void row(int i, vector<double>& out) = 0;
    virtual double bytes_held() const = 0;
    virtual string describe() const = 0;     // the format and how rows are read, for the log
    long long rows_read = 0;
};
std::unique_ptr<LdRows> open_ld(const LdInfo& info, const Snps& s, bool in_memory);
