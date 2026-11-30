#include "io.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <fstream>
#include <unordered_map>

#include "libdeflate.h"

#ifdef _WIN32
#define FSEEK64 _fseeki64
#else
#define FSEEK64 fseeko
#endif

static string read_all(const string& path) {
    FILE* f = fopen(path.c_str(), "rb");
    if (!f) die("cannot open " + path);
    FSEEK64(f, 0, SEEK_END);
#ifdef _WIN32
    const long long n = _ftelli64(f);
#else
    const long long n = ftello(f);
#endif
    FSEEK64(f, 0, SEEK_SET);
    string s((size_t)n, '\0');
    if (n && fread(&s[0], 1, (size_t)n, f) != (size_t)n) die("cannot read " + path);
    fclose(f);
    if (s.size() >= 2 && (unsigned char)s[0] == 0x1f && (unsigned char)s[1] == 0x8b) {   // gzip, one or more members
        libdeflate_decompressor* d = libdeflate_alloc_decompressor();
        string out;
        size_t pos = 0;
        while (pos < s.size()) {
            size_t cap = std::max<size_t>(1 << 20, (s.size() - pos) * 4), got = 0, used = 0;
            string part;
            for (;;) {
                part.resize(cap);
                const auto r = libdeflate_gzip_decompress_ex(d, s.data() + pos, s.size() - pos, &part[0], cap, &used, &got);
                if (r == LIBDEFLATE_SUCCESS) break;
                if (r != LIBDEFLATE_INSUFFICIENT_SPACE) die(path + ": not a valid gzip file");
                cap *= 2;
            }
            out.append(part.data(), got);
            pos += used;
        }
        libdeflate_free_decompressor(d);
        return out;
    }
    return s;
}
static vector<string> lines_of(const string& text) {
    vector<string> o;
    size_t i = 0;
    while (i < text.size()) {
        size_t j = text.find('\n', i);
        if (j == string::npos) j = text.size();
        o.push_back(text.substr(i, j - i));
        i = j + 1;
    }
    return o;
}

// Columns by name, in either convention (any case): SNP EA REF EA_FREQ BETA SE P N (effgwas) or SNP A1 A2 freq b se
// p N (GCTA); EA / A1 is the effect allele, EA_FREQ its frequency. Other columns are ignored. A header with neither
// set of names is read by position, as GCTA does. GCTA's rules: a line is skipped when BETA, SE or P is NA or "."
// or SE is "0"; N below 10 stops; alleles upper case.
MaFile read_ma(const string& path) {
    MaFile m;
    const vector<string> L = lines_of(read_all(path));
    if (L.empty()) die(path + ": empty");
    const vector<string> h = split_ws(L[0]);
    int c[8] = {-1, -1, -1, -1, -1, -1, -1, -1};   // SNP, EA, REF, EA_FREQ, BETA, SE, P, N
    const char* names[8][3] = {{"SNP", "SNP", "SNP"}, {"EA", "A1", "A1"}, {"REF", "A2", "A2"}, {"EA_FREQ", "FREQ", "FREQ"},
                               {"BETA", "B", "B"}, {"SE", "SE", "SE"}, {"P", "P", "P"}, {"N", "N", "N"}};
    for (size_t k = 0; k < h.size(); k++)
        for (int q = 0; q < 8; q++)
            for (int v = 0; v < 3; v++)
                if (c[q] < 0 && upper(h[k]) == names[q][v]) c[q] = (int)k;
    bool by_name = true;
    for (int q = 0; q < 8; q++) by_name &= c[q] >= 0;
    if (!by_name) {
        if (h.size() < 7) die(path + ": the header names neither SNP EA REF EA_FREQ BETA SE P N nor SNP A1 A2 freq b se p N");
        for (int q = 0; q < 8; q++) c[q] = q;
        warn(path + ": column names not recognised; columns read by position as SNP A1 A2 freq b se p N");
    }
    m.by_name = by_name;
    int cchr = -1, cbp = -1, cinfo = -1;   // optional CHR and BP (the matching then checks positions too), INFO
    if (by_name)
        for (size_t k = 0; k < h.size(); k++) {
            const string u = upper(h[k]);
            if (u == "CHR" && cchr < 0) cchr = (int)k;
            if ((u == "BP" || u == "POS") && cbp < 0) cbp = (int)k;
            if ((u == "INFO" || u == "IMPUTATIONINFO") && cinfo < 0) cinfo = (int)k;
        }
    m.has_pos = cchr >= 0 && cbp >= 0;
    m.has_info = cinfo >= 0;
    int need = std::max(std::max(cchr, cbp), cinfo) + 1;
    for (int q = 0; q < 8; q++) need = std::max(need, c[q] + 1);
    for (size_t i = 1; i < L.size(); i++) {
        const vector<string> f0 = split_ws(L[i]);
        if (f0.empty()) continue;
        m.lines++;
        if ((int)f0.size() < need) die(path + ": line " + std::to_string(i + 1) + " has " + std::to_string(f0.size()) + " fields, the header " + std::to_string(h.size()));
        string f[8];
        for (int q = 0; q < 8; q++) f[q] = f0[(size_t)c[q]];
        if (f[4] == "NA" || f[4] == "." || f[5] == "NA" || f[5] == "." || f[5] == "0" || f[6] == "NA" || f[6] == "." || f[7] == "NA" || f[7] == ".") {
            m.skipped_na++;
            continue;
        }
        MaRow r{f[0], upper(f[1]), upper(f[2]), atof(f[3].c_str()), atof(f[4].c_str()), atof(f[5].c_str()), atof(f[6].c_str()), atof(f[7].c_str()), "", -1};
        // values as numbers: "nan", "inf", or an SE written "0.0" are as missing as "NA"
        if (!std::isfinite(r.b) || !std::isfinite(r.se) || !(r.se > 0) || !std::isfinite(r.p) || !std::isfinite(r.n)) {
            m.skipped_na++;
            continue;
        }
        if (m.has_pos) { r.chr = f0[(size_t)cchr]; r.bp = atoll(f0[(size_t)cbp].c_str()); }
        if (m.has_info) {
            const string& v = f0[(size_t)cinfo];
            const double x = (v == "NA" || v == ".") ? NAN : atof(v.c_str());
            r.info = x > 0 ? std::min(x, 1.0) : NAN;
        }
        if (r.n < 10) die(path + ": line " + std::to_string(i + 1) + ": sample size below 10");
        const double h = 2.0 * r.freq * (1.0 - r.freq);
        const double vp = h * r.n * r.se * r.se + h * r.b * r.b * r.n / (r.n - 1.0);
        if (vp < 0) die(path + ": line " + std::to_string(i + 1) + ": negative variance");
        m.vp.push_back(vp);
        m.chisq.push_back(r.b * r.b / (r.se * r.se));
        m.rows.push_back(std::move(r));
    }
    if (m.rows.empty()) die(path + ": no usable line");
    return m;
}

static uint64_t u64(const uint8_t* p) { uint64_t v; memcpy(&v, p, 8); return v; }
static uint32_t u32(const uint8_t* p) { uint32_t v; memcpy(&v, p, 4); return v; }
static uint16_t u16(const uint8_t* p) { uint16_t v; memcpy(&v, p, 2); return v; }

LdInfo read_bcor_header(const string& path) {
    LdInfo info;
    info.path = path;
    info.bcor = true;
    FILE* f = fopen(path.c_str(), "rb");
    if (!f) die("cannot open " + path);
    uint8_t h[32];
    if (fread(h, 1, 32, f) != 32 || memcmp(h, "bcor1.1", 7) != 0) die(path + " is not a BCOR v1.1 file");
    info.n_samples = u32(h + 15);
    const uint32_t M = u32(h + 19);
    const int code = h[23];
    info.nb = code == 3 ? 1 : code == 0 ? 2 : code == 1 ? 4 : code == 2 ? 8 : 0;
    if (!info.nb) die(path + ": unknown BCOR compression code " + std::to_string(code));
    info.corr_off = u64(h + 24);
    if (info.corr_off < 32) die(path + ": bad correlation offset");
    vector<uint8_t> meta(info.corr_off - 32);
    if (!meta.empty() && fread(meta.data(), 1, meta.size(), f) != meta.size()) die(path + ": truncated SNP list");
    fclose(f);
    size_t p = 0;
    auto need = [&](size_t n) { if (p + n > meta.size()) die(path + ": truncated SNP list"); };
    info.snps.resize(M);
    for (uint32_t i = 0; i < M; i++) {
        need(8); p += 8;                                         // record length, index
        need(2); const uint16_t l1 = u16(&meta[p]); p += 2;
        need(l1); info.snps[i].id.assign((const char*)&meta[p], l1); p += l1;
        need(4); info.snps[i].bp = u32(&meta[p]); p += 4;
        need(2); const uint16_t l2 = u16(&meta[p]); p += 2;
        need(l2); info.snps[i].chr.assign((const char*)&meta[p], l2); p += l2;
        need(4); const uint32_t l3 = u32(&meta[p]); p += 4;
        need(l3); info.snps[i].a1 = upper(string((const char*)&meta[p], l3)); p += l3;
        need(4); const uint32_t l4 = u32(&meta[p]); p += 4;
        need(l4); info.snps[i].a2 = upper(string((const char*)&meta[p], l4)); p += l4;
    }
    info.f2.assign(M, std::nan(""));
    return info;
}

LdInfo read_z_file(const string& path, const string& ld_text_path) {
    LdInfo info;
    info.path = ld_text_path;
    const vector<string> L = lines_of(read_all(path));
    if (L.empty()) die(path + ": empty Z file");
    const vector<string> h = split_ws(L[0]);
    auto col = [&](const char* n) {
        for (size_t k = 0; k < h.size(); k++) if (h[k] == n) return (int)k;
        die(path + ": no column '" + n + "' (a Z file: rsid chromosome position allele1 allele2)");
    };
    const int ci = col("rsid"), cc = col("chromosome"), cp = col("position"), c1 = col("allele1"), c2 = col("allele2");
    int cf = -1;   // optional: the LD sample's allele2 frequency
    for (size_t k = 0; k < h.size(); k++) if (h[k] == "allele2_freq") cf = (int)k;
    for (size_t i = 1; i < L.size(); i++) {
        const vector<string> f = split_ws(L[i]);
        if (f.empty()) continue;
        if ((int)f.size() <= std::max({ci, cc, cp, c1, c2, cf})) die(path + ": line " + std::to_string(i + 1) + " is short");
        info.snps.push_back({f[ci], f[cc], atoll(f[cp].c_str()), upper(f[c1]), upper(f[c2])});
        info.f2.push_back(cf >= 0 && f[cf] != "NA" && f[cf] != "nan" ? atof(f[cf].c_str()) : std::nan(""));
    }
    info.has_freq = cf >= 0;
    return info;
}

long long read_ld_freq(const string& path, LdInfo& ld) {
    const vector<string> L = lines_of(read_all(path));
    if (L.empty()) die(path + ": empty");
    const vector<string> h = split_ws(L[0]);
    int ci = -1, c1 = -1, c2 = -1, cf = -1, cv = -1, cn = -1;
    for (size_t k = 0; k < h.size(); k++) {
        if (h[k] == "rsid" || h[k] == "SNP") ci = (int)k;
        if (h[k] == "allele1") c1 = (int)k;
        if (h[k] == "allele2") c2 = (int)k;
        if (h[k] == "allele2_freq") cf = (int)k;
        if (h[k] == "allele2_var") cv = (int)k;   // optional: the dosage variance (X with males 0/2 is not 2p(1-p))
        if (h[k] == "info") cn = (int)k;          // optional: the info score (fastLD 1.2.0)
    }
    if (ci < 0 || c1 < 0 || c2 < 0 || cf < 0) die(path + ": needs the columns rsid allele1 allele2 allele2_freq (allele2_var, info optional)");
    std::unordered_map<string, size_t> at;
    for (size_t l = 0; l < ld.snps.size(); l++) at.emplace(ld.snps[l].id, l);
    ld.f2.assign(ld.snps.size(), std::nan(""));
    ld.var2.assign(ld.snps.size(), std::nan(""));
    ld.info.assign(ld.snps.size(), std::nan(""));
    ld.has_info = cn >= 0;
    long long n = 0;
    for (size_t i = 1; i < L.size(); i++) {
        const vector<string> f = split_ws(L[i]);
        if (f.empty()) continue;
        if ((int)f.size() <= std::max({ci, c1, c2, cf, cv, cn})) die(path + ": line " + std::to_string(i + 1) + " is short");
        auto it = at.find(f[ci]);
        if (it == at.end() || f[cf] == "NA" || f[cf] == "nan") continue;
        const LdSnp& q = ld.snps[it->second];
        const string a1 = upper(f[c1]), a2 = upper(f[c2]);
        const double v = atof(f[cf].c_str());
        if (a1 == q.a1 && a2 == q.a2) ld.f2[it->second] = v;
        else if (a1 == q.a2 && a2 == q.a1) ld.f2[it->second] = 1.0 - v;
        else continue;
        if (cv >= 0 && f[cv] != "NA" && f[cv] != "nan") ld.var2[it->second] = atof(f[cv].c_str());
        if (cn >= 0 && f[cn] != "NA" && f[cn] != "nan") ld.info[it->second] = atof(f[cn].c_str());   // symmetric in the alleles
        n++;
    }
    ld.has_freq = true;
    return n;
}

// chromosome names as fastLD reads them: "chr9" = "09" = "9" (CKB's BGEN indexes pad to two digits); PLINK's 23-26 are
// X, Y, XY and MT
static string chrom_norm(string c) {
    if (c.size() > 3 && (c.compare(0, 3, "chr") == 0 || c.compare(0, 3, "CHR") == 0)) c = c.substr(3);
    size_t z = 0;
    while (z + 1 < c.size() && c[z] == '0') z++;
    c = upper(c.substr(z));
    if (c == "23") return "X";
    if (c == "24") return "Y";
    if (c == "25") return "XY";
    if (c == "26" || c == "M") return "MT";
    return c;
}

// The LD file's SNP list (the Z file given to fastLD, or the list inside a BCOR file) is the matrix's row order. Each
// summary-statistics SNP is matched to its row by name; both alleles must be the row's two alleles (the sign follows
// which one is the effect allele); with CHR and BP in the summary statistics the position must agree too.
Snps match_snps(const MaFile& ma, const LdInfo& ld, const string& out, double diff_freq, MatchCounts& mc) {
    std::unordered_map<string, int> at;
    at.reserve(ma.rows.size() * 2);
    for (size_t i = 0; i < ma.rows.size(); i++) at.emplace(ma.rows[i].snp, (int)i);   // the first line of a repeated SNP
    std::unordered_map<string, int> in_ld;
    in_ld.reserve(ld.snps.size() * 2);
    for (size_t l = 0; l < ld.snps.size(); l++)
        if (!in_ld.emplace(ld.snps[l].id, (int)l).second)
            die(ld.path + ": SNP " + ld.snps[l].id + " appears twice in the LD file's SNP list (rows " + std::to_string(in_ld[ld.snps[l].id] + 1) + " and " +
                std::to_string(l + 1) + "): its matrix row would be ambiguous");
    Snps s;
    string bad = "SNP\tEA\tREF\tLD_ALLELE1\tLD_ALLELE2\tLD_CHR\tLD_BP\tPROBLEM\n";
    string badf = "SNP\tEA\tEA_FREQ\tEA_FREQ_LD\tPROBLEM\n";
    for (size_t l = 0; l < ld.snps.size(); l++) {
        const LdSnp& q = ld.snps[l];
        auto it = at.find(q.id);
        if (it == at.end()) continue;
        const MaRow& r = ma.rows[(size_t)it->second];
        const bool ok_alleles = (r.a1 == q.a2 && r.a2 == q.a1) || (r.a1 == q.a1 && r.a2 == q.a2);
        const bool ok_pos = !ma.has_pos || (chrom_norm(r.chr) == chrom_norm(q.chr) && r.bp == q.bp);
        if (!ok_alleles || !ok_pos) {
            bad += q.id + "\t" + r.a1 + "\t" + r.a2 + "\t" + q.a1 + "\t" + q.a2 + "\t" + q.chr + "\t" + std::to_string(q.bp) + "\t" +
                   (ok_alleles ? "position" : "alleles") + "\n";
            (ok_alleles ? mc.bad_pos : mc.bad_alleles)++;
            continue;
        }
        // GCTA: the frequency in the LD sample (of the effect allele) against the GWAS's; monomorphic SNPs have no LD
        const double f2 = l < ld.f2.size() ? ld.f2[l] : std::nan("");
        const double fref = std::isnan(f2) ? std::nan("") : (r.a1 == q.a2 ? f2 : 1.0 - f2);
        if (ld.has_freq && !std::isnan(fref)) {
            const bool mono = fref <= 0.0 || fref >= 1.0;
            if (mono || std::fabs(fref - r.freq) > diff_freq) {
                badf += q.id + "\t" + r.a1 + "\t" + gcta_num(r.freq) + "\t" + gcta_num(fref) + "\t" + (mono ? "monomorphic in the LD sample" : "frequency difference") + "\n";
                (mono ? mc.mono : mc.bad_freq)++;
                continue;
            }
        }
        s.lidx.push_back((int)l);
        s.sign.push_back(r.a1 == q.a2 ? 1 : -1);
        mc.flipped += r.a1 == q.a1;
        s.id.push_back(q.id); s.chr.push_back(ma.has_pos ? r.chr : q.chr); s.bp.push_back(q.bp);   // CHR: the GWAS's own name
        s.refA.push_back(r.a1); s.other.push_back(r.a1 == q.a2 ? q.a1 : q.a2);
        s.freq.push_back(r.freq); s.b.push_back(r.b); s.se.push_back(r.se); s.n_o.push_back(r.n); s.info.push_back(r.info);
        s.ref_freq.push_back(fref);
        s.ref_var.push_back(l < ld.var2.size() ? ld.var2[l] : std::nan(""));
        s.info_ld.push_back(l < ld.info.size() ? ld.info[l] : std::nan(""));
    }
    mc.dup = (long long)(ma.rows.size() - at.size());
    for (auto& e : at) mc.absent += !in_ld.count(e.first);
    if (mc.bad_alleles + mc.bad_pos) {
        FILE* f = fopen((out + ".badsnps.tsv").c_str(), "wb");
        if (!f) die("cannot write " + out + ".badsnps.tsv");
        fputs(bad.c_str(), f);
        fclose(f);
        add_output("Allele or position mismatches", out + ".badsnps.tsv");
    }
    if (mc.bad_freq + mc.mono) {
        FILE* f = fopen((out + ".freq_badsnps.tsv").c_str(), "wb");
        if (!f) die("cannot write " + out + ".freq_badsnps.tsv");
        fputs(badf.c_str(), f);
        fclose(f);
        add_output("Frequency check failures", out + ".freq_badsnps.tsv");
    }
    return s;
}

// ---------------------------------------------------------------- LD rows
static const double kNaN = std::nan("");
namespace {
struct Decoder {
    int nb;
    double scale;
    uint64_t na;
    explicit Decoder(int nb_) : nb(nb_), scale(std::ldexp(1.0, 8 * nb_ - 2)), na((uint64_t)0xD0 << (8 * (nb_ - 1))) {}
    double operator()(const uint8_t* p) const {
        uint64_t v = 0;
        memcpy(&v, p, (size_t)nb);   // little endian
        if (v == na) return kNaN;
        return (double)v / scale - 1.0;
    }
};

// BCOR: the strict lower triangle by column; value (y, x), y > x, is number start(x) + (y - x - 1)
class BcorRows : public LdRows {
    FILE* f = nullptr;
    LdInfo info;
    const Snps& s;
    Decoder dec;
    uint64_t M;
    vector<uint8_t> all;                 // the whole triangle, with --ld-in-memory
    vector<uint8_t> buf;
    uint64_t b0 = 0, b1 = 0;             // file bytes held in buf
    uint64_t start(uint64_t x) const { return x * (2 * M - x - 1) / 2; }
    const uint8_t* at(uint64_t idx) {    // value idx, through a 4 KB window
        const uint64_t off = info.corr_off + idx * (uint64_t)info.nb;
        if (!all.empty()) return &all[idx * (uint64_t)info.nb];
        if (off < b0 || off + (uint64_t)info.nb > b1) {
            const size_t want = 4096;
            buf.resize(want);
            if (FSEEK64(f, (long long)off, SEEK_SET) != 0) die(info.path + ": seek failed");
            const size_t got = fread(buf.data(), 1, want, f);
            if (got < (size_t)info.nb) die(info.path + " is truncated");
            b0 = off;
            b1 = off + got;
        }
        return &buf[off - b0];
    }
public:
    BcorRows(const LdInfo& i, const Snps& s_, bool in_memory) : info(i), s(s_), dec(i.nb), M(i.snps.size()) {
        f = fopen(info.path.c_str(), "rb");
        if (!f) die("cannot open " + info.path);
        if (in_memory && M > 1) {
            const uint64_t n = M * (M - 1) / 2 * (uint64_t)info.nb;
            all.resize(n);
            FSEEK64(f, (long long)info.corr_off, SEEK_SET);
            if (fread(all.data(), 1, n, f) != n) die(info.path + " is truncated");
        }
    }
    ~BcorRows() override { if (f) fclose(f); }
    double bytes_held() const override { return (double)all.size() + (double)buf.size(); }
    string describe() const override {
        return "BCOR, " + std::to_string(info.nb) + "-byte values, " + (all.empty() ? "rows read when needed" : "held in memory");
    }
    void row(int i, vector<double>& out) override {
        rows_read++;
        const size_t m = s.size();
        out.assign(m, 0.0);
        const uint64_t li = (uint64_t)s.lidx[(size_t)i];
        // earlier SNPs: one value in each of their columns
        size_t j = 0;
        for (; j < m && (uint64_t)s.lidx[j] < li; j++) out[j] = dec(at(start((uint64_t)s.lidx[j]) + (li - (uint64_t)s.lidx[j] - 1)));
        out[j] = 1.0;   // j == i
        j++;
        // later SNPs: column li, contiguous
        if (j < m) {
            const uint64_t c0 = start(li);
            if (all.empty()) {
                const uint64_t first = c0 + ((uint64_t)s.lidx[j] - li - 1), last = c0 + ((uint64_t)s.lidx[m - 1] - li - 1);
                const size_t n = (size_t)((last - first + 1) * (uint64_t)info.nb);
                vector<uint8_t> blk(n);
                if (FSEEK64(f, (long long)(info.corr_off + first * (uint64_t)info.nb), SEEK_SET) != 0 || fread(blk.data(), 1, n, f) != n) die(info.path + " is truncated");
                b0 = b1 = 0;
                for (; j < m; j++) out[j] = dec(&blk[(size_t)((c0 + ((uint64_t)s.lidx[j] - li - 1) - first) * (uint64_t)info.nb)]);
            } else
                for (; j < m; j++) out[j] = dec(at(c0 + ((uint64_t)s.lidx[j] - li - 1)));
        }
        const double si = (double)s.sign[(size_t)i];
        for (size_t k = 0; k < m; k++) out[k] *= si * (double)s.sign[k];
    }
};

// a decimal number as fastLD writes it ([-]d[.ddd][e[+-]dd]): the digits as an integer m (exact below 2^53) scaled by
// an exact power of ten in one IEEE operation, which rounds as strtod does; anything else goes to strtod
static double parse_num(const char* p, const char* q) {
    static const double P10[] = {1e0, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9, 1e10, 1e11, 1e12, 1e13, 1e14, 1e15, 1e16, 1e17, 1e18, 1e19, 1e20, 1e21, 1e22};
    const char* s = p;
    bool neg = false;
    if (s < q && (*s == '-' || *s == '+')) { neg = *s == '-'; s++; }
    unsigned long long mant = 0;
    int nd = 0, frac = 0;
    bool any = false;
    while (s < q && *s >= '0' && *s <= '9') { mant = mant * 10 + (unsigned)(*s - '0'); nd++; s++; any = true; }
    if (s < q && *s == '.') {
        s++;
        while (s < q && *s >= '0' && *s <= '9') { mant = mant * 10 + (unsigned)(*s - '0'); nd++; frac++; s++; any = true; }
    }
    int ex = 0;
    if (s < q && (*s == 'e' || *s == 'E')) {
        s++;
        bool eneg = false;
        if (s < q && (*s == '-' || *s == '+')) { eneg = *s == '-'; s++; }
        if (s >= q || *s < '0' || *s > '9') return strtod(p, nullptr);
        while (s < q && *s >= '0' && *s <= '9') { ex = ex * 10 + (*s - '0'); s++; if (ex > 1000) return strtod(p, nullptr); }
        if (eneg) ex = -ex;
    }
    if (!any || s != q || nd > 15) return strtod(p, nullptr);
    const int e10 = ex - frac;
    double v = (double)mant;
    if (e10 >= 0 && e10 <= 22) v *= P10[e10];
    else if (e10 < 0 && e10 >= -22) v /= P10[-e10];
    else return strtod(p, nullptr);
    return neg ? -v : v;
}

// one text row: M values (fastLD: space separated, a trailing space, "nan" / "-nan" for NA); the analysed columns
// (keep[c] >= 0) into out, signs applied
static void parse_text_row(const char* p, const char* end, size_t M, const vector<int>& keep, const Snps& s, int8_t si,
                           double* out, const string& path, size_t r) {
    for (size_t c = 0; c < M; c++) {
        while (p < end && (*p == ' ' || *p == '\t' || *p == '\r')) p++;
        if (p >= end || *p == '\n') die(path + ": row " + std::to_string(r + 1) + " has " + std::to_string(c) + " values, expected " + std::to_string(M) + " (the Z file's SNPs)");
        const char* q = p;
        while (q < end && *q != ' ' && *q != '\t' && *q != '\n' && *q != '\r') q++;
        if (keep[c] >= 0) {
            double v;
            if (q - p >= 3 && (strncmp(p, "nan", 3) == 0 || strncmp(p, "-na", 3) == 0)) v = kNaN;
            else v = parse_num(p, q);
            out[keep[c]] = v * (double)(si * s.sign[(size_t)keep[c]]);
        }
        p = q;
    }
    while (p < end && (*p == ' ' || *p == '\t' || *p == '\r')) p++;
    if (p < end && *p != '\n') die(path + ": row " + std::to_string(r + 1) + " has more than " + std::to_string(M) + " values (the Z file's SNPs)");
}

// plain text: one pass records where each line starts; a row is parsed when the analysis asks for it
class TextIndexRows : public LdRows {
    FILE* f = nullptr;
    string path;
    const Snps& s;
    size_t M;
    vector<int> keep;
    vector<long long> start;            // byte offset of each matrix row
    string line;
public:
    TextIndexRows(const LdInfo& info, const Snps& s_) : path(info.path), s(s_), M(info.snps.size()), keep(info.snps.size(), -1) {
        for (size_t k = 0; k < s.size(); k++) keep[(size_t)s.lidx[k]] = (int)k;
        f = fopen(path.c_str(), "rb");
        if (!f) die("cannot open " + path);
        vector<char> buf(16 << 20);
        long long off = 0;
        bool at_start = true;
        size_t got;
        while ((got = fread(buf.data(), 1, buf.size(), f)) > 0) {
            const char* p = buf.data();
            const char* end = p + got;
            while (p < end) {   // memchr finds each line end with vector instructions
                if (at_start) { start.push_back(off + (long long)(p - buf.data())); at_start = false; }
                const char* nl = (const char*)memchr(p, '\n', (size_t)(end - p));
                if (!nl) break;
                at_start = true;
                p = nl + 1;
            }
            off += (long long)got;
        }
        if (start.size() != M) die(path + ": " + std::to_string(start.size()) + " rows, but the Z file has " + std::to_string(M) + " SNPs");
        start.push_back(off);
    }
    ~TextIndexRows() override { if (f) fclose(f); }
    double bytes_held() const override { return (double)start.size() * 8.0 + (double)line.capacity(); }
    string describe() const override { return "text, rows read when needed"; }
    void row(int i, vector<double>& out) override {
        rows_read++;
        const size_t r = (size_t)s.lidx[(size_t)i];
        const long long a = start[r], b = start[r + 1];
        line.resize((size_t)(b - a));
        if (FSEEK64(f, a, SEEK_SET) != 0 || fread(&line[0], 1, line.size(), f) != line.size()) die(path + ": cannot read row " + std::to_string(r + 1));
        out.assign(s.size(), 0.0);
        parse_text_row(line.data(), line.data() + line.size(), M, keep, s, s.sign[(size_t)i], out.data(), path, r);
    }
};

// gzipped text as fastLD writes it, one gzip member per row: one pass records where each member starts; a row is
// decompressed and parsed when the analysis asks for it. ok = false when a member holds more than one row.
class GzIndexRows : public LdRows {
    FILE* f = nullptr;
    string path;
    const Snps& s;
    size_t M;
    vector<int> keep;
    vector<long long> moff;             // file offset of each row's member, and the end
    libdeflate_decompressor* d = nullptr;
    vector<uint8_t> comp;
    string line;
public:
    bool ok = true;
    GzIndexRows(const LdInfo& info, const Snps& s_) : path(info.path), s(s_), M(info.snps.size()), keep(info.snps.size(), -1) {
        for (size_t k = 0; k < s.size(); k++) keep[(size_t)s.lidx[k]] = (int)k;
        f = fopen(path.c_str(), "rb");
        if (!f) die("cannot open " + path);
        d = libdeflate_alloc_decompressor();
        vector<uint8_t> buf(64 << 20);
        size_t have = 0, pos = 0;
        long long base = 0;                       // file offset of buf[0]
        bool eof = false;
        line.resize(M * 40 + 1024);               // one row; a larger member is not one row
        for (;;) {
            if (!eof && have - pos < (16 << 20)) {   // keep at least 16 MB ahead
                memmove(buf.data(), buf.data() + pos, have - pos);
                base += (long long)pos;
                have -= pos;
                pos = 0;
                const size_t got = fread(buf.data() + have, 1, buf.size() - have, f);
                have += got;
                eof = got == 0 || have < buf.size();
            }
            if (pos >= have) break;
            size_t used = 0, out = 0;
            const auto r = libdeflate_gzip_decompress_ex(d, buf.data() + pos, have - pos, &line[0], line.size(), &used, &out);
            if (r == LIBDEFLATE_INSUFFICIENT_SPACE) { ok = false; return; }
            if (r != LIBDEFLATE_SUCCESS) die(path + ": not a valid gzip file (member " + std::to_string(moff.size() + 1) + ")");
            if (out == 0 || line[out - 1] != '\n' || memchr(line.data(), '\n', out - 1)) { ok = false; return; }
            moff.push_back(base + (long long)pos);
            pos += used;
        }
        if (moff.size() != M) die(path + ": " + std::to_string(moff.size()) + " rows, but the Z file has " + std::to_string(M) + " SNPs");
        moff.push_back(base + (long long)pos);
    }
    ~GzIndexRows() override { if (f) fclose(f); if (d) libdeflate_free_decompressor(d); }
    double bytes_held() const override { return (double)moff.size() * 8.0 + (double)line.capacity() + (double)comp.capacity(); }
    string describe() const override { return "gzip text, one member per row, rows read when needed"; }
    void row(int i, vector<double>& out) override {
        rows_read++;
        const size_t r = (size_t)s.lidx[(size_t)i];
        comp.resize((size_t)(moff[r + 1] - moff[r]));
        if (FSEEK64(f, moff[r], SEEK_SET) != 0 || fread(comp.data(), 1, comp.size(), f) != comp.size()) die(path + ": cannot read row " + std::to_string(r + 1));
        size_t got = 0;
        if (libdeflate_gzip_decompress(d, comp.data(), comp.size(), &line[0], line.size(), &got) != LIBDEFLATE_SUCCESS) die(path + ": row " + std::to_string(r + 1) + " does not decompress");
        out.assign(s.size(), 0.0);
        parse_text_row(line.data(), line.data() + got, M, keep, s, s.sign[(size_t)i], out.data(), path, r);
    }
};

// a gzipped text written some other way (one member): decompressed and parsed whole, kept in float (half the memory
// of double; the user, 2026-11-30: a change in the sixth digit is allowed when it saves time or memory)
class TextFullRows : public LdRows {
    vector<float> R;
    size_t m;
public:
    TextFullRows(const LdInfo& info, const Snps& s) : m(s.size()) {
        const string text = read_all(info.path);
        const size_t M = info.snps.size();
        vector<int> keep(M, -1);
        for (size_t k = 0; k < m; k++) keep[(size_t)s.lidx[k]] = (int)k;
        R.assign(m * m, 0.0f);
        vector<double> scratch(m);
        const char* p = text.data();
        const char* end = p + text.size();
        for (size_t r = 0; r < M; r++) {
            const char* e = (const char*)memchr(p, '\n', (size_t)(end - p));
            if (!e) e = end;
            if (keep[r] >= 0) {
                parse_text_row(p, e, M, keep, s, s.sign[(size_t)keep[r]], scratch.data(), info.path, r);
                for (size_t c = 0; c < m; c++) R[(size_t)keep[r] * m + c] = (float)scratch[c];
            }
            if (e >= end && r + 1 < M) die(info.path + ": " + std::to_string(r + 1) + " rows, but the Z file has " + std::to_string(M) + " SNPs");
            p = e + 1;
        }
    }
    double bytes_held() const override { return (double)R.size() * 4.0; }
    string describe() const override { return "gzip text, held in memory"; }
    void row(int i, vector<double>& out) override {
        rows_read++;
        out.assign(R.begin() + (long long)((size_t)i * m), R.begin() + (long long)((size_t)i * m + m));
    }
};
}   // namespace

std::unique_ptr<LdRows> open_ld(const LdInfo& info, const Snps& s, bool in_memory) {
    if (info.bcor) return std::unique_ptr<LdRows>(new BcorRows(info, s, in_memory));
    const size_t n = info.path.size();
    if (n > 3 && info.path.compare(n - 3, 3, ".gz") == 0) {
        std::unique_ptr<GzIndexRows> g(new GzIndexRows(info, s));
        if (g->ok) return std::unique_ptr<LdRows>(g.release());
        warn(info.path + ": not one gzip member per row (fastLD's format); the whole matrix is decompressed into memory (" +
             fmt_bytes((double)s.size() * (double)s.size() * 4.0) + ")");
        return std::unique_ptr<LdRows>(new TextFullRows(info, s));
    }
    return std::unique_ptr<LdRows>(new TextIndexRows(info, s));   // --ld-in-memory applies to BCOR files only
}
