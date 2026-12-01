#include "io.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <system_error>
#include <thread>

#include "libdeflate.h"

#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <windows.h>
#define FSEEK64 _fseeki64
#define FTELL64 _ftelli64
#else
#include <cerrno>
#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>
#define FSEEK64 fseeko
#define FTELL64 ftello
#endif

namespace {
const double kNaN = std::nan("");

// Reads a text file line by line: plain text, or gzip with any number of members, one member at a time.
class LineReader {
    string path;
    FILE* f = nullptr;
    bool gz = false, in_eof = false;
    vector<char> text;
    size_t pos = 0, have = 0;
    vector<unsigned char> in;
    size_t ipos = 0, ihave = 0;
    libdeflate_decompressor* d = nullptr;

    size_t read_some(void* buf, size_t n) {
        const size_t got = fread(buf, 1, n, f);
        if (got == 0) {
            if (ferror(f)) die("cannot read " + path);
            in_eof = true;
        }
        return got;
    }
    void more_input(bool all) {
        if (ipos > 0) {
            memmove(in.data(), in.data() + ipos, ihave - ipos);
            ihave -= ipos;
            ipos = 0;
        }
        if (all) {
            const long long at = FTELL64(f);
            FSEEK64(f, 0, SEEK_END);
            const long long end = FTELL64(f);
            FSEEK64(f, at, SEEK_SET);
            if (at >= 0 && end > at) in.resize(ihave + (size_t)(end - at) + 1);
        }
        do {
            if (ihave == in.size()) in.resize(in.size() * 2);
            ihave += read_some(in.data() + ihave, in.size() - ihave);
        } while (all && !in_eof);
    }
    void compact() {
        if (pos == 0) return;
        memmove(text.data(), text.data() + pos, have - pos);
        have -= pos;
        pos = 0;
    }
    // Adds text to the buffer and returns false at the end of the file.
    bool fill() {
        if (!gz) {
            if (in_eof) return false;
            compact();
            if (have == text.size()) text.resize(text.size() * 2);
            const size_t got = read_some(text.data() + have, text.size() - have);
            have += got;
            return got > 0;
        }
        for (;;) {
            if (ihave - ipos < (64u << 10) && !in_eof) more_input(false);
            if (ipos == ihave) return false;
            compact();
            if (text.size() - have < (256u << 10)) text.resize(std::max(text.size() * 2, have + (1u << 20)));
            size_t used = 0, got = 0;
            const libdeflate_result r = libdeflate_gzip_decompress_ex(d, in.data() + ipos, ihave - ipos, text.data() + have, text.size() - have, &used, &got);
            if (r == LIBDEFLATE_SUCCESS) {
                ipos += used;
                have += got;
                if (in_eof && ipos == ihave) {
                    vector<unsigned char>().swap(in);
                    ipos = ihave = 0;
                }
                if (got) return true;
                continue;
            }
            if (r == LIBDEFLATE_INSUFFICIENT_SPACE) {
                text.resize(text.size() * 2);
                continue;
            }
            if (in_eof) die(path + ": not a valid gzip file");
            // A member larger than the window: widen it, and past 16 MB read the rest of the file.
            if (in.size() < (16u << 20)) {
                in.resize(in.size() * 4);
                more_input(false);
            } else {
                more_input(true);
                uint32_t isize = 0;
                if (ihave >= 4) memcpy(&isize, &in[ihave - 4], 4);
                if (text.size() - have < (size_t)isize + 1) text.resize(have + (size_t)isize + 1);
            }
        }
    }

public:
    long long line_no = 0;
    explicit LineReader(const string& path_) : path(path_) {
        f = fopen(path.c_str(), "rb");
        if (!f) die("cannot open " + path);
        in.resize(1u << 20);
        ihave = read_some(in.data(), in.size());
        gz = ihave >= 2 && in[0] == 0x1f && in[1] == 0x8b;
        text.resize(1u << 20);
        if (gz) d = libdeflate_alloc_decompressor();
        else {
            memcpy(text.data(), in.data(), ihave);
            have = ihave;
            vector<unsigned char>().swap(in);
        }
    }
    ~LineReader() {
        if (f) fclose(f);
        if (d) libdeflate_free_decompressor(d);
    }
    LineReader(const LineReader&) = delete;
    LineReader& operator=(const LineReader&) = delete;
    // Gives the next line as [p, q) without its line end, valid until the next call.
    bool next(const char*& p, const char*& q) {
        for (;;) {
            const char* b = text.data() + pos;
            const char* nl = (const char*)memchr(b, '\n', have - pos);
            if (nl) {
                p = b;
                q = nl;
                pos = (size_t)(nl - text.data()) + 1;
                break;
            }
            if (fill()) continue;
            if (pos == have) return false;
            p = text.data() + pos;
            q = text.data() + have;
            pos = have;
            break;
        }
        if (q > p && q[-1] == '\r') q--;
        if (line_no++ == 0 && q - p >= 3 && (unsigned char)p[0] == 0xEF && (unsigned char)p[1] == 0xBB && (unsigned char)p[2] == 0xBF) p += 3;
        return true;
    }
};

// One field of a line.
struct Tok {
    const char* p;
    size_t n;
    bool is(const char* s) const { return strlen(s) == n && memcmp(p, s, n) == 0; }
    bool na() const { return is("NA") || is("."); }
    string str() const { return string(p, n); }
    bool num(double& v) const { return to_double(p, p + n, v); }
};
inline bool blank(char c) { return c == ' ' || c == '\t' || c == '\r'; }
void split_fields(const char* p, const char* q, vector<Tok>& f) {
    f.clear();
    while (p < q) {
        while (p < q && blank(*p)) p++;
        const char* s = p;
        while (p < q && !blank(*p)) p++;
        if (p > s) f.push_back({s, (size_t)(p - s)});
    }
}
// Finds field k (from 0) of a line without splitting the rest.
bool field_at(const char* p, const char* q, int k, Tok& t) {
    for (int i = 0;; i++) {
        while (p < q && blank(*p)) p++;
        const char* s = p;
        while (p < q && !blank(*p)) p++;
        if (p == s) return false;
        if (i == k) {
            t = {s, (size_t)(p - s)};
            return true;
        }
    }
}
uint64_t name_hash(const char* p, size_t n) {
    uint64_t h = 1469598103934665603ull;
    for (size_t i = 0; i < n; i++) {
        h ^= (unsigned char)p[i];
        h *= 1099511628211ull;
    }
    return h ^ (h >> 29);
}
uint64_t file_size(const string& path) {
    FILE* f = fopen(path.c_str(), "rb");
    if (!f) die("cannot open " + path);
    FSEEK64(f, 0, SEEK_END);
    const long long n = FTELL64(f);
    fclose(f);
    if (n < 0) die("cannot read " + path);
    return (uint64_t)n;
}
}

NameIndex::NameIndex(const vector<LdSnp>& snps_, const string& path) : snps(snps_) {
    size_t cap = 16;
    while (cap < snps.size() * 2) cap *= 2;
    slot.assign(cap, -1);
    mask = cap - 1;
    for (size_t l = 0; l < snps.size(); l++) {
        const string& id = snps[l].id;
        uint64_t k = name_hash(id.data(), id.size()) & mask;
        for (; slot[k] >= 0; k = (k + 1) & mask)
            if (snps[(size_t)slot[k]].id == id)
                die(path + ": SNP " + id + " appears twice in the LD file's SNP list (rows " + std::to_string(slot[k] + 1) + " and " + std::to_string(l + 1) +
                    "): its matrix row would be ambiguous");
        slot[k] = (int)l;
    }
}
int NameIndex::find(const char* p, size_t n) const {
    for (uint64_t k = name_hash(p, n) & mask;; k = (k + 1) & mask) {
        const int l = slot[k];
        if (l < 0) return -1;
        const string& id = snps[(size_t)l].id;
        if (id.size() == n && memcmp(id.data(), p, n) == 0) return l;
    }
}

// Columns go by name (SNP EA REF EA_FREQ BETA SE P N, or GCTA's SNP A1 A2 freq b se p N), else by GCTA's positions.
MaFile read_ma(const string& path, const LdInfo& ld, const NameIndex& names, bool all_lines) {
    MaFile m;
    LineReader in(path);
    const char *p, *q;
    if (!in.next(p, q)) die(path + ": empty");
    vector<Tok> f;
    split_fields(p, q, f);
    vector<string> h;
    for (const Tok& t : f) h.push_back(upper(t.str()));
    int c[8] = {-1, -1, -1, -1, -1, -1, -1, -1};
    static const char* const known[8][2] = {{"SNP", "SNP"}, {"EA", "A1"}, {"REF", "A2"}, {"EA_FREQ", "FREQ"}, {"BETA", "B"}, {"SE", "SE"}, {"P", "P"}, {"N", "N"}};
    for (size_t k = 0; k < h.size(); k++)
        for (int x = 0; x < 8; x++)
            for (int v = 0; v < 2; v++)
                if (c[x] < 0 && h[k] == known[x][v]) c[x] = (int)k;
    bool by_name = true;
    for (int x = 0; x < 8; x++) by_name &= c[x] >= 0;
    if (!by_name) {
        if (h.size() < 8) die(path + ": the header names neither SNP EA REF EA_FREQ BETA SE P N nor SNP A1 A2 freq b se p N");
        for (int x = 0; x < 8; x++) c[x] = x;
        warn(path + ": column names not recognised; columns read by position as SNP A1 A2 freq b se p N");
    }
    int cchr = -1, cbp = -1, cinfo = -1;
    if (by_name)
        for (size_t k = 0; k < h.size(); k++) {
            if (h[k] == "CHR" && cchr < 0) cchr = (int)k;
            if ((h[k] == "BP" || h[k] == "POS") && cbp < 0) cbp = (int)k;
            if ((h[k] == "INFO" || h[k] == "IMPUTATIONINFO") && cinfo < 0) cinfo = (int)k;
        }
    m.has_pos = cchr >= 0 && cbp >= 0;
    m.has_info = cinfo >= 0;
    int need = std::max(std::max(cchr, cbp), cinfo) + 1;
    for (int x = 0; x < 8; x++) need = std::max(need, c[x] + 1);
    const size_t n_header = h.size();
    m.at_ld.assign(ld.snps.size(), -1);
    while (in.next(p, q)) {
        Tok id;
        if (!field_at(p, q, c[0], id)) {
            if (!field_at(p, q, 0, id)) continue;
            split_fields(p, q, f);
            die(path + ": line " + std::to_string(in.line_no) + " has " + std::to_string(f.size()) + " fields, the header " + std::to_string(n_header));
        }
        m.lines++;
        const int l = names.find(id.p, id.n);
        if (l < 0) m.absent++;
        if (l < 0 && !all_lines) continue;
        split_fields(p, q, f);
        if ((int)f.size() < need)
            die(path + ": line " + std::to_string(in.line_no) + " has " + std::to_string(f.size()) + " fields, the header " + std::to_string(n_header));
        // A usable line has numbers for EA_FREQ, BETA, SE and N, an SE above 0 and a P that is not missing.
        MaRow r;
        const Tok& tp = f[(size_t)c[6]];
        bool ok = f[(size_t)c[3]].num(r.freq) && f[(size_t)c[4]].num(r.b) && f[(size_t)c[5]].num(r.se) && f[(size_t)c[7]].num(r.n) && !tp.na();
        ok = ok && r.freq >= 0 && r.freq <= 1 && std::isfinite(r.b) && std::isfinite(r.se) && r.se > 0 && std::isfinite(r.n);
        if (ok) {
            if (!tp.num(r.p)) r.p = 0;
            ok = std::isfinite(r.p);
        }
        if (!ok) {
            if (l >= 0) m.skipped_na++;
            continue;
        }
        if (r.n < 10) die(path + ": line " + std::to_string(in.line_no) + ": sample size below 10");
        if (all_lines) {
            const double hh = 2.0 * r.freq * (1.0 - r.freq);
            m.vp.push_back(hh * r.n * r.se * r.se + hh * r.b * r.b * r.n / (r.n - 1.0));
            m.chisq.push_back(r.b * r.b / (r.se * r.se));
        }
        if (l < 0) continue;
        if (m.at_ld[(size_t)l] >= 0) {
            m.dup++;
            continue;
        }
        r.a1 = upper(f[(size_t)c[1]].str());
        r.a2 = upper(f[(size_t)c[2]].str());
        if (m.has_pos) {
            r.chr = f[(size_t)cchr].str();
            r.bp = atoll(f[(size_t)cbp].str().c_str());
        }
        if (m.has_info) {
            double x = kNaN;
            if (f[(size_t)cinfo].na() || !f[(size_t)cinfo].num(x)) x = kNaN;
            r.info = x > 0 ? std::min(x, 1.0) : kNaN;
        }
        m.at_ld[(size_t)l] = (int)m.rows.size();
        m.rows.push_back(std::move(r));
    }
    if (m.lines == 0) die(path + ": no data line");
    return m;
}

std::unordered_set<string> read_name_list(const string& path) {
    std::unordered_set<string> want;
    LineReader in(path);
    const char *p, *q;
    Tok t;
    while (in.next(p, q))
        if (field_at(p, q, 0, t)) want.insert(t.str());
    return want;
}

static uint64_t u64(const uint8_t* p) { uint64_t v; memcpy(&v, p, 8); return v; }
static uint32_t u32(const uint8_t* p) { uint32_t v; memcpy(&v, p, 4); return v; }
static uint16_t u16(const uint8_t* p) { uint16_t v; memcpy(&v, p, 2); return v; }

LdInfo read_bcor_header(const string& path) {
    LdInfo info;
    info.path = path;
    info.bcor = true;
    const uint64_t size = file_size(path);
    FILE* f = fopen(path.c_str(), "rb");
    if (!f) die("cannot open " + path);
    uint8_t h[32];
    if (fread(h, 1, 32, f) != 32 || memcmp(h, "bcor1.1", 7) != 0) die(path + " is not a BCOR v1.1 file");
    info.n_samples = u32(h + 15);
    const uint64_t M = u32(h + 19);
    const int code = h[23];
    info.nb = code == 3 ? 1 : code == 0 ? 2 : code == 1 ? 4 : code == 2 ? 8 : 0;
    if (!info.nb) die(path + ": unknown BCOR compression code " + std::to_string(code));
    info.corr_off = u64(h + 24);
    // The header must agree with the file's size before anything is allocated from it.
    if (info.corr_off < 32 || info.corr_off > size || (info.corr_off - 32) / 24 < M) die(path + ": bad BCOR header (SNP list of " + std::to_string(M) + " SNPs)");
    const uint64_t want = info.corr_off + M * (M ? M - 1 : 0) / 2 * (uint64_t)info.nb;
    if (size < want) die(path + " is truncated: " + fmt_int((long long)size) + " bytes, " + fmt_int((long long)want) + " expected for " + fmt_int((long long)M) + " SNPs");
    vector<uint8_t> meta((size_t)(info.corr_off - 32));
    if (!meta.empty() && fread(meta.data(), 1, meta.size(), f) != meta.size()) die(path + ": truncated SNP list");
    fclose(f);
    size_t p = 0;
    auto need = [&](size_t n) { if (p + n > meta.size()) die(path + ": truncated SNP list"); };
    info.snps.resize((size_t)M);
    for (size_t i = 0; i < (size_t)M; i++) {
        need(8); p += 8;
        need(2); const uint16_t l1 = u16(&meta[p]); p += 2;
        need(l1); info.snps[i].id.assign((const char*)meta.data() + p, l1); p += l1;
        need(4); info.snps[i].bp = u32(&meta[p]); p += 4;
        need(2); const uint16_t l2 = u16(&meta[p]); p += 2;
        need(l2); info.snps[i].chr.assign((const char*)meta.data() + p, l2); p += l2;
        need(4); const uint32_t l3 = u32(&meta[p]); p += 4;
        need(l3); info.snps[i].a1 = upper(string((const char*)meta.data() + p, l3)); p += l3;
        need(4); const uint32_t l4 = u32(&meta[p]); p += 4;
        need(l4); info.snps[i].a2 = upper(string((const char*)meta.data() + p, l4)); p += l4;
    }
    info.f2.assign((size_t)M, kNaN);
    return info;
}

LdInfo read_z_file(const string& path, const string& ld_text_path) {
    LdInfo info;
    info.path = ld_text_path;
    LineReader in(path);
    const char *p, *q;
    if (!in.next(p, q)) die(path + ": empty Z file");
    vector<Tok> f;
    split_fields(p, q, f);
    auto col = [&](const char* n) -> int {
        for (size_t k = 0; k < f.size(); k++) if (f[k].is(n)) return (int)k;
        die(path + ": no column '" + n + "' (a Z file: rsid chromosome position allele1 allele2)");
    };
    const int ci = col("rsid"), cc = col("chromosome"), cp = col("position"), c1 = col("allele1"), c2 = col("allele2");
    int cf = -1;
    for (size_t k = 0; k < f.size(); k++) if (f[k].is("allele2_freq")) cf = (int)k;
    const int need = std::max({ci, cc, cp, c1, c2, cf}) + 1;
    while (in.next(p, q)) {
        split_fields(p, q, f);
        if (f.empty()) continue;
        if ((int)f.size() < need) die(path + ": line " + std::to_string(in.line_no) + " is short");
        info.snps.push_back({f[(size_t)ci].str(), f[(size_t)cc].str(), atoll(f[(size_t)cp].str().c_str()), upper(f[(size_t)c1].str()), upper(f[(size_t)c2].str())});
        double v = kNaN;
        if (cf >= 0 && !f[(size_t)cf].num(v)) v = kNaN;
        info.f2.push_back(v);
    }
    info.has_freq = cf >= 0;
    return info;
}

void read_ld_freq(const string& path, LdInfo& ld, const NameIndex& names) {
    LineReader in(path);
    const char *p, *q;
    if (!in.next(p, q)) die(path + ": empty");
    vector<Tok> f;
    split_fields(p, q, f);
    int ci = -1, c1 = -1, c2 = -1, cf = -1, cv = -1, cn = -1;
    for (size_t k = 0; k < f.size(); k++) {
        if (f[k].is("rsid") || f[k].is("SNP")) ci = (int)k;
        if (f[k].is("allele1")) c1 = (int)k;
        if (f[k].is("allele2")) c2 = (int)k;
        if (f[k].is("allele2_freq")) cf = (int)k;
        if (f[k].is("allele2_var")) cv = (int)k;
        if (f[k].is("info")) cn = (int)k;
    }
    if (ci < 0 || c1 < 0 || c2 < 0 || cf < 0) die(path + ": needs the columns rsid allele1 allele2 allele2_freq (allele2_var, info optional)");
    const int need = std::max({ci, c1, c2, cf, cv, cn}) + 1;
    ld.f2.assign(ld.snps.size(), kNaN);
    ld.var2.assign(ld.snps.size(), kNaN);
    ld.info.assign(ld.snps.size(), kNaN);
    ld.has_info = cn >= 0;
    ld.freq_matched = 0;
    while (in.next(p, q)) {
        split_fields(p, q, f);
        if (f.empty()) continue;
        if ((int)f.size() < need) die(path + ": line " + std::to_string(in.line_no) + " is short");
        const int l = names.find(f[(size_t)ci].p, f[(size_t)ci].n);
        double v = kNaN;
        if (l < 0 || !f[(size_t)cf].num(v) || std::isnan(v)) continue;
        const LdSnp& s = ld.snps[(size_t)l];
        const string a1 = upper(f[(size_t)c1].str()), a2 = upper(f[(size_t)c2].str());
        if (a1 == s.a1 && a2 == s.a2) ld.f2[(size_t)l] = v;
        else if (a1 == s.a2 && a2 == s.a1) ld.f2[(size_t)l] = 1.0 - v;
        else continue;
        double x = kNaN;
        if (cv >= 0 && f[(size_t)cv].num(x) && !std::isnan(x)) ld.var2[(size_t)l] = x;
        if (cn >= 0 && f[(size_t)cn].num(x) && !std::isnan(x)) ld.info[(size_t)l] = x;
        ld.freq_matched++;
    }
    ld.has_freq = true;
    if (ld.freq_matched == 0) warn(path + ": none of its SNPs is in the LD file with the same alleles, so no frequency is checked");
}

string chrom_norm(string c) {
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

Snps match_snps(const MaFile& ma, const LdInfo& ld, const string& out, double diff_freq, MatchCounts& mc) {
    Snps s;
    string bad = "SNP\tEA\tREF\tLD_ALLELE1\tLD_ALLELE2\tLD_CHR\tLD_BP\tPROBLEM\n";
    string badf = "SNP\tEA\tEA_FREQ\tEA_FREQ_LD\tPROBLEM\n";
    for (size_t l = 0; l < ld.snps.size(); l++) {
        if (ma.at_ld[l] < 0) continue;
        const LdSnp& q = ld.snps[l];
        const MaRow& r = ma.rows[(size_t)ma.at_ld[l]];
        const bool ok_alleles = (r.a1 == q.a2 && r.a2 == q.a1) || (r.a1 == q.a1 && r.a2 == q.a2);
        const bool ok_pos = !ma.has_pos || (chrom_norm(r.chr) == chrom_norm(q.chr) && r.bp == q.bp);
        if (!ok_alleles || !ok_pos) {
            bad += q.id + "\t" + r.a1 + "\t" + r.a2 + "\t" + q.a1 + "\t" + q.a2 + "\t" + q.chr + "\t" + std::to_string(q.bp) + "\t" +
                   (ok_alleles ? "position" : "alleles") + "\n";
            (ok_alleles ? mc.bad_pos : mc.bad_alleles)++;
            continue;
        }
        // The effect allele's frequency in the LD sample is compared with the GWAS's.
        const double f2 = l < ld.f2.size() ? ld.f2[l] : kNaN;
        const double fref = std::isnan(f2) ? kNaN : (r.a1 == q.a2 ? f2 : 1.0 - f2);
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
        s.id.push_back(q.id); s.chr.push_back(ma.has_pos ? r.chr : q.chr); s.bp.push_back(q.bp);
        s.refA.push_back(r.a1); s.other.push_back(r.a1 == q.a2 ? q.a1 : q.a2);
        s.freq.push_back(r.freq); s.b.push_back(r.b); s.se.push_back(r.se); s.n_o.push_back(r.n); s.info.push_back(r.info);
        s.ref_freq.push_back(fref);
        s.ref_var.push_back(l < ld.var2.size() ? ld.var2[l] : kNaN);
        s.info_ld.push_back(l < ld.info.size() ? ld.info[l] : kNaN);
    }
    if (mc.bad_alleles + mc.bad_pos) {
        write_file(out + ".badsnps.tsv", bad);
        add_output("Allele or position mismatches", out + ".badsnps.tsv");
    }
    if (mc.bad_freq + mc.mono) {
        write_file(out + ".freq_badsnps.tsv", badf);
        add_output("Frequency check failures", out + ".freq_badsnps.tsv");
    }
    return s;
}

void LdRows::tail(int i, const vector<int>& js, vector<double>& out) {
    vector<double> r;
    row(i, r);
    out.resize(js.size());
    for (size_t t = 0; t < js.size(); t++) out[t] = r[(size_t)js[t]];
}

namespace {
// A file read at given offsets, also from several threads at once.
class RandomFile {
#ifdef _WIN32
    HANDLE h = INVALID_HANDLE_VALUE;
#else
    int fd = -1;
#endif
public:
    string path;
    uint64_t size = 0;
    bool good = false;
    explicit RandomFile(const string& p) : path(p) {
#ifdef _WIN32
        h = CreateFileA(p.c_str(), GENERIC_READ, FILE_SHARE_READ, nullptr, OPEN_EXISTING, FILE_ATTRIBUTE_NORMAL | FILE_FLAG_RANDOM_ACCESS, nullptr);
        LARGE_INTEGER n;
        good = h != INVALID_HANDLE_VALUE && GetFileSizeEx(h, &n);
        if (good) size = (uint64_t)n.QuadPart;
#else
        fd = open(p.c_str(), O_RDONLY);
        struct stat st;
        good = fd >= 0 && fstat(fd, &st) == 0;
        if (good) size = (uint64_t)st.st_size;
#endif
    }
    ~RandomFile() {
#ifdef _WIN32
        if (h != INVALID_HANDLE_VALUE) CloseHandle(h);
#else
        if (fd >= 0) close(fd);
#endif
    }
    RandomFile(const RandomFile&) = delete;
    RandomFile& operator=(const RandomFile&) = delete;
    // Tells the system that reads will be scattered, so that it does not read ahead.
    void scattered() const {
#if !defined(_WIN32) && defined(POSIX_FADV_RANDOM)
        (void)posix_fadvise(fd, 0, 0, POSIX_FADV_RANDOM);
#endif
    }
    // Reads exactly n bytes at an offset and returns false when the file ends first or the read fails.
    bool read(void* buf, size_t n, uint64_t off) const {
        char* c = (char*)buf;
        while (n) {
#ifdef _WIN32
            OVERLAPPED ov;
            memset(&ov, 0, sizeof ov);
            ov.Offset = (DWORD)(off & 0xffffffffu);
            ov.OffsetHigh = (DWORD)(off >> 32);
            DWORD got = 0;
            if (!ReadFile(h, c, (DWORD)std::min<size_t>(n, 1u << 30), &got, &ov) || got == 0) return false;
#else
            const ssize_t got = pread(fd, c, n, (off_t)off);
            if (got < 0 && errno == EINTR) continue;
            if (got <= 0) return false;
#endif
            c += got;
            n -= (size_t)got;
            off += (uint64_t)got;
        }
        return true;
    }
};

// Turns a stored BCOR value into r, or NaN for the format's NA code.
struct Decoder {
    int nb;
    double scale;
    uint64_t na;
    explicit Decoder(int nb_) : nb(nb_), scale(std::ldexp(1.0, 8 * nb_ - 2)), na((uint64_t)0xD0 << (8 * (nb_ - 1))) {}
    double operator()(const uint8_t* p) const {
        uint64_t v = 0;
        memcpy(&v, p, (size_t)nb);
        if (v == na) return kNaN;
        return (double)v / scale - 1.0;
    }
};

// BCOR holds the lower triangle column by column, so r of LD SNPs x < y is value number start(x) + y - x - 1.
class BcorRows : public LdRows {
    enum { IO_THREADS = 8 };
    RandomFile f;
    const Snps& s;
    const int nb;
    const uint64_t corr_off, M;
    Decoder dec;
    vector<uint8_t> all;
    uint64_t start(uint64_t x) const { return x * (2 * M - x - 1) / 2; }
    uint64_t at(uint64_t x, uint64_t y) const { return corr_off + (start(x) + (y - x - 1)) * (uint64_t)nb; }
    const uint8_t* mem(uint64_t x, uint64_t y) const { return &all[(size_t)((start(x) + (y - x - 1)) * (uint64_t)nb)]; }
    uint64_t li(size_t j) const { return (uint64_t)s.lidx[j]; }
    // Reads r of analysed SNP i with the analysed SNPs [j0, j1) before it: one value in each of their columns.
    bool head(const RandomFile& rf, size_t i, size_t j0, size_t j1, double* out) const {
        vector<uint8_t> buf;
        uint64_t w0 = 0, w1 = 0;
        for (size_t j = j0; j < j1; j++) {
            const uint64_t off = at(li(j), li(i));
            if (off < w0 || off + (uint64_t)nb > w1) {
                size_t want = (size_t)nb;
                if (j + 1 < j1 && at(li(j + 1), li(i)) - off < 4096) want = (size_t)std::min<uint64_t>(65536, f.size - off);
                buf.resize(want);
                if (!rf.read(buf.data(), want, off)) return false;
                w0 = off;
                w1 = off + want;
            }
            out[j] = dec(&buf[(size_t)(off - w0)]);
        }
        return true;
    }
    // Reads r of analysed SNP i with n later analysed SNPs, the t-th being j(t), from its own column in one read.
    template <class J> bool column(size_t i, size_t n, J j, double* out) const {
        if (n == 0) return true;
        const uint64_t first = at(li(i), li(j(0)));
        vector<uint8_t> blk((size_t)(at(li(i), li(j(n - 1))) + (uint64_t)nb - first));
        if (!f.read(blk.data(), blk.size(), first)) return false;
        for (size_t t = 0; t < n; t++) out[t] = dec(&blk[(size_t)(at(li(i), li(j(t))) - first)]);
        return true;
    }

public:
    BcorRows(const LdInfo& info, const Snps& s_, bool in_memory) : f(info.path), s(s_), nb(info.nb), corr_off(info.corr_off), M(info.snps.size()), dec(info.nb) {
        if (!f.good) die("cannot open " + info.path);
        if (in_memory && M > 1) {
            all.resize((size_t)(M * (M - 1) / 2 * (uint64_t)nb));
            for (size_t a = 0; a < all.size(); a += 256u << 20)
                if (!f.read(all.data() + a, std::min<size_t>(256u << 20, all.size() - a), corr_off + a)) die(f.path + " is truncated");
        }
        else
            f.scattered();
    }
    string describe() const override {
        return "BCOR, " + std::to_string(nb) + "-byte values, " + (all.empty() ? "rows read when needed" : "held in memory");
    }
    void row(int i_, vector<double>& out) override {
        rows_read++;
        const size_t m = s.size(), i = (size_t)i_;
        out.assign(m, 0.0);
        if (!all.empty()) {
            for (size_t j = 0; j < i; j++) out[j] = dec(mem(li(j), li(i)));
            for (size_t j = i + 1; j < m; j++) out[j] = dec(mem(li(i), li(j)));
        } else {
            // The scattered part goes to several threads, which wait on the disk rather than on a CPU.
            bool part[IO_THREADS];
            std::thread th[IO_THREADS];
            const int nt = i >= 2048 ? IO_THREADS : 1;
            for (int t = 0; t < nt; t++) {
                const size_t j0 = i * (size_t)t / (size_t)nt, j1 = i * (size_t)(t + 1) / (size_t)nt;
                auto work = [this, i, j0, j1, t, nt, &part, &out] {
#ifdef _WIN32
                    // Windows runs the reads of one handle one after another, so a thread opens its own.
                    if (nt > 1) {
                        const RandomFile own(f.path);
                        part[t] = head(own.good ? own : f, i, j0, j1, out.data());
                        return;
                    }
#endif
                    (void)nt;
                    part[t] = head(f, i, j0, j1, out.data());
                };
                if (t + 1 == nt) work();
                else {
                    try { th[t] = std::thread(work); }
                    catch (const std::system_error&) { work(); }
                }
            }
            bool ok = true;
            for (int t = 0; t < nt; t++) {
                if (th[t].joinable()) th[t].join();
                ok = ok && part[t];
            }
            ok = ok && column(i, m - i - 1, [i](size_t t) { return i + 1 + t; }, out.data() + i + 1);
            if (!ok) die(f.path + ": cannot read the LD of SNP " + s.id[i] + " (truncated file?)");
        }
        out[i] = 1.0;
        const double si = (double)s.sign[i];
        for (size_t k = 0; k < m; k++) out[k] *= si * (double)s.sign[k];
    }
    void tail(int i_, const vector<int>& js, vector<double>& out) override {
        const size_t i = (size_t)i_;
        out.assign(js.size(), 0.0);
        if (!all.empty())
            for (size_t t = 0; t < js.size(); t++) out[t] = dec(mem(li(i), li((size_t)js[t])));
        else if (!column(i, js.size(), [&js](size_t t) { return (size_t)js[t]; }, out.data()))
            die(f.path + ": cannot read the LD of SNP " + s.id[i] + " (truncated file?)");
        for (size_t t = 0; t < js.size(); t++) out[t] *= (double)s.sign[i] * (double)s.sign[(size_t)js[t]];
    }
};

// Parses a decimal number as fastLD writes it, exactly, and leaves anything else to strtod.
double parse_num(const char* p, const char* q) {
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
    bool plain = any && nd <= 15;
    if (plain && s < q && (*s == 'e' || *s == 'E')) {
        s++;
        bool eneg = false;
        if (s < q && (*s == '-' || *s == '+')) { eneg = *s == '-'; s++; }
        plain = s < q && *s >= '0' && *s <= '9';
        while (plain && s < q && *s >= '0' && *s <= '9') { ex = ex * 10 + (*s - '0'); s++; plain = ex <= 1000; }
        if (eneg) ex = -ex;
    }
    const int e10 = ex - frac;
    if (!plain || s != q || e10 > 22 || e10 < -22) {
        double v = kNaN;
        to_double(p, q, v);
        return v;
    }
    const double v = e10 >= 0 ? (double)mant * P10[e10] : (double)mant / P10[-e10];
    return neg ? -v : v;
}

// Parses one text row of M values and keeps the analysed columns, signs applied.
void parse_text_row(const char* p, const char* end, size_t M, const vector<int>& keep, const Snps& s, int8_t si, double* out, const string& path, size_t r) {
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
// A row's own entry must be 1 (or NA), or the file is not a correlation matrix in the Z file's order.
void check_diagonal(double v, const string& path, size_t r) {
    if (std::isnan(v) || std::fabs(v - 1.0) < 1e-4) return;
    die(path + ": row " + std::to_string(r + 1) + " has " + gcta_num(v) + " on the diagonal, not 1: not a correlation matrix in the order of the Z file");
}

// Plain text: one pass records where each row starts, and a row is parsed when it is asked for.
class TextIndexRows : public LdRows {
    FILE* f = nullptr;
    string path;
    const Snps& s;
    size_t M;
    vector<int> keep;
    vector<long long> start;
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
            while (p < end) {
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
    string describe() const override { return "text, rows read when needed"; }
    void row(int i, vector<double>& out) override {
        rows_read++;
        const size_t r = (size_t)s.lidx[(size_t)i];
        const long long a = start[r], b = start[r + 1];
        line.resize((size_t)(b - a));
        if (FSEEK64(f, a, SEEK_SET) != 0 || fread(&line[0], 1, line.size(), f) != line.size()) die(path + ": cannot read row " + std::to_string(r + 1));
        out.assign(s.size(), 0.0);
        parse_text_row(line.data(), line.data() + line.size(), M, keep, s, s.sign[(size_t)i], out.data(), path, r);
        check_diagonal(out[(size_t)i], path, r);
    }
};

// Gzipped text with one member per row, as fastLD writes it: a row is decompressed when it is asked for.
class GzIndexRows : public LdRows {
    FILE* f = nullptr;
    string path;
    const Snps& s;
    size_t M;
    vector<int> keep;
    vector<long long> moff;
    libdeflate_decompressor* d = nullptr;
    vector<uint8_t> comp;
    string line;

    // Decompresses member r into line and returns its length, or 0 unless it is exactly one row.
    size_t member(size_t r) {
        comp.resize((size_t)(moff[r + 1] - moff[r]));
        if (FSEEK64(f, moff[r], SEEK_SET) != 0 || fread(comp.data(), 1, comp.size(), f) != comp.size()) die(path + ": cannot read row " + std::to_string(r + 1));
        size_t got = 0;
        if (libdeflate_gzip_decompress(d, comp.data(), comp.size(), &line[0], line.size(), &got) != LIBDEFLATE_SUCCESS) return 0;
        return got > 0 && line[got - 1] == '\n' && !memchr(line.data(), '\n', got - 1) ? got : 0;
    }
    // Locates the members by the ten header bytes that libdeflate writes, without decompressing anything.
    bool scan_headers() {
        uint8_t head[10];
        static const uint8_t fixed[8] = {0x1f, 0x8b, 8, 0, 0, 0, 0, 0};
        if (FSEEK64(f, 0, SEEK_SET) != 0 || fread(head, 1, 10, f) != 10 || memcmp(head, fixed, 8) != 0 || head[9] != 0xff) return false;
        FSEEK64(f, 0, SEEK_SET);
        const size_t CHUNK = 8u << 20;
        vector<uint8_t> buf(CHUNK + 16);
        long long base = 0;
        size_t carry = 0, got;
        while ((got = fread(buf.data() + carry, 1, CHUNK, f)) > 0) {
            const size_t n = carry + got;
            const uint8_t* b = buf.data();
            const uint8_t* e = n >= 10 ? b + n - 9 : b;
            for (const uint8_t* x = b; x < e;) {
                x = (const uint8_t*)memchr(x, 0x1f, (size_t)(e - x));
                if (!x) break;
                if (memcmp(x, head, 10) != 0) { x++; continue; }
                if (moff.size() == M) return false;
                moff.push_back(base + (long long)(x - b));
                x += 10;
            }
            carry = std::min<size_t>(n, 9);
            memmove(buf.data(), b + n - carry, carry);
            base += (long long)(n - carry);
        }
        if (moff.size() != M) return false;
        moff.push_back(base + (long long)carry);
        return M == 0 || (member(0) && member(M - 1));
    }
    // Locates the members by decompressing each in turn, and returns false unless each holds one row.
    bool walk() {
        moff.clear();
        FSEEK64(f, 0, SEEK_SET);
        vector<uint8_t> buf(64 << 20);
        size_t have = 0, pos = 0;
        long long base = 0;
        bool eof = false;
        for (;;) {
            if (!eof && have - pos < (16 << 20)) {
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
            if (r == LIBDEFLATE_INSUFFICIENT_SPACE) return false;
            if (r != LIBDEFLATE_SUCCESS) die(path + ": not a valid gzip file (member " + std::to_string(moff.size() + 1) + ")");
            if (out == 0 || line[out - 1] != '\n' || memchr(line.data(), '\n', out - 1)) return false;
            moff.push_back(base + (long long)pos);
            pos += used;
        }
        if (moff.size() != M) die(path + ": " + std::to_string(moff.size()) + " rows, but the Z file has " + std::to_string(M) + " SNPs");
        moff.push_back(base + (long long)pos);
        return true;
    }

public:
    bool ok = true;
    GzIndexRows(const LdInfo& info, const Snps& s_) : path(info.path), s(s_), M(info.snps.size()), keep(info.snps.size(), -1) {
        for (size_t k = 0; k < s.size(); k++) keep[(size_t)s.lidx[k]] = (int)k;
        f = fopen(path.c_str(), "rb");
        if (!f) die("cannot open " + path);
        d = libdeflate_alloc_decompressor();
        line.resize(M * 40 + 1024);
        if (!scan_headers()) ok = walk();
    }
    ~GzIndexRows() override {
        if (f) fclose(f);
        if (d) libdeflate_free_decompressor(d);
    }
    string describe() const override { return "gzip text, one member per row, rows read when needed"; }
    void row(int i, vector<double>& out) override {
        rows_read++;
        const size_t r = (size_t)s.lidx[(size_t)i];
        const size_t got = member(r);
        if (!got) die(path + ": row " + std::to_string(r + 1) + " does not decompress to one row");
        out.assign(s.size(), 0.0);
        parse_text_row(line.data(), line.data() + got, M, keep, s, s.sign[(size_t)i], out.data(), path, r);
        check_diagonal(out[(size_t)i], path, r);
    }
};

// Gzipped text written some other way: the analysed part of the matrix is held in memory as float.
class TextFullRows : public LdRows {
    vector<float> R;
    size_t m;
public:
    TextFullRows(const LdInfo& info, const Snps& s) : m(s.size()) {
        const size_t M = info.snps.size();
        vector<int> keep(M, -1);
        for (size_t k = 0; k < m; k++) keep[(size_t)s.lidx[k]] = (int)k;
        R.assign(m * m, 0.0f);
        vector<double> scratch(m);
        LineReader in(info.path);
        const char *p, *q;
        size_t r = 0;
        while (in.next(p, q)) {
            if (p == q) continue;
            if (r == M) die(info.path + ": more than " + std::to_string(M) + " rows (the Z file's SNPs)");
            if (keep[r] >= 0) {
                parse_text_row(p, q, M, keep, s, s.sign[(size_t)keep[r]], scratch.data(), info.path, r);
                check_diagonal(scratch[(size_t)keep[r]], info.path, r);
                for (size_t c = 0; c < m; c++) R[(size_t)keep[r] * m + c] = (float)scratch[c];
            }
            r++;
        }
        if (r != M) die(info.path + ": " + std::to_string(r) + " rows, but the Z file has " + std::to_string(M) + " SNPs");
    }
    string describe() const override { return "gzip text, held in memory"; }
    void row(int i, vector<double>& out) override {
        rows_read++;
        out.assign(R.begin() + (long long)((size_t)i * m), R.begin() + (long long)((size_t)i * m + m));
    }
};
}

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
    return std::unique_ptr<LdRows>(new TextIndexRows(info, s));
}
