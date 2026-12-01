// fastCOND --plot (see plot.hpp). One layout, drawn on an SVG or a PNG canvas, in points (1/72 inch). The style is that
// of the user's locus plots (locus_plot.R): r^2 bins of 0.2 in five colours, grey without LD, the signal SNPs as
// purple diamonds, dots with a thin black border, the p cut-off as a dashed grey line, L-shaped axes, no grid, the
// legend inside the panel, panel names only. The PNG is drawn with anti-aliasing at 150 dpi, its text from the
// glyphs of DejaVu Sans (font_data.hpp).
#include "plot.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <unordered_map>

#include "font_data.hpp"
#include "libdeflate.h"
#include "util.hpp"

using std::string;
using std::vector;

double neglog10p_chi2(double chi2) {
    if (!(chi2 >= 0)) return NAN;
    if (chi2 < 1400) {
        const double p = std::erfc(std::sqrt(0.5 * chi2));
        if (p > 0) return -std::log10(p);
    }
    // erfc(x) ~ exp(-x^2) / (x sqrt(pi)) (1 - 1 / (2 x^2) + 3 / (4 x^4))
    const double x = std::sqrt(0.5 * chi2), x2 = x * x;
    const double lnp = -x2 - std::log(x) - 0.5 * std::log(3.14159265358979323846) + std::log(1 - 0.5 / x2 + 0.75 / (x2 * x2));
    return -lnp / std::log(10.0);
}

namespace {
const double PNG_SCALE = 150.0 / 72.0;   // PNG pixels per point
const uint32_t LD_COL[5] = {0x357EBD, 0x46B8DA, 0x5CB85C, 0xEEA236, 0xD43F3A};   // r^2 0-0.2, ..., 0.8-1
const uint32_t NA_COL = 0xBFBFBF, SIG_COL = 0x9632B8, GREY = 0x7F7F7F, BLACK = 0x000000;
const uint32_t SET_COL[6] = {0x9632B8, 0xEEA236, 0x5CB85C, 0x357EBD, 0xD43F3A, 0x46B8DA};   // credible sets 1, 2, ...

enum Face { REG = 0, BOLD = 1, OBL = 2, SMALL = 3 };
struct Run { string t; int face; double dy; };   // a piece of text; dy shifts its baseline (points, + down)
double face_pt(int f) { return font_data::face_px[f] / PNG_SCALE; }

vector<uint32_t> codepoints(const string& s) {   // UTF-8
    vector<uint32_t> o;
    for (size_t i = 0; i < s.size();) {
        const unsigned char c = (unsigned char)s[i];
        uint32_t cp = c;
        int n = 0;
        if (c >= 0xF0) { cp = c & 7; n = 3; } else if (c >= 0xE0) { cp = c & 15; n = 2; } else if (c >= 0xC0) { cp = c & 31; n = 1; }
        for (int k = 1; k <= n && i + k < s.size(); k++) cp = (cp << 6) | ((unsigned char)s[i + k] & 63);
        o.push_back(cp);
        i += 1 + n;
    }
    return o;
}

struct Atlas {
    vector<unsigned char> px;
    std::unordered_map<uint32_t, int> at[4];
    Atlas() {
        px.resize(font_data::raw_size);
        libdeflate_decompressor* d = libdeflate_alloc_decompressor();
        size_t got = 0;
        const libdeflate_result r = libdeflate_zlib_decompress(d, font_data::z_data, font_data::z_size, px.data(), px.size(), &got);
        libdeflate_free_decompressor(d);
        if (r != LIBDEFLATE_SUCCESS || got != px.size()) die("--plot: the built-in font is damaged");
        for (int f = 0; f < 4; f++)
            for (int g = font_data::face_first[f]; g < font_data::face_first[f + 1]; g++) at[f][font_data::glyphs[g].cp] = g;
    }
    const font_data::Glyph& get(int f, uint32_t cp) const {
        auto it = at[f].find(cp);
        if (it == at[f].end()) it = at[f].find((uint32_t)'?');
        return font_data::glyphs[it->second];
    }
};
const Atlas& atlas() { static const Atlas a; return a; }

double text_width(const vector<Run>& runs) {   // points
    double w = 0;
    for (const Run& r : runs)
        for (uint32_t c : codepoints(r.t)) w += atlas().get(r.face, c).adv64 / 64.0;
    return w / PNG_SCALE;
}

// ------------------------------------------------------------------ canvases
struct Canvas {
    virtual ~Canvas() {}
    virtual void circle(double x, double y, double r, uint32_t fill, double sw) = 0;    // black border sw
    virtual void diamond(double x, double y, double r, uint32_t fill, double sw) = 0;   // r: half the diagonal
    virtual void rect(double x0, double y0, double x1, double y1, uint32_t col) = 0;
    // anchor 0 start, 1 middle, 2 end; vertical: read upwards
    virtual void text(double x, double y, const vector<Run>& runs, int anchor, bool vertical, uint32_t col) = 0;
};

string fmt(const char* f, double a) { char b[64]; snprintf(b, sizeof b, f, a); return b; }
string xml(const string& s) {
    string o;
    for (char c : s) o += c == '&' ? "&amp;" : c == '<' ? "&lt;" : c == '>' ? "&gt;" : string(1, c);
    return o;
}
string hex(uint32_t c) { char b[8]; snprintf(b, sizeof b, "#%06X", (unsigned)c); return b; }

struct Svg : Canvas {
    string o;
    bool in_g = false;
    uint32_t g_fill = 0;
    double g_sw = 0;
    void group(uint32_t fill, double sw) {
        if (in_g && fill == g_fill && sw == g_sw) return;
        end_group();
        o += "<g fill=\"" + hex(fill) + "\" stroke=\"#000000\" stroke-width=\"" + fmt("%.2f", sw) + "\">\n";
        in_g = true; g_fill = fill; g_sw = sw;
    }
    void end_group() { if (in_g) o += "</g>\n"; in_g = false; }
    void circle(double x, double y, double r, uint32_t fill, double sw) override {
        group(fill, sw);
        o += "<circle cx=\"" + fmt("%.1f", x) + "\" cy=\"" + fmt("%.1f", y) + "\" r=\"" + fmt("%.2f", r) + "\"/>\n";
    }
    void diamond(double x, double y, double r, uint32_t fill, double sw) override {
        group(fill, sw);
        o += "<path d=\"M" + fmt("%.1f", x) + " " + fmt("%.1f", y - r) + "l" + fmt("%.1f", r) + " " + fmt("%.1f", r) + " " + fmt("%.1f", -r) + " " +
             fmt("%.1f", r) + " " + fmt("%.1f", -r) + " " + fmt("%.1f", -r) + "z\"/>\n";
    }
    void rect(double x0, double y0, double x1, double y1, uint32_t col) override {
        end_group();
        o += "<rect x=\"" + fmt("%.2f", x0) + "\" y=\"" + fmt("%.2f", y0) + "\" width=\"" + fmt("%.2f", x1 - x0) + "\" height=\"" + fmt("%.2f", y1 - y0) +
             "\" fill=\"" + hex(col) + "\"/>\n";
    }
    void text(double x, double y, const vector<Run>& runs, int anchor, bool vertical, uint32_t col) override {
        end_group();
        o += "<text x=\"" + fmt("%.1f", x) + "\" y=\"" + fmt("%.1f", y) + "\" fill=\"" + hex(col) + "\" text-anchor=\"" +
             (anchor == 0 ? "start" : anchor == 1 ? "middle" : "end") + "\"" + (vertical ? " transform=\"rotate(-90 " + fmt("%.1f", x) + " " + fmt("%.1f", y) + ")\"" : "") + ">";
        double dy = 0;
        for (const Run& r : runs) {
            o += "<tspan font-size=\"" + fmt("%.2f", face_pt(r.face)) + "\"";
            if (r.face == BOLD) o += " font-weight=\"bold\"";
            if (r.face == OBL) o += " font-style=\"italic\"";
            if (r.dy != dy) { o += " dy=\"" + fmt("%.2f", r.dy - dy) + "\""; dy = r.dy; }
            o += ">" + xml(r.t) + "</tspan>";
        }
        o += "</text>\n";
    }
};

struct Png : Canvas {
    int W, H;
    vector<float> c;                     // RGB in 0..1
    Png(double w, double h) : W((int)std::ceil(w * PNG_SCALE)), H((int)std::ceil(h * PNG_SCALE)), c((size_t)W * H * 3, 1.0f) {}
    void blend(int x, int y, uint32_t col, double a) {
        if (x < 0 || y < 0 || x >= W || y >= H || !(a > 0)) return;
        if (a > 1) a = 1;
        float* p = &c[((size_t)y * W + x) * 3];
        const float al = (float)a;
        p[0] = p[0] * (1 - al) + ((col >> 16) & 255) / 255.0f * al;
        p[1] = p[1] * (1 - al) + ((col >> 8) & 255) / 255.0f * al;
        p[2] = p[2] * (1 - al) + (col & 255) / 255.0f * al;
    }
    static double cover(double v) { return v <= 0 ? 0 : v >= 1 ? 1 : v; }
    template <class F> void shape(double cx, double cy, double ext, uint32_t col, F edge) {   // edge: signed distance (px)
        const int x0 = (int)std::floor(cx - ext - 1), x1 = (int)std::ceil(cx + ext + 1), y0 = (int)std::floor(cy - ext - 1), y1 = (int)std::ceil(cy + ext + 1);
        for (int y = y0; y <= y1; y++)
            for (int x = x0; x <= x1; x++) blend(x, y, col, cover(edge(x + 0.5 - cx, y + 0.5 - cy) + 0.5));
    }
    void disk(double cx, double cy, double r, uint32_t col) { shape(cx, cy, r, col, [r](double dx, double dy) { return r - std::sqrt(dx * dx + dy * dy); }); }
    void l1disk(double cx, double cy, double r, uint32_t col) {
        shape(cx, cy, r, col, [r](double dx, double dy) { return (r - std::fabs(dx) - std::fabs(dy)) / std::sqrt(2.0); });
    }
    void circle(double x, double y, double r, uint32_t fill, double sw) override {
        disk(x * PNG_SCALE, y * PNG_SCALE, (r + sw / 2) * PNG_SCALE, BLACK);
        disk(x * PNG_SCALE, y * PNG_SCALE, (r - sw / 2) * PNG_SCALE, fill);
    }
    void diamond(double x, double y, double r, uint32_t fill, double sw) override {
        l1disk(x * PNG_SCALE, y * PNG_SCALE, (r + sw / 2 * std::sqrt(2.0)) * PNG_SCALE, BLACK);
        l1disk(x * PNG_SCALE, y * PNG_SCALE, (r - sw / 2 * std::sqrt(2.0)) * PNG_SCALE, fill);
    }
    void rect(double x0, double y0, double x1, double y1, uint32_t col) override {
        const double X0 = x0 * PNG_SCALE, X1 = x1 * PNG_SCALE, Y0 = y0 * PNG_SCALE, Y1 = y1 * PNG_SCALE;
        for (int y = (int)std::floor(Y0); y < (int)std::ceil(Y1); y++) {
            const double cy = std::min(Y1, y + 1.0) - std::max(Y0, (double)y);
            for (int x = (int)std::floor(X0); x < (int)std::ceil(X1); x++) blend(x, y, col, cy * (std::min(X1, x + 1.0) - std::max(X0, (double)x)));
        }
    }
    void text(double x, double y, const vector<Run>& runs, int anchor, bool vertical, uint32_t col) override {
        const Atlas& A = atlas();
        double pen = -(anchor == 0 ? 0.0 : anchor == 1 ? 0.5 : 1.0) * text_width(runs) * PNG_SCALE;
        const double bx = x * PNG_SCALE, by = y * PNG_SCALE;
        for (const Run& r : runs) {
            const double dy = r.dy * PNG_SCALE;
            for (uint32_t cp : codepoints(r.t)) {
                const font_data::Glyph& g = A.get(r.face, cp);
                const int gx = (int)std::lround(pen) + g.x0, gy = (int)std::lround(dy) + g.y0;   // along and below the baseline
                for (int v = 0; v < g.h; v++)
                    for (int u = 0; u < g.w; u++) {
                        const unsigned char a = A.px[g.off + (size_t)v * g.w + u];
                        if (!a) continue;
                        if (vertical) blend((int)std::lround(bx) + gy + v, (int)std::lround(by) - gx - u - 1, col, a / 255.0);
                        else blend((int)std::lround(bx) + gx + u, (int)std::lround(by) + gy + v, col, a / 255.0);
                    }
                pen += g.adv64 / 64.0;
            }
        }
    }
    void save(const string& path) const {
        vector<unsigned char> raw((size_t)(W * 3 + 1) * H);
        for (int y = 0; y < H; y++) {
            unsigned char* row = &raw[(size_t)y * (W * 3 + 1)];
            row[0] = 0;
            for (int i = 0; i < W * 3; i++) row[1 + i] = (unsigned char)std::lround(std::min(1.0f, std::max(0.0f, c[(size_t)y * W * 3 + i])) * 255);
        }
        libdeflate_compressor* z = libdeflate_alloc_compressor(9);
        vector<unsigned char> zd(libdeflate_zlib_compress_bound(z, raw.size()));
        const size_t nz = libdeflate_zlib_compress(z, raw.data(), raw.size(), zd.data(), zd.size());
        libdeflate_free_compressor(z);
        if (!nz) die("--plot: compressing the PNG failed");
        zd.resize(nz);
        FILE* f = fopen(path.c_str(), "wb");
        if (!f) die("cannot write " + path);
        auto chunk = [&](const char* type, const vector<unsigned char>& data) {
            unsigned char len[4] = {(unsigned char)(data.size() >> 24), (unsigned char)(data.size() >> 16), (unsigned char)(data.size() >> 8), (unsigned char)data.size()};
            vector<unsigned char> td(type, type + 4);
            td.insert(td.end(), data.begin(), data.end());
            const uint32_t crc = libdeflate_crc32(0, td.data(), td.size());
            unsigned char cb[4] = {(unsigned char)(crc >> 24), (unsigned char)(crc >> 16), (unsigned char)(crc >> 8), (unsigned char)crc};
            fwrite(len, 1, 4, f); fwrite(td.data(), 1, td.size(), f); fwrite(cb, 1, 4, f);
        };
        static const unsigned char sig[8] = {137, 80, 78, 71, 13, 10, 26, 10};
        fwrite(sig, 1, 8, f);
        vector<unsigned char> ih = {(unsigned char)(W >> 24), (unsigned char)(W >> 16), (unsigned char)(W >> 8), (unsigned char)W,
                                    (unsigned char)(H >> 24), (unsigned char)(H >> 16), (unsigned char)(H >> 8), (unsigned char)H, 8, 2, 0, 0, 0};
        chunk("IHDR", ih);
        // physical size: 150 dpi = 5906 pixels per metre
        vector<unsigned char> phys = {0, 0, 23, 18, 0, 0, 23, 18, 1};
        chunk("pHYs", phys);
        chunk("IDAT", zd);
        chunk("IEND", {});
        if (fclose(f) != 0) die("cannot write " + path);
    }
};

// ------------------------------------------------------------------ layout
vector<double> ticks(double lo, double hi, int n, double& step) {
    const double range = hi - lo;
    step = 1;
    if (!(range > 0)) return {lo};
    const double raw = range / n, mag = std::pow(10.0, std::floor(std::log10(raw))), f = raw / mag;
    step = (f < 1.5 ? 1 : f < 2.25 ? 2 : f < 3.5 ? 2.5 : f < 7.5 ? 5 : 10) * mag;
    vector<double> t;
    for (double v = std::ceil(lo / step - 1e-9) * step; v <= hi + 1e-9 * step; v += step) t.push_back(std::fabs(v) < 1e-9 * step ? 0.0 : v);
    return t;
}
string tick_label(double v, double step) {
    int dec = 0;
    while (dec < 6 && std::fabs(step * std::pow(10.0, dec) - std::round(step * std::pow(10.0, dec))) > 1e-6) dec++;
    char b[32];
    snprintf(b, sizeof b, "%.*f", dec, v);
    return b;
}
uint32_t ld_colour(double r2) {
    if (!std::isfinite(r2)) return NA_COL;
    return LD_COL[std::min(4, std::max(0, (int)std::floor(r2 / 0.2)))];
}

const double W = 504, ML = 48, MR = 10, MT = 8, PH = 150, PG = 18, MB = 36;   // 7 inches wide
const double R_DOT = 2.2, SW_DOT = 0.3, R_SIG = 4.2, SW_SIG = 0.5, AXIS = 0.6, TICK = 3, LINE_H = 10.5;

void draw(Canvas& cv, const PlotData& d, double H) {
    const size_t m = d.mb.size();
    cv.rect(0, 0, W, H, 0xFFFFFF);
    double xlo = INFINITY, xhi = -INFINITY;
    for (double v : d.mb) if (std::isfinite(v)) { xlo = std::min(xlo, v); xhi = std::max(xhi, v); }
    if (!(xhi > xlo)) { xlo -= 0.05; xhi += 0.05; }
    auto X = [&](double v) { return ML + (v - xlo) / (xhi - xlo) * (W - ML - MR); };
    double xstep = 1;
    const vector<double> xt = ticks(xlo, xhi, 5, xstep);
    const int np = 1 + (int)d.cond + (int)d.cs_panel;
    std::vector<bool> is_sig(m, false);
    for (int j : d.sig) is_sig[(size_t)j] = true;
    // the -log10 P panels share one scale, with room above for the legend
    double top_v = 0;
    for (size_t j = 0; j < m; j++) {
        if (std::isfinite(d.lp[j])) top_v = std::max(top_v, d.lp[j]);
        if (d.cond && std::isfinite(d.lpc[j])) top_v = std::max(top_v, d.lpc[j]);
    }
    if (d.cond) for (double v : d.sig_lpc) if (std::isfinite(v)) top_v = std::max(top_v, v);
    const double ymax_p = std::max(4.0, top_v * 1.5);
    vector<int> order(m);
    for (size_t j = 0; j < m; j++) order[j] = (int)j;
    std::stable_sort(order.begin(), order.end(), [&](int a, int b) {   // no LD first, the highest r^2 on top
        const double ra = d.r2[(size_t)a], rb = d.r2[(size_t)b];
        if (std::isfinite(ra) != std::isfinite(rb)) return !std::isfinite(ra);
        return std::isfinite(ra) && ra < rb;
    });

    for (int pi = 0; pi < np; pi++) {
        const int kind = pi == 0 ? 0 : (pi == 1 && d.cond) ? 1 : 2;   // 0 GWAS, 1 conditional, 2 credible sets
        const double top = MT + pi * (PH + PG), bot = top + PH;
        const double ymax = kind == 2 ? 1.0 : ymax_p;
        auto Y = [&](double v) { return bot - v / ymax * PH; };
        // axes and ticks
        cv.rect(ML - AXIS / 2, top, ML + AXIS / 2, bot + AXIS / 2, BLACK);
        cv.rect(ML - AXIS / 2, bot - AXIS / 2, W - MR, bot + AXIS / 2, BLACK);
        double ystep = 1;
        for (double t : ticks(0, ymax, kind == 2 ? 2 : 4, ystep)) {
            cv.rect(ML - TICK, Y(t) - AXIS / 2, ML, Y(t) + AXIS / 2, BLACK);
            cv.text(ML - TICK - 2, Y(t) + 2.9, {{tick_label(t, ystep), REG, 0}}, 2, false, BLACK);
        }
        for (double t : xt) {
            cv.rect(X(t) - AXIS / 2, bot, X(t) + AXIS / 2, bot + TICK, BLACK);
            if (pi == np - 1) cv.text(X(t), bot + TICK + 9, {{tick_label(t, xstep), REG, 0}}, 1, false, BLACK);
        }
        if (kind == 2) cv.text(14, (top + bot) / 2, {{"PP", REG, 0}}, 1, true, BLACK);
        else cv.text(14, (top + bot) / 2, {{"\xe2\x88\x92log", REG, 0}, {"10", SMALL, 2.2}, {" ", REG, 0}, {"P", OBL, 0}}, 1, true, BLACK);
        cv.text(ML + 5, top + 9, {{kind == 0 ? "GWAS" : kind == 1 ? d.cond_name : "Credible sets", BOLD, 0}}, 0, false, BLACK);
        if (kind != 2) {
            const double g = -std::log10(d.p_cut);
            if (g < ymax)
                for (double x = ML; x < W - MR; x += 5) cv.rect(x, Y(g) - 0.25, std::min(x + 3, W - MR), Y(g) + 0.25, GREY);
            const vector<double>& v = kind == 0 ? d.lp : d.lpc;
            for (int j : order)
                if (!is_sig[(size_t)j] && std::isfinite(v[(size_t)j]) && std::isfinite(d.mb[(size_t)j]))
                    cv.circle(X(d.mb[(size_t)j]), Y(v[(size_t)j]), R_DOT, ld_colour(d.r2[(size_t)j]), SW_DOT);
            for (size_t k = 0; k < d.sig.size(); k++) {
                const double vv = kind == 0 ? d.lp[(size_t)d.sig[k]] : d.sig_lpc[k];
                if (std::isfinite(vv)) cv.diamond(X(d.mb[(size_t)d.sig[k]]), Y(vv), R_SIG, SIG_COL, SW_SIG);
            }
            if (kind == 0) {
                if (!d.sig.empty()) {   // the legend: the signal SNPs, then r^2 from high to low (their names: the sets' legend)
                    vector<std::pair<int, string>> ent = {{-1, "Signal"}, {4, "0.8\xe2\x80\x93" "1"}, {3, "0.6\xe2\x80\x93" "0.8"}, {2, "0.4\xe2\x80\x93" "0.6"},
                                                          {1, "0.2\xe2\x80\x93" "0.4"}, {0, "0\xe2\x80\x93" "0.2"}};
                    double tw = 0;
                    for (auto& e : ent) tw = std::max(tw, text_width({{e.second, REG, 0}}));
                    const double mx = W - MR - 4 - tw - 9;
                    double y = top + 10;
                    cv.text(mx - R_SIG, y, {{"r", REG, 0}, {"2", SMALL, -3.2}}, 0, false, BLACK);
                    for (auto& e : ent) {
                        y += LINE_H;
                        if (e.first < 0) cv.diamond(mx, y - 2.9, R_SIG * 0.85, SIG_COL, SW_SIG);
                        else cv.circle(mx, y - 2.9, R_DOT * 1.15, LD_COL[e.first], SW_DOT);
                        cv.text(mx + 7, y, {{e.second, REG, 0}}, 0, false, BLACK);
                    }
                }
            }
        } else {
            for (size_t k = 0; k < d.cs.size(); k++)
                for (auto& e : d.cs[k])
                    if (e.first != d.sig[k]) cv.circle(X(d.mb[(size_t)e.first]), Y(e.second), R_DOT, SET_COL[k % 6], SW_DOT);
            for (size_t k = 0; k < d.cs.size(); k++)
                for (auto& e : d.cs[k])
                    if (e.first == d.sig[k]) cv.diamond(X(d.mb[(size_t)e.first]), Y(e.second), R_SIG, SET_COL[k % 6], SW_SIG);
            // the legend: each set with its signal SNP
            double tw = 0;
            vector<string> names;
            for (size_t k = 0; k < d.cs.size(); k++) {
                names.push_back(std::to_string(k + 1) + "  " + d.sig_name[k]);
                tw = std::max(tw, text_width({{names.back(), REG, 0}}));
            }
            const double mx = W - MR - 4 - tw - 9;
            double y = top + 10;
            for (size_t k = 0; k < d.cs.size() && k < 12; k++) {
                cv.circle(mx, y - 2.9, R_DOT * 1.15, SET_COL[k % 6], SW_DOT);
                cv.text(mx + 7, y, {{names[k], REG, 0}}, 0, false, BLACK);
                y += LINE_H;
            }
        }
    }
    const double bot_last = MT + np * PH + (np - 1) * PG;
    cv.text((ML + W - MR) / 2, bot_last + TICK + 23, {{"chr" + d.chr + " position (Mb)", REG, 0}}, 1, false, BLACK);
}
}   // namespace

void write_plot(const string& path, const PlotData& d, bool png) {
    const int np = 1 + (int)d.cond + (int)d.cs_panel;
    const double H = MT + np * PH + (np - 1) * PG + MB;
    if (png) {
        Png c(W, H);
        draw(c, d, H);
        c.save(path);
        return;
    }
    Svg c;
    draw(c, d, H);
    c.end_group();
    char head[512];
    snprintf(head, sizeof head,
             "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"%.3fin\" height=\"%.3fin\" viewBox=\"0 0 %.1f %.1f\" "
             "font-family=\"Arial, Helvetica, 'DejaVu Sans', sans-serif\">\n",
             W / 72, H / 72, W, H);
    const string text = string(head) + c.o + "</svg>\n";
    FILE* f = fopen(path.c_str(), "wb");
    if (!f) die("cannot write " + path);
    fputs(text.c_str(), f);
    if (fclose(f) != 0) die("cannot write " + path);
}
