// GCTA-COJO's model on an LD matrix: the selected SNPs' matrices B and B_N, and every candidate's statistics from them.
#include "cojo.hpp"
#include "plot.hpp"

#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <algorithm>
#include <cmath>
#include <new>

using Eigen::MatrixXd;
using Eigen::VectorXd;
typedef Eigen::SparseMatrix<double, Eigen::ColMajor, long long> SpMat;

static double pchisq1(double x) { return x <= 0 ? 1.0 : std::erfc(std::sqrt(0.5 * x)); }
// Writes an output file and lists it in the log under `what`.
static void write_out(const string& path, const string& text, const string& what) {
    Tic w(ST_WRITE);
    write_file(path, text);
    if (!what.empty()) add_output(what, path);
}
// The median as GCTA takes it.
static double median_gcta(vector<double> v) {
    if (v.empty()) return NAN;
    if (v.size() == 1) return v[0];
    std::stable_sort(v.begin(), v.end());
    const size_t n = v.size();
    return n % 2 ? v[(n - 1) / 2] : (v[n / 2] + v[n / 2 - 1]) / 2;
}

namespace {
// A conditional result, where p = 2 means not computed.
struct CondOut { double b = 0, se = 0, p = 2, chi = -1; };

// The model's state: per-SNP quantities, the selected SNPs' matrices, and the LD rows read so far.
class Cojo {
public:
    CojoArgs a;
    const Snps& s;
    LdRows& ld;
    const size_t m;
    vector<double> b, se, chisq, p, Nd, msx, msxb, DN;
    vector<char> unusable;
    double Vp = 0, Ve = 0, gc = -1, shrink = 1.0;
    long long n_backward = 0, n_collinear = 0, n_bad_nd = 0, n_na_ld = 0, n_ve_fallback = 0;
    struct Step { char kind; int snp; double stat; };
    vector<Step> steps;
    vector<int> eliminated;
    vector<vector<double>> rows;
    vector<char> have_row;

    vector<int> cur;
    MatrixXd B, BN, Bi, BNi;
    VectorXd DNs;
    bool have_B = false;
    MatrixXd Z, ZN;
    bool have_Z = false;
    vector<int> uorder;
    vector<vector<double>> U, UN;
    vector<double> q, qN;
    bool have_U = false;

    Cojo(const CojoArgs& a_, const Snps& s_, LdRows& ld_) : a(a_), s(s_), ld(ld_), m(s_.size()), rows(s_.size()), have_row(s_.size(), 0) {}

    // Returns a row of the LD matrix and marks the SNPs without LD (NA) as unusable.
    const vector<double>& R(int i) {
        if (have_row[(size_t)i]) return rows[(size_t)i];
        Tic t(ST_LD_ROWS);
        vector<double>& v = rows[(size_t)i];
        ld.row(i, v);
        have_row[(size_t)i] = 1;
        size_t nn = 0;
        for (size_t j = 0; j < m; j++) if ((int)j != i && !std::isfinite(v[j])) nn++;
        const bool own = m > 2 && nn * 2 >= m - 1;
        for (size_t j = 0; j < m; j++) {
            if (std::isfinite(v[j])) continue;
            v[j] = 0.0;
            if (!own && (int)j != i && !unusable[j]) { unusable[j] = 1; n_na_ld++; }
        }
        if (own && !unusable[(size_t)i]) { unusable[(size_t)i] = 1; n_na_ld++; }
        return v;
    }
    bool near(int i, int j) const { return s.chr[(size_t)i] == s.chr[(size_t)j] && std::llabs(s.bp[(size_t)i] - s.bp[(size_t)j]) < a.wind; }
    // The file's r between two SNPs, 0 beyond the window, from whichever of the two rows is already held.
    double raw(int i, int j) {
        if (i == j) return 1.0;
        if (!near(i, j)) return 0.0;
        return have_row[(size_t)i] || !have_row[(size_t)j] ? R(i)[(size_t)j] : rows[(size_t)j][(size_t)i];
    }
    double rr(int i, int j) { return i == j ? 1.0 : raw(i, j) * shrink; }
    // The file's r of SNP i with the later SNPs js, without holding the row of i afterwards.
    void raw_tail(int i, const vector<int>& js, vector<double>& out) {
        if (have_row[(size_t)i]) {
            out.resize(js.size());
            for (size_t t = 0; t < js.size(); t++) out[t] = rows[(size_t)i][(size_t)js[t]];
        } else {
            Tic t(ST_LD_ROWS);
            ld.tail(i, js, out);
        }
        for (size_t t = 0; t < js.size(); t++)
            if (!near(i, js[t]) || !std::isfinite(out[t])) out[t] = 0.0;
    }
    double Bij(int i, int j) { return i == j ? msxb[(size_t)i] : rr(i, j) * std::sqrt(msxb[(size_t)i] * msxb[(size_t)j]); }
    vector<double> sdn, sqn;
    // The cross term of B_N per unit of r: sqrt(D_i D_j) times the share of people the two SNPs have in common.
    double wN(int i, int j) const {
        if (a.by_p) return std::min(Nd[(size_t)i], Nd[(size_t)j]) * std::sqrt(msx[(size_t)i] * msx[(size_t)j]);
        const double ni = sqn[(size_t)i], nj = sqn[(size_t)j];
        return sdn[(size_t)i] * sdn[(size_t)j] * (ni == nj ? 1.0 : std::min(ni, nj) / std::max(ni, nj));
    }
    double BNij(int i, int j) { return i == j ? DN[(size_t)i] : rr(i, j) * wN(i, j); }

    long long n_vp = 0;
    bool se_ols = false;
    long long n_strong = 0;
    double strong_score = NAN, strong_ols = NAN;
    // The phenotypic variance: the median of N h SE^2 over the SNPs without association (chi-square <= 2).
    double vp_from_null() {
        vector<std::pair<double, double>> cu;
        for (size_t j = 0; j < m; j++) {
            const double u = s.n_o[j] * msx[j] * se[j] * se[j];
            if (std::isfinite(u) && u > 0 && std::isfinite(chisq[j])) cu.emplace_back(chisq[j], u);
        }
        if (cu.empty()) return NAN;
        vector<double> u0;
        for (auto& e : cu) if (e.first <= 2.0) u0.push_back(e.second);
        if (u0.size() < 50) {
            std::stable_sort(cu.begin(), cu.end());
            u0.clear();
            for (size_t k = 0; k < std::min<size_t>(50, cu.size()); k++) u0.push_back(cu[k].second);
        }
        n_vp = (long long)u0.size();
        return median_gcta(u0);
    }

    // Sets each SNP's variance and its information D_j from its SE, read as a score test's or an ordinary regression's.
    void prepare(const MaFile& ma) {
        Tic t(ST_VP);
        if (a.gc) gc = a.gc_val > 0 ? a.gc_val : median_gcta(ma.chisq) / 0.455;
        shrink = 1.0 / (1.0 + a.ld_ridge);
        b = s.b; se = s.se;
        chisq.resize(m); p.resize(m); Nd.resize(m); msx.resize(m); msxb.resize(m); DN.resize(m);
        unusable.assign(m, 0);
        for (size_t j = 0; j < m; j++) {
            const double z = b[j] / se[j];
            chisq[j] = z * z;
            p[j] = pchisq1(gc > 0 ? chisq[j] / gc : chisq[j]);
            msx[j] = 2.0 * s.freq[j] * (1.0 - s.freq[j]);
            if (!a.by_p && std::isfinite(s.info[j])) msx[j] *= s.info[j];
            const double fr = s.ref_freq[j], vr = s.ref_var[j];
            msxb[j] = std::isnan(fr) ? msx[j] : 2.0 * fr * (1.0 - fr);
            if (std::isfinite(vr) && vr > 0) msx[j] = msxb[j] = vr;
        }
        Vp = a.by_p ? median_gcta(ma.vp) : vp_from_null();
        if (!(Vp > 0)) die("the phenotypic variance cannot be estimated from the summary statistics");
        if (!a.by_p) {
            vector<double> rs, ro;
            for (size_t j = 0; j < m; j++) {
                const double hb2 = msx[j] * b[j] * b[j], u = s.n_o[j] * msx[j] * se[j] * se[j];
                if (!(hb2 >= 0.02 * Vp) || !(u > 0) || !std::isfinite(u)) continue;
                rs.push_back(u / Vp);
                ro.push_back((u + hb2) / Vp);
            }
            n_strong = (long long)rs.size();
            if (n_strong > 0) {
                strong_score = median_gcta(rs);
                strong_ols = median_gcta(ro);
                se_ols = std::fabs(std::log(strong_ols)) < std::fabs(std::log(strong_score));
            }
        }
        sdn.resize(m); sqn.resize(m);
        for (size_t j = 0; j < m; j++) {
            if (a.by_p) Nd[j] = (Vp - msx[j] * b[j] * b[j]) / (msx[j] * se[j] * se[j]) + 1;
            else Nd[j] = Vp / (msx[j] * (se[j] * se[j] + (se_ols ? b[j] * b[j] / (s.n_o[j] - 2) : 0.0)));
            DN[j] = msx[j] * Nd[j];
            if (!(Nd[j] > 0) || !(DN[j] > 0) || !(msxb[j] > 0) || !std::isfinite(DN[j])) { unusable[j] = 1; n_bad_nd++; }
            sdn[j] = std::sqrt(std::max(DN[j], 0.0));
            sqn[j] = std::sqrt(std::max(s.n_o[j], 0.0));
        }
        Ve = Vp;
    }

    // Builds B, B_N and their inverses for the SNPs ix, and with `check` refuses a set that is collinear.
    bool build(const vector<int>& ix, MatrixXd& B_, MatrixXd& BN_, MatrixXd& Bi_, MatrixXd& BNi_, VectorXd& DN_, bool check = true) {
        const long long k = (long long)ix.size();
        B_.resize(k, k); BN_.resize(k, k); DN_.resize(k);
        vector<Eigen::Triplet<double, long long>> tb, tn;
        for (long long i = 0; i < k; i++) {
            B_(i, i) = msxb[(size_t)ix[(size_t)i]];
            BN_(i, i) = DN_(i) = DN[(size_t)ix[(size_t)i]];
            tb.emplace_back(i, i, B_(i, i));
            tn.emplace_back(i, i, BN_(i, i));
            for (long long j = i + 1; j < k; j++) {
                const int x = ix[(size_t)i], y = ix[(size_t)j];
                if (near(x, y)) {
                    B_(i, j) = B_(j, i) = Bij(x, y);
                    BN_(i, j) = BN_(j, i) = BNij(x, y);
                    tb.emplace_back(j, i, B_(j, i));
                    tn.emplace_back(j, i, BN_(j, i));
                } else B_(i, j) = B_(j, i) = BN_(i, j) = BN_(j, i) = 0.0;
            }
        }
        SpMat Bs(k, k), Ns(k, k);
        Bs.setFromTriplets(tb.begin(), tb.end());
        Ns.setFromTriplets(tn.begin(), tn.end());
        Eigen::SimplicialLDLT<SpMat> lb(Bs);
        if (check && lb.info() != Eigen::Success) return false;
        const VectorXd D = lb.vectorD();
        if (check) {
            if (a.by_p ? (D.minCoeff() < 0 || std::sqrt(D.maxCoeff() / D.minCoeff()) > 30) : !(D.minCoeff() > 0)) return false;
        }
        Bi_ = lb.solve(MatrixXd::Identity(k, k));
        if (check)
            for (long long i = 0; i < k; i++)
                if (1.0 - 1.0 / (B_(i, i) * Bi_(i, i)) > a.collinear) return false;
        Eigen::SimplicialLDLT<SpMat> ln(Ns);
        if (check && ln.info() != Eigen::Success) return false;
        BNi_ = ln.solve(MatrixXd::Identity(k, k));
        return true;
    }
    bool init_B(const vector<int>& ix) {
        MatrixXd B_, BN_, Bi_, BNi_;
        VectorXd D_;
        if (!build(ix, B_, BN_, Bi_, BNi_, D_)) return false;
        cur = ix; B = B_; BN = BN_; Bi = Bi_; BNi = BNi_; DNs = D_; have_B = true;
        have_Z = false; have_U = false;
        return true;
    }

    // The gcta algorithm's Z and Z_N: the selected SNPs against every SNP.
    void init_Z() {
        const long long k = (long long)cur.size();
        Z.setZero(k, (long long)m); ZN.setZero(k, (long long)m);
        for (long long i = 0; i < k; i++) {
            const int x = cur[(size_t)i];
            for (size_t j = 0; j < m; j++) {
                if ((int)j == x || !near(x, (int)j)) continue;
                Z(i, (long long)j) = Bij(x, (int)j);
                ZN(i, (long long)j) = BNij(x, (int)j);
            }
        }
        have_Z = true;
    }
    // The fast algorithm adds one row of U = L^-1 Z for SNP x, and of UN on B_N's scale.
    void add_U_row(int x) {
        const size_t t = U.size();
        const vector<double>& Rx = R(x);
        const double sx = std::sqrt(msxb[(size_t)x]);
        double ss = 0, ssN = 0;
        for (size_t r = 0; r < t; r++) {
            ss += U[r][(size_t)x] * U[r][(size_t)x];
            if (a.exact) ssN += UN[r][(size_t)x] * UN[r][(size_t)x];
        }
        const double d = std::sqrt(msxb[(size_t)x] - ss), dN = a.exact ? std::sqrt(DN[(size_t)x] - ssN) : 1.0;
        vector<double> row(m), rowN(a.exact ? m : 0);
#pragma omp parallel for schedule(static)
        for (long long j = 0; j < (long long)m; j++) {
            const bool nr = j != x && near(x, (int)j);
            const double r = nr ? Rx[(size_t)j] * shrink : 0.0;
            double v = (j == x) ? msxb[(size_t)x] : r * sx * std::sqrt(msxb[(size_t)j]);
            for (size_t k = 0; k < t; k++) v -= U[k][(size_t)x] * U[k][(size_t)j];
            row[(size_t)j] = v / d;
            if (a.exact) {
                double w = (j == x) ? DN[(size_t)x] : r * wN(x, (int)j);
                for (size_t k = 0; k < t; k++) w -= UN[k][(size_t)x] * UN[k][(size_t)j];
                rowN[(size_t)j] = w / dN;
            }
        }
        for (size_t j = 0; j < m; j++) {
            q[j] += row[j] * row[j];
            if (a.exact) qN[j] += rowN[j] * rowN[j];
        }
        U.push_back(std::move(row));
        if (a.exact) UN.push_back(std::move(rowN));
        uorder.push_back(x);
    }
    void init_U(const vector<int>& order) {
        U.clear(); UN.clear(); uorder.clear(); q.assign(m, 0.0); qN.assign(m, 0.0);
        for (int x : order) { (void)R(x); add_U_row(x); }
        have_U = true;
    }

    // Adds SNP x to the selected set, or returns false and changes nothing when the checks fail.
    bool insert(int x) {
        Tic t(ST_INSERT);
        if (cur.empty()) (void)R(x);
        if (unusable[(size_t)x]) return false;
        vector<int> ix = cur;
        ix.push_back(x);
        std::stable_sort(ix.begin(), ix.end());
        MatrixXd B_, BN_, Bi_, BNi_;
        VectorXd D_;
        // The checks need only its LD with the selected SNPs, which their rows hold, so its own row is read once it passes.
        if (!build(ix, B_, BN_, Bi_, BNi_, D_)) { n_collinear++; return false; }
        (void)R(x);
        if (unusable[(size_t)x]) return false;
        cur = ix; B = B_; BN = BN_; Bi = Bi_; BNi = BNi_; DNs = D_;
        if (a.gcta_algo) { if (have_Z) init_Z(); }
        else if (have_U) add_U_row(x);
        return true;
    }
    // Removes SNP x from the selected set and refreshes the inverses.
    void erase(int x) {
        vector<int> ix;
        for (int y : cur) if (y != x) ix.push_back(y);
        if (ix.empty()) { cur.clear(); have_B = have_Z = have_U = false; return; }
        MatrixXd B_, BN_, Bi_, BNi_;
        VectorXd D_;
        build(ix, B_, BN_, Bi_, BNi_, D_, false);
        cur = ix; B = B_; BN = BN_; Bi = Bi_; BNi = BNi_; DNs = D_;
        if (a.gcta_algo) { if (have_Z) init_Z(); }
        else if (have_U) {
            vector<int> order;
            for (int y : uorder) if (y != x) order.push_back(y);
            init_U(order);
        }
    }

    // The residual variance after k SNPs that explain the sum of squares ss, or Vp where that is out of range.
    double ve_after(double ss, double d, double k) {
        const double den = a.by_p ? d - k : d - 1 - k;
        const double v = den >= 1 ? ((d - 1) * Vp - ss) / den : -1;
        if (!(v > 0)) { n_ve_fallback++; return Vp; }
        return v;
    }
    double sel_d() const {
        vector<double> nd;
        for (int x : cur) nd.push_back(Nd[(size_t)x]);
        return median_gcta(nd);
    }
    double residual_ve(const VectorXd& bJ) {
        if (!a.residual_ve || cur.empty()) return Vp;
        double ss = 0;
        for (size_t k = 0; k < cur.size(); k++) ss += DNs((long long)k) * bJ((long long)k) * b[(size_t)cur[k]];
        return ve_after(ss, sel_d(), (double)cur.size());
    }

    // Joint effects of the selected SNPs, bJ = B_N^-1 D b, each tested against the residual variance without it.
    void joint(VectorXd& bJ, VectorXd& sej, VectorXd& pJ, VectorXd& chiJ) {
        const long long k = (long long)cur.size();
        VectorXd db(k);
        for (long long i = 0; i < k; i++) db(i) = DNs(i) * b[(size_t)cur[(size_t)i]];
        bJ = BNi * db;
        Ve = residual_ve(bJ);
        sej = BNi.diagonal() * Ve;
        if (a.residual_ve && !a.by_p) {
            const double ss = db.dot(bJ), d = sel_d();
            for (long long i = 0; i < k; i++)
                if (BNi(i, i) > 0) sej(i) = BNi(i, i) * ve_after(ss - bJ(i) * bJ(i) / BNi(i, i), d, (double)(k - 1));
        }
        pJ = VectorXd::Ones(k);
        chiJ = VectorXd::Zero(k);
        for (long long i = 0; i < k; i++) {
            if (sej(i) > 1.0e-30) {
                sej(i) = std::sqrt(sej(i));
                const double z = bJ(i) / sej(i);
                chiJ(i) = gc > 0 ? z * z / gc : z * z;
                pJ(i) = pchisq1(chiJ(i));
            } else { bJ(i) = 0; sej(i) = 0; }
        }
    }

    // Conditional statistics of the candidates given the selected SNPs: exact joint-model effects, or GCTA's form.
    vector<CondOut> conditional(const vector<int>& rem) {
        Tic t(ST_COND);
        const long long k = (long long)cur.size();
        VectorXd db(k), bsel(k);
        for (long long i = 0; i < k; i++) { bsel(i) = b[(size_t)cur[(size_t)i]]; db(i) = DNs(i) * bsel(i); }
        const VectorXd bJ = BNi * db;
        Ve = residual_ve(bJ);
        vector<CondOut> o(rem.size());
        const double cutoff = 1e-10 * Vp;
        auto finish = [&](CondOut& c, int j, double num, double qn, bool ok) {
            const double B2 = DN[(size_t)j];
            if (ok) {
                if (a.exact) {
                    const double den = B2 - qn;
                    if (den > 1e-10 * B2) { c.b = num / den; c.se = 1.0 / den; }
                } else { c.b = num / B2; c.se = 1.0 / B2; }
            }
            c.se *= Ve;
            if (c.se > cutoff) {
                c.se = std::sqrt(c.se);
                const double z = c.b / c.se;
                c.chi = gc > 0 ? z * z / gc : z * z;
                c.p = pchisq1(c.chi);
            } else c.se = 0;
        };
        if (a.gcta_algo) {
            if (!have_Z) init_Z();
            for (size_t r = 0; r < rem.size(); r++) {
                const long long j = rem[r];
                const double B2 = DN[(size_t)j];
                double num = 0, qn = 0;
                bool ok = false;
                if (B2 != 0.0 && !unusable[(size_t)j]) {
                    const VectorXd Z_Bi = (ZN.col(j).transpose() * BNi).transpose();
                    const VectorXd Z_Bi_buf = (Z.col(j).transpose() * Bi).transpose();
                    if (Z.col(j).dot(Z_Bi_buf) / msxb[(size_t)j] < a.collinear) {
                        num = B2 * b[(size_t)j] - Z_Bi.cwiseProduct(DNs).dot(bsel);
                        qn = ZN.col(j).dot(Z_Bi);
                        ok = true;
                    }
                }
                finish(o[r], (int)j, num, qn, ok);
            }
        } else {
            if (!have_U) init_U(cur);
            vector<const vector<double>*> Rs(cur.size());
            for (size_t i = 0; i < cur.size(); i++) Rs[i] = &R(cur[i]);
#pragma omp parallel for schedule(static)
            for (long long r = 0; r < (long long)rem.size(); r++) {
                const int j = rem[(size_t)r];
                const double B2 = DN[(size_t)j];
                double num = 0;
                bool ok = false;
                if (B2 != 0.0 && !unusable[(size_t)j] && q[(size_t)j] / msxb[(size_t)j] < a.collinear) {
                    double zb = 0;
                    for (long long i = 0; i < k; i++) {
                        const int x = cur[(size_t)i];
                        if (!near(x, j)) continue;
                        zb += (*Rs[(size_t)i])[(size_t)j] * shrink * wN(x, j) * bJ(i);
                    }
                    num = B2 * b[(size_t)j] - zb;
                    ok = true;
                }
                finish(o[(size_t)r], j, num, a.exact ? qN[(size_t)j] : 0.0, ok);
            }
        }
        return o;
    }

    // The next candidate: the largest chi-square, or with --gcta-compatible the smallest p, the first on ties.
    size_t pick_entry(const vector<CondOut>& c, const vector<char>& alive) const {
        size_t best = c.size();
        for (size_t r = 0; r < c.size(); r++) {
            if (!alive[r]) continue;
            if (best == c.size()) { best = r; continue; }
            if (a.by_p ? c[r].p < c[best].p : c[r].chi > c[best].chi) best = r;
        }
        return best;
    }

    vector<CondOut> last_cond;
    vector<int> last_cond_set;
    void keep_cond(const vector<int>& rem, const vector<CondOut>& c) {
        last_cond.assign(m, CondOut());
        for (size_t r = 0; r < rem.size(); r++) last_cond[(size_t)rem[r]] = c[r];
    }

    // Tries the candidates in that order until one passes the checks and enters.
    bool entry(vector<int>& slct, vector<int>& rem) {
        const vector<CondOut> c = conditional(rem);
        keep_cond(rem, c);
        last_cond_set = cur;
        vector<char> alive(rem.size(), 1), drop(rem.size(), 0);
        auto prune = [&]() {
            vector<int> keep;
            for (size_t r = 0; r < rem.size(); r++) if (!drop[r]) keep.push_back(rem[r]);
            rem = keep;
        };
        for (;;) {
            const size_t k = pick_entry(c, alive);
            if (k == c.size() || c[k].p >= a.p_cutoff) { prune(); return false; }
            if (insert(rem[k])) {
                steps.push_back({'c', rem[k], c[k].se > 0 ? c[k].b / c[k].se : NAN});
                slct.push_back(rem[k]);
                std::stable_sort(slct.begin(), slct.end());
                drop[k] = 1;
                prune();
                return true;
            }
            alive[k] = 0;
            if (!unusable[(size_t)rem[k]]) { drop[k] = 1; skipped.push_back(rem[k]); }
        }
    }
    vector<int> skipped;
    // Backward elimination: removes the SNP with the weakest joint test while its p is above the cut-off.
    void stay(vector<int>& slct) {
        Tic t(ST_BACKWARD);
        if (!have_B || cur != slct) {
            if (!init_B(slct)) die("the given SNPs are collinear (R^2 above --cojo-collinear, or the LD matrix of the set is near singular)");
        }
        while (!slct.empty()) {
            VectorXd bJ, sej, pJ, chiJ;
            joint(bJ, sej, pJ, chiJ);
            long long k = 0;
            for (long long i = 1; i < pJ.size(); i++)
                if (a.by_p ? pJ(i) > pJ(k) : chiJ(i) < chiJ(k)) k = i;
            if (pJ(k) > a.p_cutoff) {
                n_backward++;
                steps.push_back({'r', slct[(size_t)k], pJ(k)});
                eliminated.push_back(slct[(size_t)k]);
                erase(slct[(size_t)k]);
                slct.erase(slct.begin() + k);
            } else break;
        }
    }
    // The selection: the strongest marginal SNP, then entry and elimination steps until no candidate is left.
    void stepwise(vector<int>& slct, vector<int>& rem, int alg, long long top) {
        const Clock::time_point t_sel = Clock::now();
        rem.clear();
        for (size_t j = 0; j < m; j++) rem.push_back((int)j);
        auto take_marginal = [&]() -> bool {
            for (;;) {
                size_t k = rem.size();
                for (size_t r = 0; r < rem.size(); r++)
                    if (!unusable[(size_t)rem[r]] && (k == rem.size() || chisq[(size_t)rem[r]] > chisq[(size_t)rem[k]])) k = r;
                if (k == rem.size() || p[(size_t)rem[k]] >= a.p_cutoff) return false;
                const int x = rem[k];
                (void)R(x);
                if (unusable[(size_t)x]) continue;
                rem.erase(rem.begin() + (long long)k);
                slct.push_back(x);
                steps.push_back({'m', x, b[(size_t)x] / se[(size_t)x]});
                return true;
            }
        };
        if (!take_marginal()) return;
        if (alg == 0 && a.p_cutoff > 1e-3) alg = 1;
        bool only_marginal = true;
        size_t prev = 0;
        while (!rem.empty()) {
            if ((long long)slct.size() >= top) break;
            if (!slct.empty()) {
                only_marginal = false;
                if (!have_B || cur != slct) {
                    if (!init_B(slct)) die("the selected SNPs are collinear");
                }
                if (entry(slct, rem)) { if (alg == 0) stay(slct); }
                else break;
            } else {
                if (!take_marginal()) break;
                only_marginal = true;
            }
            if (!only_marginal) {
                if (slct.size() % 5 == 0 && slct.size() > prev && secs(t_sel) > 5)
                    log_line("  ... " + fmt_int((long long)slct.size()) + " selected, " + fmt_time(secs(t_sel)));
                prev = std::max(prev, slct.size());
            }
        }
        if (only_marginal && alg == 0) stay(slct);
        if (a.p_cutoff > 1e-3) stay(slct);
    }

    // For the per-signal analyses: with A the inverse for all signals, x'(A without t)y = x'Ay - (Ax)_t (Ay)_t / A_tt.
    struct Loo {
        VectorXd c;
        double ss = 0;
        vector<double> zc, zz;
        MatrixXd AR, Arr;
        vector<double> res;
    };
    // One pass over the SNPs with the full model, for every signal's leave-one-out results.
    Loo loo_prepare() {
        Tic t(ST_SIGNALS);
        const long long k = (long long)cur.size();
        Loo L;
        VectorXd db(k);
        for (long long x = 0; x < k; x++) db(x) = DNs(x) * b[(size_t)cur[(size_t)x]];
        L.c = BNi * db;
        L.ss = db.dot(L.c);
        L.zc.assign(m, 0.0); L.zz.assign(m, 0.0); L.res.assign(m, 1.0);
        MatrixXd Rk(k, k);
        L.Arr.resize(k, k);
        for (long long x = 0; x < k; x++)
            for (long long y = 0; y < k; y++) {
                Rk(x, y) = raw(cur[(size_t)x], cur[(size_t)y]);
                L.Arr(x, y) = Bi(x, y) * std::sqrt(msxb[(size_t)cur[(size_t)x]] * msxb[(size_t)cur[(size_t)y]]);
            }
        L.AR = Rk.ldlt().solve(MatrixXd::Identity(k, k));
        if (k < 2) return L;
        vector<const vector<double>*> Rs((size_t)k);
        for (long long x = 0; x < k; x++) Rs[(size_t)x] = &R(cur[(size_t)x]);
#pragma omp parallel
        {
            VectorXd z(k), r(k);
#pragma omp for schedule(static)
            for (long long j = 0; j < (long long)m; j++) {
                for (long long x = 0; x < k; x++) {
                    const int g = cur[(size_t)x];
                    r(x) = g == j ? 1.0 : near(g, (int)j) ? (*Rs[(size_t)x])[(size_t)j] : 0.0;
                    z(x) = g == j ? DN[(size_t)j] : r(x) * shrink * wN(g, (int)j);
                }
                L.zc[(size_t)j] = z.dot(L.c);
                L.zz[(size_t)j] = z.dot(BNi * z);
                L.res[(size_t)j] = 1.0 - r.dot(L.AR * r);
            }
        }
        return L;
    }
    // Every SNP conditioned on all signals but signal t, as exact joint-model effects with their SEs.
    vector<CondOut> loo_cond(const Loo& L, size_t t, double& ve_used) {
        Tic tic(ST_SIGNALS);
        const long long k = (long long)cur.size(), tt = (long long)t;
        const double att = BNi(tt, tt), ct = L.c(tt);
        double ve = Vp;
        if (a.residual_ve && k > 1) {
            vector<double> nd;
            for (long long x = 0; x < k; x++) if (x != tt) nd.push_back(Nd[(size_t)cur[(size_t)x]]);
            ve = ve_after(L.ss - ct * ct / att, median_gcta(nd), (double)(k - 1));
        }
        ve_used = ve;
        vector<CondOut> o(m);
        vector<const vector<double>*> Rs((size_t)k);
        for (long long x = 0; x < k; x++) Rs[(size_t)x] = &R(cur[(size_t)x]);
        vector<char> isg(m, 0);
        for (int g : cur) isg[(size_t)g] = 1;
        const int st = cur[t];
#pragma omp parallel for schedule(static)
        for (long long j = 0; j < (long long)m; j++) {
            CondOut& c = o[(size_t)j];
            if (unusable[(size_t)j] || !(DN[(size_t)j] > 0)) continue;
            if (j == st) {
                if (!(att > 0)) continue;
                c.b = ct;
                c.se = std::sqrt(ve * att);
            } else {
                if (isg[(size_t)j]) continue;
                double nu = DN[(size_t)j] * b[(size_t)j], den = DN[(size_t)j];
                if (k > 1) {
                    double ut = 0;
                    for (long long x = 0; x < k; x++) {
                        const int g = cur[(size_t)x];
                        if (near(g, (int)j)) ut += BNi(tt, x) * (*Rs[(size_t)x])[(size_t)j] * shrink * wN(g, (int)j);
                    }
                    nu -= L.zc[(size_t)j] - ut * ct / att;
                    den -= L.zz[(size_t)j] - ut * ut / att;
                }
                if (!(den > 1e-10 * DN[(size_t)j])) continue;
                c.b = nu / den;
                c.se = std::sqrt(ve / den);
            }
            const double z = c.b / c.se;
            c.chi = gc > 0 ? z * z / gc : z * z;
            c.p = pchisq1(c.chi);
        }
        return o;
    }
    // The partial r2 of SNP j with signal t given the other signals, NaN where it is not defined.
    double loo_partial_r2(const Loo& L, size_t t, int j) {
        const long long k = (long long)cur.size(), tt = (long long)t;
        if (k == 1) { const double r = raw(cur[0], j); return r * r; }
        double ur = 0;
        for (long long x = 0; x < k; x++) {
            const int g = cur[(size_t)x];
            ur += L.AR(tt, x) * (g == j ? 1.0 : near(g, j) ? rows[(size_t)g][(size_t)j] : 0.0);
        }
        const double att = L.AR(tt, tt), dk = 1.0 / att, dj = L.res[(size_t)j] + ur * ur / att;
        if (!(dj > 1e-10) || !(dk > 1e-10)) return NAN;
        return ur * ur / att / dj;
    }
    // The R2 of SNP j with all signals but signal t, with the r the selection uses.
    double loo_r2_others(const Loo& L, size_t t, int j) {
        const long long k = (long long)cur.size(), tt = (long long)t;
        VectorXd r(k);
        for (long long x = 0; x < k; x++) r(x) = rr(cur[(size_t)x], j);
        const VectorXd u = L.Arr * r;
        return r.dot(u) - u(tt) * u(tt) / L.Arr(tt, tt);
    }
    // Wakefield's log Bayes factor of each SNP, with prior variance (prior SD x phenotype SD)^2.
    vector<double> log_abf(const vector<CondOut>& c) const {
        const double W = a.cs_prior_sd * a.cs_prior_sd * Vp;
        vector<double> l(c.size(), -INFINITY);
        for (size_t j = 0; j < c.size(); j++) {
            if (c[j].p > 1.5 || !(c[j].se > 0)) continue;
            const double V = c[j].se * c[j].se, z = c[j].b / c[j].se;
            l[j] = 0.5 * std::log(V / (V + W)) + 0.5 * z * z * W / (V + W);
        }
        return l;
    }
    // The variance the SNPs explain together, bJ' C bJ / Vp, with C their genotype covariance.
    double joint_r2(const vector<int>& set, const VectorXd& bJ) {
        double v = 0;
        for (size_t x = 0; x < set.size(); x++)
            for (size_t y = 0; y < set.size(); y++)
                v += bJ((long long)x) * bJ((long long)y) * (x == y ? msx[(size_t)set[x]] : rr(set[x], set[y]) * std::sqrt(msx[(size_t)set[x]] * msx[(size_t)set[y]]));
        return v / Vp;
    }
    // Per SNP, the variance explained that is lost when it is dropped and the others are refitted.
    vector<double> unique_r2(const vector<int>& set, const VectorXd& bJ) {
        const long long k = (long long)set.size();
        MatrixXd C(k, k);
        for (long long x = 0; x < k; x++)
            for (long long y = 0; y < k; y++) {
                const int i = set[(size_t)x], j = set[(size_t)y];
                C(x, y) = x == y ? msx[(size_t)i] : rr(i, j) * std::sqrt(msx[(size_t)i] * msx[(size_t)j]);
            }
        const MatrixXd Ci = C.ldlt().solve(MatrixXd::Identity(k, k));
        vector<double> u((size_t)k, NAN);
        for (long long x = 0; x < k; x++) if (Ci(x, x) > 0) u[(size_t)x] = bJ(x) * bJ(x) / Ci(x, x) / Vp;
        return u;
    }
    // --ld-check: each SNP's z against the z that the other SNPs and the LD predict, the worst removed until none is left.
    void ld_check_run(const string& out) {
        Tic t(ST_LD_CHECK);
        const long long n = (long long)m;
        MatrixXd S, Oi;
        try {
            S.resize(n, n);
            Oi.resize(n, n);
        } catch (const std::bad_alloc&) {
            die("--ld-check holds the whole matrix twice, " + fmt_bytes(16.0 * (double)m * (double)m) + " for " + fmt_int(n) + " SNPs: out of memory");
        }
        vector<double> row;
        vector<char> bad(unusable.begin(), unusable.end());
        for (long long i = 0; i < n; i++) {
            ld.row((int)i, row);
            size_t nn = 0;
            for (long long j = 0; j < n; j++) if (j != i && !std::isfinite(row[(size_t)j])) nn++;
            if (m > 2 && nn * 2 >= m - 1) bad[(size_t)i] = 1;
            for (long long j = 0; j < n; j++) {
                const double v = row[(size_t)j];
                S(i, j) = i == j ? 1.0 + a.ld_check_lambda : (near((int)i, (int)j) && std::isfinite(v) ? v * shrink : 0.0);
            }
        }
        for (long long i = 0; i < n; i++)
            if (bad[(size_t)i]) { S.row(i).setZero(); S.col(i).setZero(); S(i, i) = 1.0 + a.ld_check_lambda; }
        VectorXd z(n);
        for (long long j = 0; j < n; j++) z(j) = bad[(size_t)j] ? 0.0 : b[(size_t)j] * std::sqrt(DN[(size_t)j] / Vp);
        {
            // Factorised in place, so that no third copy of the matrix is made.
            Eigen::LLT<Eigen::Ref<MatrixXd>> llt(S);
            if (llt.info() != Eigen::Success) { warn("--ld-check: the LD matrix plus the ridge is not positive definite: raise --ld-check-lambda"); return; }
            Oi.setIdentity();
            llt.solveInPlace(Oi);
        }
        S.resize(0, 0);
        vector<char> out_(bad);
        vector<int> round(m, 0);
        VectorXd T0(n), P0(n), Zp0(n);
        // Rounds: the SNP with the largest T leaves by a rank-1 update of the inverse, and the rest are tested again.
        for (int rd = 1;; rd++) {
            VectorXd zz = z;
            for (long long j = 0; j < n; j++) if (out_[(size_t)j]) zz(j) = 0.0;
            const VectorXd Oz = Oi * zz;
            long long best = -1;
            double bestT = 0;
            for (long long j = 0; j < n; j++) {
                if (out_[(size_t)j]) continue;
                const double Tj = Oz(j) * Oz(j) / Oi(j, j);
                T0(j) = Tj; P0(j) = pchisq1(Tj); Zp0(j) = z(j) - Oz(j) / Oi(j, j);
                if (Tj > bestT) { bestT = Tj; best = j; }
            }
            if (best < 0 || pchisq1(bestT) >= 5e-8) break;
            out_[(size_t)best] = 1;
            round[(size_t)best] = rd;
            const VectorXd col = Oi.col(best);
            const double d = Oi(best, best);
            Oi.noalias() -= col * col.transpose() / d;
            Oi.row(best).setZero();
            Oi.col(best).setZero();
            Oi(best, best) = 1.0;
        }
        string o = "SNP\tCHR\tBP\tZ\tZ_PREDICTED\tT\tP\tREMOVED_IN_ROUND\n";
        vector<std::pair<int, long long>> removed;
        long long checked = 0, top = -1;
        for (long long j = 0; j < n; j++) {
            o += s.id[(size_t)j] + "\t" + s.chr[(size_t)j] + "\t" + std::to_string(s.bp[(size_t)j]) + "\t";
            if (bad[(size_t)j]) { o += "NA\tNA\tNA\tNA\tNA\n"; continue; }
            o += gcta_num(z(j)) + "\t" + gcta_num(Zp0(j)) + "\t" + gcta_num(T0(j)) + "\t" + gcta_num(P0(j)) + "\t" + (round[(size_t)j] ? std::to_string(round[(size_t)j]) : string("0")) + "\n";
            checked++;
            if (!round[(size_t)j] && (top < 0 || T0(j) > T0(top))) top = j;
            if (round[(size_t)j]) removed.push_back({round[(size_t)j], j});
        }
        write_out(out + ".ldcheck.tsv", o, "LD check");
        std::sort(removed.begin(), removed.end());
        log_section("LD check (each SNP's z against the z that its neighbours and the LD predict)");
        log_row("Ridge", fmt_g(a.ld_check_lambda, 3));
        log_row("Rule", "P below 5e-8, removed one SNP at a time until none is left");
        log_row("z", "each SNP's z under the model, BETA sqrt(N h / Vp)");
        log_row("SNPs checked", fmt_int(checked));
        log_row("Inconsistent with the LD", fmt_int((long long)removed.size()));
        if (top >= 0) log_row(removed.empty() ? "Largest T" : "Largest T of the SNPs kept",
                              fmt_g(T0(top), 4) + " (" + s.id[(size_t)top] + ": z " + fmt_g(z(top), 4) + ", predicted " + fmt_g(Zp0(top), 4) + ")");
        if (removed.empty()) return;
        size_t w = 3;
        for (auto& e : removed) w = std::max(w, s.id[(size_t)e.second].size());
        char b[512];
        snprintf(b, sizeof b, "  %-7s%-*s  %-11s%-13s%s", "Round", (int)w, "SNP", "z", "Predicted z", "T");
        log_line(b);
        for (size_t k = 0; k < std::min<size_t>(10, removed.size()); k++) {
            const long long j = removed[k].second;
            snprintf(b, sizeof b, "  %-7d%-*s  %-11s%-13s%s", removed[k].first, (int)w, s.id[(size_t)j].c_str(), fmt_g(z(j), 4).c_str(),
                     fmt_g(Zp0(j), 4).c_str(), fmt_g(T0(j), 4).c_str());
            log_line(b);
        }
        if (removed.size() > 10) log_line("  ... " + fmt_int((long long)removed.size() - 10) + " more in " + out + ".ldcheck.tsv");
    }
};
}

// Runs the analysis the options ask for, writes the tables and logs the results.
int run_cojo(const CojoArgs& a, const MaFile& ma, const Snps& s, LdRows& ld, long long ld_n) {
    Cojo c(a, s, ld);
    c.prepare(ma);
    const size_t m = s.size();
    log_section("Model");
    log_row("Phenotypic variance", fmt_g(c.Vp, 6) + (a.by_p ? " (median of h (N SE^2 + N BETA^2 / (N - 1)) over SNPs)"
                                                            : " (median of N h SE^2 over " + fmt_int(c.n_vp) + " SNPs with chi-square <= 2)"));
    if (c.gc > 0) log_row("Genomic control lambda", fmt_g(c.gc, 4) + (a.gc_val > 0 ? " (given)" : " (median chi-square / 0.455)"));
    size_t n_rf = 0, n_rv = 0;
    for (size_t j = 0; j < m; j++) {
        n_rf += !std::isnan(s.ref_freq[j]);
        n_rv += std::isfinite(s.ref_var[j]) && s.ref_var[j] > 0;
    }
    (void)n_rf;
    size_t n_info = 0;
    for (size_t j = 0; j < m; j++) n_info += std::isfinite(s.info[j]);
    string sv;
    if (n_rv == m) sv = "dosage variance in the LD sample (allele2_var)";
    else {
        sv = "2p(1-p) of the GWAS's frequency";
        if (!a.by_p && n_info > 0) sv += n_info == m ? " x INFO" : " x INFO for " + fmt_int((long long)n_info) + " SNPs";
        if (n_rv > 0) sv += "; the LD sample's dosage variance for " + fmt_int((long long)n_rv) + " SNPs";
    }
    log_row("SNP variances", sv);
    {
        size_t n_inf = 0;
        for (size_t j = 0; j < m; j++) n_inf += std::isfinite(s.info_ld[j]);
        log_row("Info scores (INFO_LD)", n_inf == m ? "the LD sample's (--ld-freq)"
                                         : n_inf > 0 ? "the LD sample's for " + fmt_int((long long)n_inf) + " SNPs (--ld-freq)"
                                         : n_rf > 0  ? "none: the --ld-freq file has no info column (fastLD 1.2.0 writes it)"
                                                     : "none: no --ld-freq (fastLD --write-freq writes the info scores)");
    }
    {
        vector<double> nd;
        for (size_t j = 0; j < m; j++) if (!c.unusable[j]) nd.push_back(c.Nd[j]);
        const string med = nd.empty() ? "" : ", median " + fmt_int((long long)std::llround(median_gcta(nd)));
        if (!a.by_p) {
            const string at = c.n_strong > 0 ? "N h SE^2 / Vp of the " + fmt_int(c.n_strong) + " SNPs explaining >= 2%: " + fmt_g(c.strong_score, 4) +
                                                   ", with h BETA^2 added " + fmt_g(c.strong_ols, 4)
                                             : "no SNP explains 2%, where the two kinds differ by less than 2%";
            log_row("SE type", string(c.se_ols ? "ordinary regression" : "score test") + " (" + at + ")");
        }
        log_row("Effective N", (a.by_p ? "from each SNP's SE as an ordinary regression's, (Vp - h BETA^2) / (h SE^2) + 1"
                                : c.se_ols ? "from each SNP's SE, Vp / (h (SE^2 + BETA^2 / (N - 2)))" : "from each SNP's SE, Vp / (h SE^2)") + med);
    }
    log_row("Effective N <= 0 (left out)", fmt_int(c.n_bad_nd));
    log_row("Conditional effects", a.exact ? "joint-model effects with exact SEs" : "SE as if unlinked to the selected SNPs (conservative; --gcta-compatible)");
    log_row("Residual variance", !a.residual_ve ? "phenotypic variance"
                                 : a.by_p ? "after the selected SNPs (--cojo-residual-ve)"
                                          : "after the selected SNPs (--cojo-residual-ve); a selected SNP's own test without it");
    log_row("LD window", fmt_int(a.wind / 1000) + " kb");
    if (a.ld_ridge > 0) log_row("LD ridge", "r / (1 + " + fmt_g(a.ld_ridge, 3) + ")");
    if (a.gcta_algo) log_row("Algorithm", "matrices rebuilt and inverted at every step (--algo gcta)");
    const string gsuf = c.gc > 0 ? "_GC" : "";
    const string head = "SNP\tCHR\tBP\tEA\tREF\tEA_FREQ\tN_EFF\tBETA\tSE\tP" + gsuf + "\tEA_FREQ_LD\tINFO_LD";
    auto info_str = [&](int j) { const double v = s.info_ld[(size_t)j]; return std::isfinite(v) ? gcta_num(v) : string("NA"); };
    auto common_cols = [&](int j) {
        const size_t u = (size_t)j;
        const double fr = s.ref_freq[u];
        return s.id[u] + "\t" + s.chr[u] + "\t" + std::to_string(s.bp[u]) + "\t" + s.refA[u] + "\t" + s.other[u] + "\t" + gcta_num(s.freq[u]) + "\t" +
               gcta_num(c.Nd[u]) + "\t" + gcta_num(c.b[u]) + "\t" + gcta_num(c.se[u]) + "\t" + gcta_num(c.p[u]) + "\t" +
               (std::isnan(fr) ? string("NA") : gcta_num(fr)) + "\t" + info_str(j);
    };
    // Writes the joint effects and the LD between the joint-model SNPs.
    auto write_jma = [&](const vector<int>& slct) {
        Tic t(ST_JOINT);
        if (!c.have_B || c.cur != slct) {
            if (!c.init_B(slct)) die("the SNPs of the joint analysis are collinear (R^2 above --cojo-collinear, or their LD matrix is near singular)");
        }
        Eigen::VectorXd bJ, sej, pJ, chiJ;
        c.joint(bJ, sej, pJ, chiJ);
        string o = head + "\tBETA_J\tSE_J\tP_J" + gsuf + "\tR_NEXT\n";
        for (size_t i = 0; i < slct.size(); i++) {
            const int j = slct[i];
            o += common_cols(j) + "\t" + gcta_num(bJ((long long)i)) + "\t" + gcta_num(sej((long long)i)) + "\t" + gcta_num(pJ((long long)i)) + "\t" +
                 (i + 1 == slct.size() ? string("0") : gcta_num(c.rr(j, slct[i + 1]))) + "\n";
        }
        write_out(a.out + ".joint.tsv", o, "Joint effects");
        o = "SNP";
        for (int j : slct) o += "\t" + s.id[(size_t)j];
        o += "\n";
        for (int x : slct) {
            o += s.id[(size_t)x];
            for (int y : slct) o += "\t" + gcta_num(c.rr(x, y));
            o += "\n";
        }
        write_out(a.out + ".joint_ld.tsv", o, "LD of the joint-model SNPs");
    };
    struct CmaStats { long long rows = 0, na = 0, below = 0; };
    // Writes the conditional effects of the SNPs that are not selected.
    auto write_cma = [&](const vector<int>& rem) {
        Tic w(ST_WRITE);
        CmaStats st;
        string o = head + "\tBETA_C\tSE_C\tP_C" + gsuf + "\n";
        for (int j : rem) {
            const CondOut cc = c.last_cond.empty() ? CondOut() : c.last_cond[(size_t)j];
            if (a.out_pc >= 0 && !(cc.p < a.out_pc)) continue;
            o += common_cols(j) + "\t";
            if (cc.p > 1.5) { o += "NA\tNA\tNA\n"; st.na++; }
            else { o += gcta_num(cc.b) + "\t" + gcta_num(cc.se) + "\t" + gcta_num(cc.p) + "\n"; st.below += cc.p < c.a.p_cutoff; }
            st.rows++;
        }
        write_out(a.out + ".cond.tsv", o, "Conditional effects");
        return st;
    };
    auto log_cma = [&](const CmaStats& st, const string& given) {
        log_row("SNPs", fmt_int(st.rows));
        log_row("Not estimable", fmt_int(st.na) + " (collinear with the " + given + " SNPs, or no LD)");
        log_row("pC below the p cut-off", fmt_int(st.below));
        if (a.out_pc >= 0) log_row("Rows written", "pC below " + fmt_g(a.out_pc, 3) + " only (--restrict-output-pC)");
    };

    // Per signal, what the log and the plot need of its credible set.
    struct SignalStats {
        long long cs_total = 0, cs_have = 0;
        vector<int> sig;
        vector<long long> size;
        vector<string> top;
        vector<double> top_pp;
        vector<double> max_r2;
        vector<int> max_with;
        vector<double> top_r2;
        vector<string> top_info;
        vector<double> chi_j;
        long long cs_out_ld = 0;
        vector<vector<std::pair<int, double>>> cs_pp;
    };
    // Writes the signals table and, per signal, its conditional dataset and credible set.
    auto signals_out = [&](const vector<int>& sig, bool show_joint_p) {
        SignalStats st;
        if (sig.empty()) return st;
        if (!c.have_B || c.cur != sig) { if (!c.init_B(sig)) return st; }
        Eigen::VectorXd bJ, sej, pJ, chiJ;
        double r2 = 0;
        vector<double> ru, rm(sig.size());
        {
            Tic t(ST_JOINT);
            c.joint(bJ, sej, pJ, chiJ);
            r2 = c.joint_r2(sig, bJ);
            ru = c.unique_r2(sig, bJ);
            for (size_t k = 0; k < sig.size(); k++) rm[k] = c.msx[(size_t)sig[k]] * c.b[(size_t)sig[k]] * c.b[(size_t)sig[k]] / c.Vp;
        }
        const bool per = a.signal_cond || a.cs;
        vector<long long> cs_size(sig.size(), 0);
        vector<string> cs_top(sig.size(), "NA"), cs_top_pp(sig.size(), "NA");
        vector<int> in_cs(sig.size(), -1);
        vector<double> cs_top_ppv(sig.size(), NAN), cs_top_r2(sig.size(), NAN);
        vector<vector<int>> cs_mem(sig.size());
        vector<vector<std::pair<int, double>>> cs_pp(a.cs ? sig.size() : 0);
        vector<long long> cs_out_ld(sig.size(), 0);
        string cso = "SIGNAL\tSIGNAL_SNP\tSNP\tBP\tINFO_LD\tPP\tCUM_PP\tR2_WITH_SIGNAL\tPARTIAL_R2_WITH_SIGNAL\n";
        vector<string> cs_top_info(sig.size(), "NA");
        if (per) {
            Tic t(ST_SIGNALS);
            const Cojo::Loo L = c.loo_prepare();
            // Each SNP's own columns, the same in every signal's file.
            vector<string> own_cols(a.signal_cond ? m : 0);
            size_t own_len = 0;
            for (size_t j = 0; j < own_cols.size(); j++) {
                own_cols[j] = s.id[j] + "\t" + s.chr[j] + "\t" + std::to_string(s.bp[j]) + "\t" + s.refA[j] + "\t" + s.other[j] + "\t" + gcta_num(s.freq[j]) + "\t" +
                              info_str((int)j) + "\t" + gcta_num(c.Nd[j]) + "\t";
                own_len += own_cols[j].size();
            }
            for (size_t k = 0; k < sig.size(); k++) {
                double ve = 0;
                const vector<CondOut> cc = c.loo_cond(L, k, ve);
                if (a.signal_cond) {
                    string o = "SNP\tCHR\tBP\tEA\tREF\tEA_FREQ\tINFO_LD\tN_EFF\tBETA\tSE\tZ" + gsuf + "\tP" + gsuf + "\n";
                    o.reserve(o.size() + own_len + m * 48);
                    const double zs = c.gc > 0 ? 1.0 / std::sqrt(c.gc) : 1.0;
                    for (size_t j = 0; j < m; j++) {
                        o += own_cols[j];
                        if (cc[j].p > 1.5) { o += "NA\tNA\tNA\tNA\n"; continue; }
                        o += gcta_num(cc[j].b); o += '\t';
                        o += gcta_num(cc[j].se); o += '\t';
                        o += gcta_num(cc[j].b / cc[j].se * zs); o += '\t';
                        o += gcta_num(cc[j].p); o += '\n';
                    }
                    write_out(a.out + ".signal" + std::to_string(k + 1) + ".tsv", o, "");
                }
                if (a.cs) {
                    const vector<double> la = c.log_abf(cc);
                    vector<std::pair<double, size_t>> pp;
                    vector<size_t> keep;
                    double mx = -INFINITY, tot = 0;
                    for (size_t j = 0; j < m; j++) {
                        if (!std::isfinite(la[j])) continue;
                        if (a.cs_min_r2 > 0 && !(c.loo_partial_r2(L, k, (int)j) >= a.cs_min_r2)) { cs_out_ld[k]++; continue; }
                        keep.push_back(j);
                        mx = std::max(mx, la[j]);
                    }
                    for (size_t j : keep) { const double e = std::exp(la[j] - mx); pp.push_back({e, j}); tot += e; }
                    // The largest probability comes first, and among equal ones the signal SNP, then the file's order.
                    const size_t own = (size_t)sig[k];
                    std::sort(pp.begin(), pp.end(), [own](const std::pair<double, size_t>& x, const std::pair<double, size_t>& y) {
                        if (x.first != y.first) return x.first > y.first;
                        if ((x.second == own) != (y.second == own)) return x.second == own;
                        return x.second < y.second;
                    });
                    double cum = 0;
                    for (auto& e : pp) {
                        const double pr = e.first / tot;
                        const int j = (int)e.second;
                        cum += pr;
                        cs_size[k]++;
                        cs_mem[k].push_back(j);
                        cs_pp[k].push_back({j, pr});
                        if (j == sig[k]) in_cs[k] = 1;
                        const double r1 = c.raw(sig[k], j), p2 = c.loo_partial_r2(L, k, j);
                        cso += std::to_string(k + 1) + "\t" + s.id[(size_t)sig[k]] + "\t" + s.id[e.second] + "\t" + std::to_string(s.bp[e.second]) + "\t" + info_str(j) + "\t" +
                               gcta_num(pr) + "\t" + gcta_num(cum) + "\t" + gcta_num(r1 * r1) + "\t" + (std::isfinite(p2) ? gcta_num(p2) : string("NA")) + "\n";
                        if (cum >= a.cs_coverage) break;
                    }
                    if (in_cs[k] < 0) in_cs[k] = 0;
                    if (!pp.empty()) {
                        cs_top[k] = s.id[pp[0].second]; cs_top_pp[k] = gcta_num(pp[0].first / tot); cs_top_ppv[k] = pp[0].first / tot;
                        cs_top_info[k] = info_str((int)pp[0].second);
                    }
                    if (!pp.empty() && sig.size() > 1) cs_top_r2[k] = c.loo_r2_others(L, k, (int)pp[0].second);
                }
            }
            if (a.signal_cond)
                add_output("Per-signal datasets", a.out + ".signal1.tsv" + (sig.size() > 1 ? " to .signal" + std::to_string(sig.size()) + ".tsv" : string()));
        }
        // Per credible set, the largest r2 with a SNP of another set: every pair once, from the earlier SNP's row.
        vector<double> max_r2(sig.size(), NAN);
        vector<int> max_with(sig.size(), -1);
        if (a.cs && sig.size() > 1) {
            Tic t(ST_SIGNALS);
            const size_t K = sig.size();
            vector<std::pair<int, int>> mem;
            for (size_t k = 0; k < K; k++)
                for (int i : cs_mem[k]) mem.push_back({i, (int)k});
            std::sort(mem.begin(), mem.end());
            vector<size_t> first;
            for (size_t x = 0; x < mem.size(); x++)
                if (x == 0 || mem[x].first != mem[x - 1].first) first.push_back(x);
            const size_t U = first.size();
            first.push_back(mem.size());
            vector<double> best(K * K, 0.0);
            auto pairs = [&](size_t u, size_t v, double r2) {
                for (size_t x = first[u]; x < first[u + 1]; x++)
                    for (size_t y = first[v]; y < first[v + 1]; y++) {
                        const size_t k = (size_t)mem[x].second, l = (size_t)mem[y].second;
                        if (k == l) continue;
                        best[k * K + l] = std::max(best[k * K + l], r2);
                        best[l * K + k] = std::max(best[l * K + k], r2);
                    }
            };
            auto one_set = [&](size_t u) { return first[u + 1] - first[u] == 1; };
            vector<int> js;
            vector<size_t> vs;
            vector<double> rv;
            for (size_t u = 0; u < U; u++) {
                pairs(u, u, 1.0);
                js.clear(); vs.clear();
                for (size_t v = u + 1; v < U; v++) {
                    if (one_set(u) && one_set(v) && mem[first[u]].second == mem[first[v]].second) continue;
                    js.push_back(mem[first[v]].first);
                    vs.push_back(v);
                }
                if (js.empty()) continue;
                c.raw_tail(mem[first[u]].first, js, rv);
                for (size_t w = 0; w < vs.size(); w++) pairs(u, vs[w], rv[w] * rv[w]);
            }
            for (size_t k = 0; k < K; k++)
                for (size_t l = 0; l < K; l++) {
                    if (l == k || cs_mem[k].empty() || cs_mem[l].empty()) continue;
                    if (!(max_r2[k] >= best[k * K + l])) { max_r2[k] = best[k * K + l]; max_with[k] = (int)l; }
                }
        }
        string o = "SIGNAL\tSNP\tCHR\tBP\tEA\tREF\tEA_FREQ\tINFO_LD\tBETA_J\tSE_J\tP_J" + gsuf + "\tR2_MARGINAL\tR2_UNIQUE" +
                   string(a.cs ? "\tCS_SIZE\tCS_TOP_SNP\tCS_TOP_PP\tCS_TOP_INFO_LD\tSNP_IN_CS\tMAX_R2_CS\tMAX_R2_CS_SIGNAL" : "") + "\n";
        for (size_t k = 0; k < sig.size(); k++) {
            const int j = sig[k];
            o += std::to_string(k + 1) + "\t" + s.id[(size_t)j] + "\t" + s.chr[(size_t)j] + "\t" + std::to_string(s.bp[(size_t)j]) + "\t" + s.refA[(size_t)j] + "\t" +
                 s.other[(size_t)j] + "\t" + gcta_num(s.freq[(size_t)j]) + "\t" + info_str(j) + "\t" + gcta_num(bJ((long long)k)) + "\t" + gcta_num(sej((long long)k)) + "\t" +
                 gcta_num(pJ((long long)k)) + "\t" + gcta_num(rm[k]) + "\t" + (std::isfinite(ru[k]) ? gcta_num(ru[k]) : string("NA"));
            if (a.cs)
                o += "\t" + std::to_string(cs_size[k]) + "\t" + cs_top[k] + "\t" + cs_top_pp[k] + "\t" + cs_top_info[k] + "\t" + std::to_string(in_cs[k]) + "\t" +
                     (std::isfinite(max_r2[k]) ? gcta_num(max_r2[k]) : string("NA")) + "\t" + (max_with[k] >= 0 ? std::to_string(max_with[k] + 1) : string("NA"));
            o += "\n";
        }
        write_out(a.out + ".signals.tsv", o, "Signals");
        if (a.cs) write_out(a.out + ".cs.tsv", cso, "Credible sets");

        log_section(a.slct ? "Joint model of the selected SNPs" : "Joint model");
        int wid = 3, wea = 2;
        for (int j : sig) { wid = std::max(wid, (int)s.id[(size_t)j].size()); wea = std::max(wea, (int)s.refA[(size_t)j].size()); }
        char b[1024];
        snprintf(b, sizeof b, "  %-4s%-*s  %-*s  %-9s%-8s%-10s%-10s%-10s%-10s%-10s%-10s%-13s%s", "#", wid, "SNP", wea, "EA", "EA_FREQ", "INFO", "BETA", "SE", "P",
                 "BETA_J", "SE_J", "P_J", "R2_MARGINAL", "R2_UNIQUE");
        log_line(b);
        const size_t show = std::min<size_t>(sig.size(), 30);
        for (size_t k = 0; k < show; k++) {
            const int j = sig[k];
            const long long i = (long long)k;
            const double inf = s.info_ld[(size_t)j];
            snprintf(b, sizeof b, "  %-4d%-*s  %-*s  %-9s%-8s%-10s%-10s%-10s%-10s%-10s%-10s%-13s%s", (int)k + 1, wid, s.id[(size_t)j].c_str(), wea,
                     s.refA[(size_t)j].c_str(), fmt_g(s.freq[(size_t)j], 3).c_str(), std::isfinite(inf) ? fmt_g(inf, 3).c_str() : "NA",
                     fmt_g(c.b[(size_t)j], 4).c_str(), fmt_g(c.se[(size_t)j], 3).c_str(),
                     fmt_g(c.p[(size_t)j], 3).c_str(), fmt_g(bJ(i), 4).c_str(), fmt_g(sej(i), 3).c_str(), fmt_g(pJ(i), 3).c_str(),
                     fmt_g(rm[k], 3).c_str(), std::isfinite(ru[k]) ? fmt_g(ru[k], 3).c_str() : "NA");
            log_line(b);
        }
        if (sig.size() > show) log_line("  ... " + fmt_int((long long)(sig.size() - show)) + " more in " + a.out + ".signals.tsv");
        log_row("Variance explained jointly", fmt_g(r2, 6));
        if (show_joint_p) {
            long long n = 0;
            for (long long i = 0; i < pJ.size(); i++) n += pJ(i) < c.a.p_cutoff;
            log_row("Joint p below the p cut-off", fmt_int(n) + " of " + fmt_int((long long)sig.size()));
        }
        for (size_t k = 0; k < sig.size(); k++) { st.cs_total += cs_size[k]; st.cs_have += in_cs[k] == 1; }
        st.sig = sig; st.size = cs_size; st.top = cs_top; st.top_pp = cs_top_ppv; st.max_r2 = max_r2; st.max_with = max_with; st.top_r2 = cs_top_r2;
        st.top_info = cs_top_info;
        st.chi_j.assign(chiJ.data(), chiJ.data() + chiJ.size());
        st.cs_pp = cs_pp;
        for (long long v : cs_out_ld) st.cs_out_ld += v;
        return st;
    };

    // Collects what --plot shows and writes the figure.
    auto make_plot = [&](const vector<int>& sig, const SignalStats* st, bool cond) {
        if (!a.plot) return;
        Tic t(ST_WRITE);
        PlotData d;
        d.chr = m ? chrom_norm(s.chr[0]) : string();
        d.p_cut = a.p_cutoff;
        d.mb.resize(m); d.lp.resize(m); d.lpc.assign(m, NAN); d.r2.assign(m, NAN);
        const double g = c.gc > 0 ? c.gc : 1.0;
        for (size_t j = 0; j < m; j++) { d.mb[j] = s.bp[j] / 1e6; d.lp[j] = neglog10p_chi2(c.chisq[j] / g); }
        d.sig = sig;
        for (int x : sig) d.sig_name.push_back(s.id[(size_t)x]);
        if (!sig.empty())
            for (size_t j = 0; j < m; j++) {
                double mx = 0;
                for (int x : sig) { const double r = c.raw(x, (int)j); mx = std::max(mx, r * r); }
                d.r2[j] = mx;
            }
        if (cond) {
            d.cond = true;
            for (size_t j = 0; j < c.last_cond.size(); j++)
                if (c.last_cond[j].p <= 1.5 && c.last_cond[j].chi >= 0) d.lpc[j] = neglog10p_chi2(c.last_cond[j].chi);
            for (size_t k = 0; k < sig.size(); k++)
                d.sig_lpc.push_back(st && k < st->chi_j.size() ? neglog10p_chi2(st->chi_j[k]) : d.lp[(size_t)sig[k]]);
        }
        if (st && a.cs && st->cs_pp.size() == sig.size() && !sig.empty()) { d.cs = st->cs_pp; d.cs_panel = true; }
        const string path = a.out + (a.plot == 2 ? ".plot.png" : ".plot.svg");
        write_plot(path, d, a.plot == 2);
        add_output("Plot", path);
    };

    // Selection or joint analysis, then the conditional results, the signals and the credible sets.
    if (a.slct || a.joint) {
        vector<int> slct, rem;
        const long long top = a.top < 0 ? (long long)1e15 : a.top;
        if (a.top >= 0) c.a.p_cutoff = 0.5;
        const double pcut = c.a.p_cutoff;
        bool show_joint_p = true;
        if (a.slct && a.alg < 2) {
            const bool fwd = a.alg == 1 || pcut > 1e-3;
            log_section(fwd ? "Forward selection" : "Stepwise selection");
            if (a.alg == 0 && fwd) log_row("Method", "forward only (p cut-off above 1e-3)");
            log_row("p cut-off", fmt_g(pcut, 3) + (a.top >= 0 ? " (--cojo-top-SNPs)" : ""));
            if (a.top >= 0) log_row("SNPs at most", fmt_int(a.top));
            log_row("Collinearity cut-off (R2)", fmt_g(a.collinear, 3));
            log_row("Next SNP", a.by_p ? "smallest conditional p (--gcta-compatible)" : "largest conditional z^2");
            c.stepwise(slct, rem, a.alg, top);
            if (!fwd) {
                log_row("Entered the model", fmt_int((long long)slct.size() + c.n_backward));
                log_row("Removed by backward elimination", fmt_int(c.n_backward));
            }
            log_row("Selected (final)", fmt_int((long long)slct.size()));
            log_row("Skipped as collinear", fmt_int(c.n_collinear));
            log_row("Skipped: no LD (NA)", fmt_int(c.n_na_ld));
            log_row("LD rows read", fmt_int(ld.rows_read) + " of " + fmt_int((long long)m));
            if (!c.steps.empty()) {
                int w = 3;
                for (auto& e : c.steps) w = std::max(w, (int)s.id[(size_t)e.snp].size());
                char b[512];
                log_line("");
                snprintf(b, sizeof b, "  %-6s%-10s%-*s  %s", "Step", "Action", w, "SNP", "On");
                log_line(b);
                const size_t show = std::min<size_t>(c.steps.size(), 60);
                for (size_t i = 0; i < show; i++) {
                    const auto& e = c.steps[i];
                    const string on = e.kind == 'm' ? "marginal z " + fmt_g(e.stat, 4) : e.kind == 'c' ? "conditional z " + fmt_g(e.stat, 4)
                                                                                                  : "joint P " + fmt_g(e.stat, 3) + " (above the cut-off)";
                    snprintf(b, sizeof b, "  %-6d%-10s%-*s  %s", (int)i + 1, e.kind == 'r' ? "removed" : "entered", w, s.id[(size_t)e.snp].c_str(), on.c_str());
                    log_line(b);
                }
                if (c.steps.size() > show) log_line("  ... " + fmt_int((long long)(c.steps.size() - show)) + " more steps");
            }
            show_joint_p = fwd;
            if (slct.empty()) {
                make_plot({}, nullptr, false);
                if (a.ld_check) c.ld_check_run(a.out);
                return 0;
            }
        } else {
            long long listed = -1;
            if (!a.extract.empty()) {
                const auto want = read_name_list(a.extract);
                listed = (long long)want.size();
                for (size_t j = 0; j < m; j++) if (want.count(s.id[j])) slct.push_back((int)j);
            } else
                for (size_t j = 0; j < m; j++) slct.push_back((int)j);
            const string n_in = listed >= 0 ? fmt_int((long long)slct.size()) + " of the " + fmt_int(listed) + " in " + a.extract : fmt_int((long long)slct.size()) + " (all)";
            if (slct.empty()) die("no SNP of " + a.extract + " is analysed");
            for (int j : slct) (void)c.R(j);
            for (int j : slct) if (c.unusable[(size_t)j]) die("SNP " + s.id[(size_t)j] + " of the joint analysis has no LD in the LD matrix, or an effective N <= 0");
            if (a.alg == 2) {
                log_section("Backward selection");
                log_row("p cut-off", fmt_g(pcut, 3));
                log_row("Starting SNPs", n_in);
                c.stay(slct);
                log_row("Kept", fmt_int((long long)slct.size()));
                log_row("LD rows read", fmt_int(ld.rows_read) + " of " + fmt_int((long long)m));
                show_joint_p = false;
                if (slct.empty()) { make_plot({}, nullptr, false); if (a.ld_check) c.ld_check_run(a.out); return 0; }
            } else {
                log_section("Joint analysis");
                log_row("SNPs", n_in);
                log_row("LD rows read", fmt_int(ld.rows_read) + " of " + fmt_int((long long)m));
            }
        }
        if (ld_n > 0 && (long long)slct.size() >= ld_n) die("more SNPs in the joint model than people in the LD sample");
        write_jma(slct);
        const bool cma = a.slct && a.alg != 2;
        CmaStats cst;
        if (cma) {
            vector<int> out_rem = rem;
            out_rem.insert(out_rem.end(), c.eliminated.begin(), c.eliminated.end());
            out_rem.insert(out_rem.end(), c.skipped.begin(), c.skipped.end());
            std::sort(out_rem.begin(), out_rem.end());
            out_rem.erase(std::unique(out_rem.begin(), out_rem.end()), out_rem.end());
            if ((c.last_cond_set != c.cur || !c.eliminated.empty() || !c.skipped.empty()) && !out_rem.empty()) {
                c.keep_cond(out_rem, c.conditional(out_rem));
            }
            cst = write_cma(out_rem);
        }
        const SignalStats st = signals_out(slct, show_joint_p);
        make_plot(slct, &st, cma);
        if (cma) {
            log_section("Conditional analysis (given the selected SNPs)");
            log_cma(cst, "selected");
            if (!c.eliminated.empty()) {
                string names;
                for (size_t i = 0; i < c.eliminated.size() && i < 5; i++) names += (i ? ", " : "") + s.id[(size_t)c.eliminated[i]];
                if (c.eliminated.size() > 5) names += ", ...";
                log_row("Of them removed in the selection", fmt_int((long long)c.eliminated.size()) + " (" + names + ")");
            }
        }
        if (a.cs) {
            log_section("Credible sets");
            log_row("Coverage", fmt_g(100 * a.cs_coverage, 3) + "%");
            log_row("Prior SD of an effect", fmt_g(a.cs_prior_sd, 3) + " phenotype SD");
            log_row("Candidates", a.cs_min_r2 > 0 ? "SNPs with r2 >= " + fmt_g(a.cs_min_r2, 3) + " with the signal SNP (given the other signals); " +
                                                        fmt_int(st.cs_out_ld) + " left out across the sets"
                                                  : "every SNP (--cs-min-r2 0)");
            log_row("SNPs in the sets", fmt_int(st.cs_total));
            log_row("Signal SNP in its own set", fmt_int(st.cs_have) + " of " + fmt_int((long long)slct.size()));
            int w1 = 10, w2 = 7;
            for (size_t k = 0; k < st.sig.size(); k++) {
                w1 = std::max(w1, (int)s.id[(size_t)st.sig[k]].size());
                w2 = std::max(w2, (int)st.top[k].size());
            }
            char lb[1024];
            log_line("");
            snprintf(lb, sizeof lb, "  %-5s%-*s  %-6s%-*s  %-8s%-10s%s", "Set", w1, "Signal SNP", "SNPs", w2, "Top SNP", "Top PP", "Top INFO",
                     "Largest r2 with another set");
            log_line(lb);
            const size_t show = std::min<size_t>(st.sig.size(), 30);
            for (size_t k = 0; k < show; k++) {
                const string mr = std::isfinite(st.max_r2[k]) ? fmt_g(st.max_r2[k], 3) + " (set " + std::to_string(st.max_with[k] + 1) + ")" : "NA (one set)";
                const string ti = st.top_info[k] == "NA" ? string("NA") : fmt_g(atof(st.top_info[k].c_str()), 3);
                snprintf(lb, sizeof lb, "  %-5d%-*s  %-6lld%-*s  %-8s%-10s%s", (int)k + 1, w1, s.id[(size_t)st.sig[k]].c_str(), st.size[k], w2, st.top[k].c_str(),
                         std::isfinite(st.top_pp[k]) ? fmt_g(st.top_pp[k], 3).c_str() : "NA", ti.c_str(), mr.c_str());
                log_line(lb);
            }
            if (st.sig.size() > show) log_line("  ... " + fmt_int((long long)(st.sig.size() - show)) + " more in " + a.out + ".signals.tsv");
            bool first = true;
            for (size_t k = 0; k < st.sig.size(); k++) {
                if (st.top[k] == s.id[(size_t)st.sig[k]] || !(st.top_r2[k] > a.collinear)) continue;
                if (first) { log_line(""); first = false; }
                log_line("  Set " + std::to_string(k + 1) + ": its top SNP has R2 " + fmt_g(st.top_r2[k], 3) + " with the other signal SNPs, above the");
                log_line("  collinearity cut-off (" + fmt_g(a.collinear, 3) + "), so it cannot replace " + s.id[(size_t)st.sig[k]] + " in the joint model");
            }
        }
    } else {
        // Conditional analysis given the listed SNPs.
        const auto given = read_name_list(a.cond);
        vector<int> pg, rem;
        for (size_t j = 0; j < m; j++) (given.count(s.id[j]) ? pg : rem).push_back((int)j);
        if (pg.empty()) die("none of the SNPs in " + a.cond + " is analysed");
        for (int j : pg) (void)c.R(j);
        for (int j : pg) if (c.unusable[(size_t)j]) die("given SNP " + s.id[(size_t)j] + " has no LD in the LD matrix, or an effective N <= 0");
        string o = "SNP\tCHR\tBP\tEA\tREF\tEA_FREQ\tINFO_LD\tBETA\tSE\tP" + gsuf + "\n";
        for (int j : pg)
            o += s.id[(size_t)j] + "\t" + s.chr[(size_t)j] + "\t" + std::to_string(s.bp[(size_t)j]) + "\t" + s.refA[(size_t)j] + "\t" + s.other[(size_t)j] + "\t" +
                 gcta_num(s.freq[(size_t)j]) + "\t" + info_str(j) + "\t" + gcta_num(c.b[(size_t)j]) + "\t" + gcta_num(c.se[(size_t)j]) + "\t" + gcta_num(c.p[(size_t)j]) + "\n";
        write_out(a.out + ".given.tsv", o, "Given SNPs");
        if (!c.init_B(pg)) die("the given SNPs are collinear (R^2 above --cojo-collinear, or their LD matrix is near singular)");
        c.keep_cond(rem, c.conditional(rem));
        const CmaStats cst = write_cma(rem);
        make_plot(pg, nullptr, true);
        log_section("Conditional analysis (given the listed SNPs)");
        log_row("Given SNPs", fmt_int((long long)pg.size()) + " of the " + fmt_int((long long)given.size()) + " in " + a.cond);
        log_cma(cst, "given");
        log_row("LD rows read", fmt_int(ld.rows_read) + " of " + fmt_int((long long)m));
    }
    if (a.ld_check) c.ld_check_run(a.out);
    if (c.n_ve_fallback) warn("--cojo-residual-ve: the residual variance was out of range " + fmt_int(c.n_ve_fallback) + " time(s); the phenotypic variance was used there");
    return 0;
}
