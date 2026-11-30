// fastCOND: the model of GCTA-COJO (Yang et al. 2012) on an LD matrix. Two algorithms give the same numbers:
//   gcta  GCTA 1.94.1's steps: the matrices of the selected SNPs (B, B_N) and their LD with every SNP (Z, Z_N)
//         rebuilt at every step, B and B_N inverted afresh, and Z_N,j' B_N^-1 formed for every candidate j (O(m k^2));
//   fast  the same k x k matrices and checks, but every candidate's statistic from bJ = B_N^-1 D b (O(k) per
//         candidate) and its collinearity from U = L^-1 Z (L L' = B, one new row of U per added SNP: O(k m)).
// Independent code; GCTA (GPL-3) was read, not copied.
#include "cojo.hpp"

#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <algorithm>
#include <cmath>
#include <unordered_map>
#include <unordered_set>

using Eigen::MatrixXd;
using Eigen::VectorXd;
typedef Eigen::SparseMatrix<double, Eigen::ColMajor, long long> SpMat;

static double pchisq1(double x) { return x <= 0 ? 1.0 : std::erfc(std::sqrt(0.5 * x)); }
static double median_gcta(vector<double> v) {   // GCTA's CommFunc::median
    if (v.size() == 1) return v[0];
    std::stable_sort(v.begin(), v.end());
    const size_t n = v.size();
    return n % 2 ? v[(n - 1) / 2] : (v[n / 2] + v[n / 2 - 1]) / 2;
}

namespace {
struct CondOut { double b = 0, se = 0, p = 2, chi = -1; };   // p = 2: not computed (collinear or unusable), as GCTA

class Cojo {
public:
    CojoArgs a;                          // a copy: the selection may change its p cut-off (--cojo-top-SNPs)
    const Snps& s;
    LdRows& ld;
    const size_t m;
    vector<double> b, se, chisq, p, Nd, msx, msxb, DN;
    vector<char> unusable;               // effective N <= 0, or no LD (NA in the LD file: monomorphic or missing there)
    double Vp = 0, Ve = 0, gc = -1, shrink = 1.0;
    long long n_backward = 0, n_collinear = 0, n_cond = 0, n_insert = 0, n_bad_nd = 0, n_na_ld = 0, n_ve_fallback = 0;
    std::unordered_map<int, vector<double>> rows;

    // the matrices of the selected SNPs `cur` (ascending, as GCTA keeps them)
    vector<int> cur;
    MatrixXd B, BN, Bi, BNi;
    VectorXd DNs;
    bool have_B = false;
    MatrixXd Z, ZN;                      // gcta: k x m
    bool have_Z = false;
    vector<int> uorder;                  // fast: the SNPs of U's rows, in the order they were added
    vector<vector<double>> U, UN;        // U = L^-1 Z (B's scale); UN the same on B_N's scale (--cojo-exact)
    vector<double> q, qN;                // column sums of squares: Z_j' B^-1 Z_j and Z_N,j' B_N^-1 Z_N,j
    bool have_U = false;

    Cojo(const CojoArgs& a_, const Snps& s_, LdRows& ld_) : a(a_), s(s_), ld(ld_), m(s_.size()) {}

    // a row of the LD matrix; NA pairs (fastLD: a SNP monomorphic or missing in the LD sample) make that SNP
    // unusable: a row that is mostly NA is the row of such a SNP, otherwise its NA columns are such SNPs
    const vector<double>& R(int i) {
        auto it = rows.find(i);
        if (it != rows.end()) return it->second;
        Tic t(ST_LD_ROWS);
        vector<double>& v = rows[i];
        ld.row(i, v);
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
    double rr(int i, int j) { return i == j ? 1.0 : near(i, j) ? R(i)[(size_t)j] * shrink : 0.0; }
    double Bij(int i, int j) { return i == j ? msxb[(size_t)i] : rr(i, j) * std::sqrt(msxb[(size_t)i] * msxb[(size_t)j]); }
    double BNij(int i, int j) {
        return i == j ? DN[(size_t)i] : rr(i, j) * std::min(Nd[(size_t)i], Nd[(size_t)j]) * std::sqrt(msx[(size_t)i] * msx[(size_t)j]);
    }

    void prepare(const MaFile& ma) {
        Tic t(ST_VP);
        Vp = median_gcta(ma.vp);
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
            // GCTA: the reference genotypes' variance; here 2p(1-p) of the LD sample's frequency when known, else the GWAS's
            const double fr = s.ref_freq[j], vr = s.ref_var[j];
            msxb[j] = std::isnan(fr) ? msx[j] : 2.0 * fr * (1.0 - fr);
            if (std::isfinite(vr) && vr > 0) msx[j] = msxb[j] = vr;   // the dosage variance itself (X: males 0/2)
            Nd[j] = (Vp - msx[j] * b[j] * b[j]) / (msx[j] * se[j] * se[j]) + 1;   // GCTA, Yang et al. 2012 eq. 13
            DN[j] = msx[j] * Nd[j];
            if (!(Nd[j] > 0) || !(DN[j] > 0) || !(msxb[j] > 0) || !std::isfinite(DN[j])) { unusable[j] = 1; n_bad_nd++; }
        }
        Ve = Vp;
    }

    // B and B_N of the SNPs ix; GCTA's checks: LDLT of B with D >= 0 and sqrt(max D / min D) <= 30, and every SNP's
    // R^2 with the others (1 - 1 / (B_ii (B^-1)_ii)) at most the collinearity cutoff
    bool build(const vector<int>& ix, MatrixXd& B_, MatrixXd& BN_, MatrixXd& Bi_, MatrixXd& BNi_, VectorXd& DN_) {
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
        const VectorXd D = lb.vectorD();
        if (D.minCoeff() < 0 || std::sqrt(D.maxCoeff() / D.minCoeff()) > 30) return false;
        Bi_ = lb.solve(MatrixXd::Identity(k, k));
        for (long long i = 0; i < k; i++)
            if (1.0 - 1.0 / (B_(i, i) * Bi_(i, i)) > a.collinear) return false;
        Eigen::SimplicialLDLT<SpMat> ln(Ns);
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

    // gcta: Z (B's scale) and Z_N (B_N's scale) of the selected SNPs against every SNP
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
    // fast: one new row of U = L^-1 Z (and of UN on B_N's scale with --cojo-exact) for SNP x
    void add_U_row(int x) {
        const size_t t = U.size();
        const vector<double>& Rx = R(x);   // loaded before the parallel loop (the row cache is not thread safe)
        const double sx = std::sqrt(msxb[(size_t)x]), nx = Nd[(size_t)x], mx = std::sqrt(msx[(size_t)x]);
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
                double w = (j == x) ? DN[(size_t)x] : r * std::min(nx, Nd[(size_t)j]) * mx * std::sqrt(msx[(size_t)j]);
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

    // add SNP x to the selected set (GCTA's insert_B_and_Z): false, nothing changed, when the checks fail
    bool insert(int x) {
        Tic t(ST_INSERT);
        (void)R(x);
        if (unusable[(size_t)x]) return false;   // no LD for it in the LD file
        vector<int> ix = cur;
        ix.push_back(x);
        std::stable_sort(ix.begin(), ix.end());
        MatrixXd B_, BN_, Bi_, BNi_;
        VectorXd D_;
        if (!build(ix, B_, BN_, Bi_, BNi_, D_)) { n_collinear++; return false; }
        n_insert++;
        cur = ix; B = B_; BN = BN_; Bi = Bi_; BNi = BNi_; DNs = D_;
        if (a.gcta_algo) { if (have_Z) init_Z(); }   // GCTA copies the old rows and computes the new one: the same matrix
        else if (have_U) add_U_row(x);
        return true;
    }
    // remove SNP x (GCTA's erase_B_and_Z; the inverses are always refreshed, see the review)
    void erase(int x) {
        vector<int> ix;
        for (int y : cur) if (y != x) ix.push_back(y);
        if (ix.empty()) { cur.clear(); have_B = have_Z = have_U = false; return; }
        MatrixXd B_, BN_, Bi_, BNi_;
        VectorXd D_;
        build(ix, B_, BN_, Bi_, BNi_, D_);   // a subset of an accepted set
        cur = ix; B = B_; BN = BN_; Bi = Bi_; BNi = BNi_; DNs = D_;
        if (a.gcta_algo) { if (have_Z) init_Z(); }
        else if (have_U) {
            vector<int> order;
            for (int y : uorder) if (y != x) order.push_back(y);
            init_U(order);
        }
    }

    // --cojo-residual-ve: the residual variance after the selected SNPs (GCTA's formula for actual genotypes,
    // massoc_calcu_Ve): ((d - 1) Vp - sum_k D_k bJ_k b_k) / (d - k), d the median effective N of the selected SNPs
    double residual_ve(const VectorXd& bJ) {
        if (!a.residual_ve || cur.empty()) return Vp;
        vector<double> nd;
        double sum = 0;
        for (size_t k = 0; k < cur.size(); k++) { nd.push_back(Nd[(size_t)cur[k]]); sum += DNs((long long)k) * bJ((long long)k) * b[(size_t)cur[k]]; }
        const double d = median_gcta(nd), k = (double)cur.size();
        const double v = d - k >= 1 ? ((d - 1) * Vp - sum) / (d - k) : -1;
        if (!(v > 0)) { n_ve_fallback++; return Vp; }
        return v;
    }

    // joint effects of the selected SNPs: bJ = B_N^-1 D b, var = Ve diag(B_N^-1)
    void joint(VectorXd& bJ, VectorXd& sej, VectorXd& pJ, VectorXd& chiJ) {
        const long long k = (long long)cur.size();
        VectorXd db(k);
        for (long long i = 0; i < k; i++) db(i) = DNs(i) * b[(size_t)cur[(size_t)i]];
        bJ = BNi * db;
        Ve = residual_ve(bJ);
        sej = BNi.diagonal() * Ve;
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

    // conditional statistics of the candidates `rem` given the selected SNPs (GCTA's massoc_cond):
    //   GCTA (default)  bC = b_j - Z_N,j' bJ / D_j (the effect on the phenotype with the selected SNPs' effects taken out),
    //                   se^2 = Ve / D_j (GCTA since 2017: as if j were not in LD with them);
    //   --cojo-exact    the joint-model effect of j beside the selected SNPs, nu_j / (D_j - Z_N,j' B_N^-1 Z_N,j) with
    //                   nu_j = D_j b_j - Z_N,j' bJ, and its exact se^2 = Ve / (D_j - Z_N,j' B_N^-1 Z_N,j)
    // not computed (NA) when R^2 with the selected SNPs >= collinear, or for an unusable SNP
    vector<CondOut> conditional(const vector<int>& rem) {
        Tic t(ST_COND);
        n_cond++;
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
            for (size_t r = 0; r < rem.size(); r++) {   // serial, as GCTA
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
                    double zb = 0;   // Z_N,j' bJ
                    for (long long i = 0; i < k; i++) {
                        const int x = cur[(size_t)i];
                        if (!near(x, j)) continue;
                        zb += (*Rs[(size_t)i])[(size_t)j] * shrink * std::min(Nd[(size_t)x], Nd[(size_t)j]) * std::sqrt(msx[(size_t)x] * msx[(size_t)j]) * bJ(i);
                    }
                    num = B2 * b[(size_t)j] - zb;
                    ok = true;
                }
                finish(o[(size_t)r], j, num, a.exact ? qN[(size_t)j] : 0.0, ok);
            }
        }
        return o;
    }

    // the next candidate: the smallest p (GCTA, --gcta-compatible) or the largest chi-square (default); first on ties
    size_t pick_entry(const vector<CondOut>& c, const vector<char>& alive) const {
        size_t best = c.size();
        for (size_t r = 0; r < c.size(); r++) {
            if (!alive[r]) continue;
            if (best == c.size()) { best = r; continue; }
            if (a.by_p ? c[r].p < c[best].p : c[r].chi > c[best].chi) best = r;
        }
        return best;
    }

    // the last conditional statistics of every candidate, by SNP (for the .cma.cojo output)
    std::unordered_map<int, CondOut> last_cond;
    vector<int> last_cond_set;

    bool entry(vector<int>& slct, vector<int>& rem) {
        const vector<CondOut> c = conditional(rem);
        last_cond.clear();
        for (size_t r = 0; r < rem.size(); r++) last_cond[rem[r]] = c[r];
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
                slct.push_back(rem[k]);
                std::stable_sort(slct.begin(), slct.end());
                drop[k] = 1;
                prune();
                return true;
            }
            alive[k] = 0;
            if (!unusable[(size_t)rem[k]]) drop[k] = 1;   // collinear: dropped from the analysis, as GCTA; a SNP
        }                                                  // without LD stays, its conditional result NA
    }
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
                erase(slct[(size_t)k]);
                slct.erase(slct.begin() + k);
            } else break;
        }
    }
    void stepwise(vector<int>& slct, vector<int>& rem, int alg, long long top) {
        rem.clear();
        for (size_t j = 0; j < m; j++) rem.push_back((int)j);
        // the strongest marginal SNP with LD in the file (GCTA takes the strongest; one without LD would stop it)
        auto take_marginal = [&]() -> bool {
            for (;;) {
                size_t k = rem.size();
                for (size_t r = 0; r < rem.size(); r++)
                    if (!unusable[(size_t)rem[r]] && (k == rem.size() || chisq[(size_t)rem[r]] > chisq[(size_t)rem[k]])) k = r;
                if (k == rem.size() || p[(size_t)rem[k]] >= a.p_cutoff) return false;
                const int x = rem[k];
                (void)R(x);
                if (unusable[(size_t)x]) continue;   // no LD for it: it stays among the candidates, never chosen
                rem.erase(rem.begin() + (long long)k);
                slct.push_back(x);
                return true;
            }
        };
        if (!take_marginal()) return;
        if (alg == 0 && a.p_cutoff > 1e-3) { info("forward selection (p cut-off above 1e-3, as GCTA)"); alg = 1; }
        bool only_marginal = true;
        size_t prev = 0;
        while (!rem.empty()) {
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
                if (slct.size() % 5 == 0 && slct.size() > prev) info(std::to_string(slct.size()) + " SNPs selected");
                prev = std::max(prev, slct.size());
                if ((long long)slct.size() >= top) break;
            }
        }
        if (only_marginal && alg == 0) stay(slct);
        if (a.p_cutoff > 1e-3) stay(slct);
    }

    // ---------------- beyond GCTA
    // every SNP conditioned on the SNPs `given`, in the exact joint-model form: effect nu_j / den_j and SE
    // sqrt(Ve / den_j), nu_j = D_j b_j - Z_N,j' bJ, den_j = D_j - Z_N,j' B_N^-1 Z_N,j (the per-signal datasets)
    vector<CondOut> cond_exact(const vector<int>& given, double& ve_used) {
        Tic t(ST_COND);
        const long long k = (long long)given.size();
        vector<CondOut> o(m);
        MatrixXd BNg = MatrixXd::Zero(k, k), BNgi;
        VectorXd db(k), bJ = VectorXd::Zero(k);
        for (long long x = 0; x < k; x++) {
            db(x) = DN[(size_t)given[(size_t)x]] * b[(size_t)given[(size_t)x]];
            for (long long y = 0; y < k; y++) BNg(x, y) = (x == y || near(given[(size_t)x], given[(size_t)y])) ? BNij(given[(size_t)x], given[(size_t)y]) : 0.0;
        }
        if (k > 0) { BNgi = BNg.ldlt().solve(MatrixXd::Identity(k, k)); bJ = BNgi * db; }
        double ve = Vp;
        if (a.residual_ve && k > 0) {
            vector<double> nd;
            double sum = 0;
            for (long long x = 0; x < k; x++) { nd.push_back(Nd[(size_t)given[(size_t)x]]); sum += db(x) * bJ(x); }
            const double d = median_gcta(nd);
            const double v = d - (double)k >= 1 ? ((d - 1) * Vp - sum) / (d - (double)k) : -1;
            if (v > 0) ve = v; else n_ve_fallback++;
        }
        ve_used = ve;
        vector<const vector<double>*> Rs((size_t)k);
        for (long long x = 0; x < k; x++) Rs[(size_t)x] = &R(given[(size_t)x]);
        vector<char> isg(m, 0);
        for (int g : given) isg[(size_t)g] = 1;
#pragma omp parallel for schedule(static)
        for (long long j = 0; j < (long long)m; j++) {
            CondOut& c = o[(size_t)j];
            if (isg[(size_t)j] || unusable[(size_t)j] || !(DN[(size_t)j] > 0)) continue;
            VectorXd zn(k);
            for (long long x = 0; x < k; x++) {
                const int g = given[(size_t)x];
                zn(x) = near(g, (int)j) ? (*Rs[(size_t)x])[(size_t)j] * shrink * std::min(Nd[(size_t)g], Nd[(size_t)j]) * std::sqrt(msx[(size_t)g] * msx[(size_t)j]) : 0.0;
            }
            const double nu = DN[(size_t)j] * b[(size_t)j] - (k ? zn.dot(bJ) : 0.0);
            const double den = DN[(size_t)j] - (k ? zn.dot(BNgi * zn) : 0.0);
            if (!(den > 1e-10 * DN[(size_t)j])) continue;
            c.b = nu / den;
            c.se = std::sqrt(ve / den);
            const double z = c.b / c.se;
            c.chi = gc > 0 ? z * z / gc : z * z;
            c.p = pchisq1(c.chi);
        }
        return o;
    }
    // Wakefield's approximate Bayes factor of each SNP from its (conditional) effect and SE; the effect's prior
    // variance W = (prior SD x phenotype SD)^2, coloc's default for a quantitative trait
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
    // the variance the SNPs `set` explain together, bJ' C bJ / Vp, C their genotype covariance (LD included)
    double joint_r2(const vector<int>& set, const VectorXd& bJ) {
        double v = 0;
        for (size_t x = 0; x < set.size(); x++)
            for (size_t y = 0; y < set.size(); y++)
                v += bJ((long long)x) * bJ((long long)y) * (x == y ? msx[(size_t)set[x]] : rr(set[x], set[y]) * std::sqrt(msx[(size_t)set[x]] * msx[(size_t)set[y]]));
        return v / Vp;
    }
    // --ld-check: under z ~ N(R theta, R + lambda I), each SNP's z given all others: residual (Omega z)_j / Omega_jj,
    // statistic T_j = (Omega z)_j^2 / Omega_jj (chi-square 1 df without effects; large for a z inconsistent with the
    // LD, as after an allele flip or with a mismatched LD panel; also for a strong causal SNP its neighbours tag
    // badly). Reads the whole matrix: for testing.
    void ld_check_run(const string& out) {
        Tic t(ST_LD_ROWS);
        const long long n = (long long)m;
        MatrixXd S(n, n);
        vector<double> row;
        for (long long i = 0; i < n; i++) {
            ld.row((int)i, row);
            for (long long j = 0; j < n; j++) {
                const double v = row[(size_t)j];
                S(i, j) = i == j ? 1.0 + a.ld_check_lambda : (near((int)i, (int)j) && std::isfinite(v) && !unusable[(size_t)i] && !unusable[(size_t)j] ? v * shrink : 0.0);
            }
        }
        VectorXd z(n);
        for (long long j = 0; j < n; j++) z(j) = unusable[(size_t)j] ? 0.0 : b[(size_t)j] / se[(size_t)j];
        Eigen::LLT<MatrixXd> llt(S);
        if (llt.info() != Eigen::Success) { warn("--ld-check: the LD matrix plus the ridge is not positive definite: raise --ld-check-lambda"); return; }
        MatrixXd Oi = llt.solve(MatrixXd::Identity(n, n));
        S.resize(0, 0);
        // rounds, as DENTIST: the SNP with the largest T (P below 5e-8) is taken out and the rest tested again; a bad
        // z also distorts its neighbours' predictions, which recover once it is out. Taking SNP x out of the model is
        // a rank-1 update of the inverse: Oi <- Oi - Oi(:,x) Oi(x,:) / Oi(x,x)
        vector<char> out_(m, 0);
        for (size_t j = 0; j < m; j++) out_[j] = unusable[j];
        vector<int> round(m, 0);
        VectorXd T0(n), P0(n), Zp0(n);
        const int max_rounds = 200;
        for (int rd = 1; rd <= max_rounds; rd++) {
            VectorXd zz = z;
            for (long long j = 0; j < n; j++) if (out_[(size_t)j]) zz(j) = 0.0;
            const VectorXd Oz = Oi * zz;
            long long best = -1;
            double bestT = 0;
            for (long long j = 0; j < n; j++) {
                if (out_[(size_t)j]) continue;
                const double Tj = Oz(j) * Oz(j) / Oi(j, j);
                if (rd == 1) { T0(j) = Tj; P0(j) = pchisq1(Tj); Zp0(j) = z(j) - Oz(j) / Oi(j, j); }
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
        long long flagged = 0;
        vector<std::pair<int, long long>> removed;
        for (long long j = 0; j < n; j++) {
            o += s.id[(size_t)j] + "\t" + s.chr[(size_t)j] + "\t" + std::to_string(s.bp[(size_t)j]) + "\t";
            if (unusable[(size_t)j]) { o += "NA\tNA\tNA\tNA\tNA\n"; continue; }
            o += gcta_num(z(j)) + "\t" + gcta_num(Zp0(j)) + "\t" + gcta_num(T0(j)) + "\t" + gcta_num(P0(j)) + "\t" + (round[(size_t)j] ? std::to_string(round[(size_t)j]) : string("0")) + "\n";
            flagged += round[(size_t)j] > 0;
            if (round[(size_t)j]) removed.push_back({round[(size_t)j], j});
        }
        FILE* f = fopen((out + ".ldcheck.tsv").c_str(), "wb");
        if (!f) die("cannot write " + out + ".ldcheck.tsv");
        fputs(o.c_str(), f);
        fclose(f);
        std::sort(removed.begin(), removed.end());
        vector<std::pair<string, string>> r = {{"SNPs checked", fmt_int(n - (long long)std::count(unusable.begin(), unusable.end(), (char)1))},
                                               {"inconsistent with the LD (removed one by one while P < 5e-8)", fmt_int(flagged)},
                                               {"ridge", fmt_g(a.ld_check_lambda, 3)}, {"written", out + ".ldcheck.tsv"}};
        for (size_t k = 0; k < std::min<size_t>(5, removed.size()); k++) {
            const long long j = removed[k].second;
            r.push_back({"round " + std::to_string(removed[k].first), s.id[(size_t)j] + ": z " + fmt_g(z(j), 4) + ", predicted " + fmt_g(Zp0(j), 4) + ", T " + fmt_g(T0(j), 4)});
        }
        info_rows("LD check (each SNP's z against its neighbours' z and the LD):", r);
    }
};
}   // namespace

int run_cojo(const CojoArgs& a, const MaFile& ma, const Snps& s, LdRows& ld, long long ld_n) {
    Cojo c(a, s, ld);
    c.prepare(ma);
    const size_t m = s.size();
    vector<std::pair<string, string>> pr = {{"phenotypic variance (median over the summary statistics, as GCTA)", fmt_g(c.Vp, 6)}};
    if (c.gc > 0) pr.push_back({"genomic control factor", fmt_g(c.gc, 4)});
    pr.push_back({"SNP variances from", s.ref_freq.empty() || std::isnan(s.ref_freq[0]) ? "the GWAS frequencies (the LD sample's not given)" : "the LD sample's frequencies, as GCTA"});
    pr.push_back({"SNPs left out: effective N <= 0", fmt_int(c.n_bad_nd)});
    pr.push_back({"conditional effects and SEs", a.exact ? "--cojo-exact: the joint-model effect of each SNP beside the selected ones, exact SE" : "GCTA's: SE as if unlinked to the selected SNPs (conservative)"});
    pr.push_back({"residual variance", a.residual_ve ? "--cojo-residual-ve: after the selected SNPs" : "the phenotypic variance, as GCTA"});
    if (a.ld_ridge > 0) pr.push_back({"LD ridge (--ld-ridge)", "r x 1 / (1 + " + fmt_g(a.ld_ridge, 3) + ")"});
    info_rows("model:", pr);
    const string gsuf = c.gc > 0 ? "_GC" : "";
    auto common_cols = [&](int j) {
        const double fr = s.ref_freq[(size_t)j];
        return s.chr[(size_t)j] + "\t" + s.id[(size_t)j] + "\t" + std::to_string(s.bp[(size_t)j]) + "\t" + s.refA[(size_t)j] + "\t" +
               gcta_num(s.freq[(size_t)j]) + "\t" + gcta_num(c.b[(size_t)j]) + "\t" + gcta_num(c.se[(size_t)j]) + "\t" + gcta_num(c.p[(size_t)j]) + "\t" +
               gcta_num(c.Nd[(size_t)j]) + "\t" + (std::isnan(fr) ? string("NA") : gcta_num(fr));
    };
    auto write_jma = [&](const vector<int>& slct) {
        Tic t(ST_JOINT);
        if (!c.have_B || c.cur != slct) {
            if (!c.init_B(slct)) die("the SNPs of the joint analysis are collinear (R^2 above --cojo-collinear, or their LD matrix is near singular)");
        }
        Eigen::VectorXd bJ, sej, pJ, chiJ;
        c.joint(bJ, sej, pJ, chiJ);
        Tic w(ST_WRITE);
        string o = "Chr\tSNP\tbp\trefA\tfreq\tb\tse\tp" + gsuf + "\tn\tfreq_geno\tbJ\tbJ_se\tpJ" + gsuf + "\tLD_r\n";
        for (size_t i = 0; i < slct.size(); i++) {
            const int j = slct[i];
            o += common_cols(j) + "\t" + gcta_num(bJ((long long)i)) + "\t" + gcta_num(sej((long long)i)) + "\t" + gcta_num(pJ((long long)i)) + "\t" +
                 (i + 1 == slct.size() ? string("0") : gcta_num(c.rr(j, slct[i + 1]))) + "\n";
        }
        FILE* f = fopen((a.out + ".jma.cojo").c_str(), "wb");
        if (!f) die("cannot write " + a.out + ".jma.cojo");
        fputs(o.c_str(), f);
        fclose(f);
        o = "SNP\t";
        for (int j : slct) o += s.id[(size_t)j] + "\t";
        o += "\n";
        for (int x : slct) {
            o += s.id[(size_t)x] + "\t";
            for (int y : slct) o += gcta_num(c.rr(x, y)) + "\t";
            o += "\n";
        }
        f = fopen((a.out + ".ldr.cojo").c_str(), "wb");
        if (!f) die("cannot write " + a.out + ".ldr.cojo");
        fputs(o.c_str(), f);
        fclose(f);
        long long sig = 0;
        for (long long i = 0; i < pJ.size(); i++) sig += pJ(i) < c.a.p_cutoff;
        info_rows("joint analysis:", {{"SNPs", fmt_int((long long)slct.size())}, {"with joint p below the cut-off", fmt_int(sig)},
                                      {"residual variance used", fmt_g(c.Ve, 6)}, {"written", a.out + ".jma.cojo, " + a.out + ".ldr.cojo"}});
    };
    auto write_cma = [&](const vector<int>& rem) {
        Tic w(ST_WRITE);
        string o = "Chr\tSNP\tbp\trefA\tfreq\tb\tse\tp" + gsuf + "\tn\tfreq_geno\tbC\tbC_se\tpC" + gsuf + "\n";
        long long rows = 0, na = 0;
        for (int j : rem) {
            auto it = c.last_cond.find(j);
            const CondOut cc = it == c.last_cond.end() ? CondOut() : it->second;
            if (a.out_pc >= 0 && !(cc.p < a.out_pc)) continue;
            o += common_cols(j) + "\t";
            if (cc.p > 1.5) { o += "NA\tNA\tNA\n"; na++; }
            else o += gcta_num(cc.b) + "\t" + gcta_num(cc.se) + "\t" + gcta_num(cc.p) + "\n";
            rows++;
        }
        FILE* f = fopen((a.out + ".cma.cojo").c_str(), "wb");
        if (!f) die("cannot write " + a.out + ".cma.cojo");
        fputs(o.c_str(), f);
        fclose(f);
        info_rows("conditional analysis:", {{"SNPs", fmt_int(rows)}, {"not computed (collinear with the selected SNPs, or no LD)", fmt_int(na)}, {"written", a.out + ".cma.cojo"}});
    };

    // beyond GCTA: the variance the signals explain; per signal, every SNP conditioned on the other signals (exact
    // joint-model form: coloc and MR inputs) and, with --cojo-cs, posterior probabilities and a credible set
    auto signals_out = [&](const vector<int>& sig) {
        if (sig.empty()) return;
        if (!c.have_B || c.cur != sig) { if (!c.init_B(sig)) return; }
        Eigen::VectorXd bJ, sej, pJ, chiJ;
        c.joint(bJ, sej, pJ, chiJ);
        const double r2 = c.joint_r2(sig, bJ);
        const bool per = a.signal_cond || a.cs;
        vector<long long> cs_size(sig.size(), 0);
        vector<string> cs_top(sig.size(), "NA"), cs_top_pp(sig.size(), "NA");
        vector<int> in_cs(sig.size(), -1);
        string cso = "SIGNAL\tSIGNAL_SNP\tSNP\tBP\tPP\tCUM_PP\tR2_WITH_SIGNAL\n";
        if (per) {
            Tic t(ST_JOINT);
            for (size_t k = 0; k < sig.size(); k++) {
                vector<int> given;
                for (size_t x = 0; x < sig.size(); x++) if (x != k) given.push_back(sig[x]);
                double ve = 0;
                const vector<CondOut> cc = c.cond_exact(given, ve);
                string o = "CHR\tSNP\tBP\tEA\tREF\tEA_FREQ\tN\tBETA\tSE\tZ\tP\n";
                for (size_t j = 0; j < m; j++) {
                    o += s.chr[j] + "\t" + s.id[j] + "\t" + std::to_string(s.bp[j]) + "\t" + s.refA[j] + "\t" + s.other[j] + "\t" + gcta_num(s.freq[j]) + "\t" + gcta_num(c.Nd[j]) + "\t";
                    if (cc[j].p > 1.5) o += "NA\tNA\tNA\tNA\n";
                    else o += gcta_num(cc[j].b) + "\t" + gcta_num(cc[j].se) + "\t" + gcta_num(cc[j].b / cc[j].se) + "\t" + gcta_num(cc[j].p) + "\n";
                }
                if (a.signal_cond) {
                    Tic w(ST_WRITE);
                    const string fn = a.out + ".signal" + std::to_string(k + 1) + ".cond";
                    FILE* f = fopen(fn.c_str(), "wb");
                    if (!f) die("cannot write " + fn);
                    fputs(o.c_str(), f);
                    fclose(f);
                }
                if (a.cs) {
                    const vector<double> la = c.log_abf(cc);
                    double mx = -INFINITY;
                    for (double v : la) mx = std::max(mx, v);
                    vector<std::pair<double, size_t>> pp;
                    double tot = 0;
                    for (size_t j = 0; j < m; j++) if (std::isfinite(la[j])) { const double e = std::exp(la[j] - mx); pp.push_back({e, j}); tot += e; }
                    std::sort(pp.begin(), pp.end(), [](const std::pair<double, size_t>& x, const std::pair<double, size_t>& y) { return x.first > y.first; });
                    double cum = 0;
                    for (auto& e : pp) {
                        const double pr = e.first / tot;
                        cum += pr;
                        cs_size[k]++;
                        if ((int)e.second == sig[k]) in_cs[k] = 1;
                        cso += std::to_string(k + 1) + "\t" + s.id[(size_t)sig[k]] + "\t" + s.id[e.second] + "\t" + std::to_string(s.bp[e.second]) + "\t" + gcta_num(pr) + "\t" +
                               gcta_num(cum) + "\t" + gcta_num(std::pow(c.rr(sig[k], (int)e.second), 2)) + "\n";
                        if (cum >= a.cs_coverage) break;
                    }
                    if (in_cs[k] < 0) in_cs[k] = 0;
                    if (!pp.empty()) { cs_top[k] = s.id[pp[0].second]; cs_top_pp[k] = gcta_num(pp[0].first / tot); }
                }
            }
        }
        Tic w(ST_WRITE);
        string o = "SIGNAL\tSNP\tCHR\tBP\tEA\tREF\tEA_FREQ\tBETA_J\tSE_J\tP_J\tR2_ALONE" + string(a.cs ? "\tCS_SIZE\tCS_TOP_SNP\tCS_TOP_PP\tSNP_IN_CS" : "") + "\n";
        for (size_t k = 0; k < sig.size(); k++) {
            const int j = sig[k];
            o += std::to_string(k + 1) + "\t" + s.id[(size_t)j] + "\t" + s.chr[(size_t)j] + "\t" + std::to_string(s.bp[(size_t)j]) + "\t" + s.refA[(size_t)j] + "\t" +
                 s.other[(size_t)j] + "\t" + gcta_num(s.freq[(size_t)j]) + "\t" + gcta_num(bJ((long long)k)) + "\t" + gcta_num(sej((long long)k)) + "\t" +
                 gcta_num(pJ((long long)k)) + "\t" + gcta_num(c.msx[(size_t)j] * bJ((long long)k) * bJ((long long)k) / c.Vp);
            if (a.cs) o += "\t" + std::to_string(cs_size[k]) + "\t" + cs_top[k] + "\t" + cs_top_pp[k] + "\t" + std::to_string(in_cs[k]);
            o += "\n";
        }
        FILE* f = fopen((a.out + ".signals.tsv").c_str(), "wb");
        if (!f) die("cannot write " + a.out + ".signals.tsv");
        fputs(o.c_str(), f);
        fclose(f);
        if (a.cs) {
            f = fopen((a.out + ".cs.tsv").c_str(), "wb");
            if (!f) die("cannot write " + a.out + ".cs.tsv");
            fputs(cso.c_str(), f);
            fclose(f);
        }
        vector<std::pair<string, string>> r = {{"signals", fmt_int((long long)sig.size())}, {"phenotypic variance explained by them jointly", fmt_g(r2, 6)},
                                               {"written", a.out + ".signals.tsv"}};
        if (a.signal_cond) r.push_back({"per signal, every SNP conditioned on the other signals", a.out + ".signal1.cond ... .signal" + std::to_string(sig.size()) + ".cond (exact joint-model effects)"});
        if (a.cs) {
            long long tot_cs = 0, have = 0;
            for (size_t k = 0; k < sig.size(); k++) { tot_cs += cs_size[k]; have += in_cs[k] == 1; }
            r.push_back({"credible sets", fmt_g(100 * a.cs_coverage, 3) + "%, prior SD " + fmt_g(a.cs_prior_sd, 3) + " phenotype SD; " + fmt_int(tot_cs) +
                                              " SNPs in all; the selected SNP in its set for " + fmt_int(have) + " of " + fmt_int((long long)sig.size()) + " (" + a.out + ".cs.tsv)"});
        }
        info_rows("signals:", r);
    };

    if (a.slct || a.joint) {
        vector<int> slct, rem;
        const long long top = a.top < 0 ? (long long)1e15 : a.top;
        if (a.top >= 0) { c.a.p_cutoff = 0.5; info("p cut-off set to 0.5 because of --cojo-top-SNPs (as GCTA)"); }
        const double pcut = c.a.p_cutoff;
        if (a.slct && a.alg < 2) {
            info(string(a.alg == 0 ? "stepwise" : "forward") + " selection on " + fmt_int((long long)m) + " SNPs (p cut-off " + fmt_g(pcut, 3) +
                 ", collinearity cut-off " + fmt_g(a.collinear, 3) + ", next SNP by " + (a.by_p ? "smallest p, as GCTA" : "largest z^2") + ")");
            c.stepwise(slct, rem, a.alg, top);
            if (slct.empty()) { info("no SNP selected"); return 0; }
        } else {
            if (!a.extract.empty()) {
                std::unordered_set<string> want;
                FILE* f = fopen(a.extract.c_str(), "rb");
                if (!f) die("cannot open " + a.extract);
                char bufl[4096];
                while (fgets(bufl, sizeof bufl, f)) { auto w = split_ws(bufl); if (!w.empty()) want.insert(w[0]); }
                fclose(f);
                for (size_t j = 0; j < m; j++) if (want.count(s.id[j])) slct.push_back((int)j);
                info(fmt_int((long long)slct.size()) + " of the " + fmt_int((long long)want.size()) + " SNPs of " + a.extract + " found");
            } else
                for (size_t j = 0; j < m; j++) slct.push_back((int)j);
            for (int j : slct) (void)c.R(j);
            for (int j : slct) if (c.unusable[(size_t)j]) die("SNP " + s.id[(size_t)j] + " of the joint analysis has no LD in the LD file, or an effective N <= 0");
            if (a.alg == 2) { info("backward selection on " + fmt_int((long long)slct.size()) + " SNPs"); c.stay(slct); }
        }
        if (ld_n > 0 && (long long)slct.size() >= ld_n) die("more SNPs in the joint model than people in the LD sample");
        write_jma(slct);
        if (a.slct && a.alg != 2) {
            if (c.last_cond_set != c.cur && !rem.empty()) {   // the conditional results are given for the final set
                const vector<CondOut> cc = c.conditional(rem);
                c.last_cond.clear();
                for (size_t r = 0; r < rem.size(); r++) c.last_cond[rem[r]] = cc[r];
            }
            write_cma(rem);
            info_rows("selection:", {{"SNPs selected", fmt_int((long long)slct.size())}, {"removed by backward elimination", fmt_int(c.n_backward)},
                                     {"left out as collinear", fmt_int(c.n_collinear)}, {"without LD in the LD file (NA)", fmt_int(c.n_na_ld)},
                                     {"conditional passes", fmt_int(c.n_cond)}, {"LD rows read", fmt_int(ld.rows_read)}});
        }
        signals_out(slct);
    } else {
        // conditional on the given SNPs (GCTA's --cojo-cond)
        std::unordered_set<string> given;
        FILE* f = fopen(a.cond.c_str(), "rb");
        if (!f) die("cannot open " + a.cond);
        char bufl[4096];
        while (fgets(bufl, sizeof bufl, f)) { auto w = split_ws(bufl); if (!w.empty()) given.insert(w[0]); }
        fclose(f);
        vector<int> pg, rem;
        for (size_t j = 0; j < m; j++) (given.count(s.id[j]) ? pg : rem).push_back((int)j);
        if (pg.empty()) die("none of the given SNPs is in both the summary statistics and the LD file");
        for (int j : pg) (void)c.R(j);
        for (int j : pg) if (c.unusable[(size_t)j]) die("given SNP " + s.id[(size_t)j] + " has no LD in the LD file, or an effective N <= 0");
        info(fmt_int((long long)pg.size()) + " of the " + fmt_int((long long)given.size()) + " given SNPs found; conditioning the other " + fmt_int((long long)rem.size()));
        {
            Tic w(ST_WRITE);
            string o = "Chr\tSNP\tbp\trefA\tfreq\tb\tse\tp\n";
            for (int j : pg)
                o += s.chr[(size_t)j] + "\t" + s.id[(size_t)j] + "\t" + std::to_string(s.bp[(size_t)j]) + "\t" + s.refA[(size_t)j] + "\t" + gcta_num(s.freq[(size_t)j]) +
                     "\t" + gcta_num(c.b[(size_t)j]) + "\t" + gcta_num(c.se[(size_t)j]) + "\t" + gcta_num(c.p[(size_t)j]) + "\n";
            FILE* g = fopen((a.out + ".given.cojo").c_str(), "wb");
            if (!g) die("cannot write " + a.out + ".given.cojo");
            fputs(o.c_str(), g);
            fclose(g);
        }
        if (!c.init_B(pg)) die("the given SNPs are collinear (R^2 above --cojo-collinear, or their LD matrix is near singular)");
        const vector<CondOut> cc = c.conditional(rem);
        for (size_t r = 0; r < rem.size(); r++) c.last_cond[rem[r]] = cc[r];
        write_cma(rem);
    }
    if (a.ld_check) c.ld_check_run(a.out);
    if (c.n_ve_fallback) warn("--cojo-residual-ve: the residual variance was out of range " + fmt_int(c.n_ve_fallback) + " time(s); the phenotypic variance was used there");
    return 0;
}
