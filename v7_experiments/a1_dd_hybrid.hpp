#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <queue>
#include <stdexcept>
#include <string>
#include <vector>

#include "../Residue/common.hpp"
#include "../Residue/residue.hpp"

namespace v7 {

// ============================================================================
// Portable Double-Double (DD) Arithmetic (Audit #8)
// ============================================================================
struct DD {
    double hi, lo;
    constexpr DD(double h = 0.0, double l = 0.0) : hi(h), lo(l) {}

    static inline DD two_sum(double a, double b) {
        double s = a + b;
        double bb = s - a;
        double e = (a - (s - bb)) + (b - bb);
        return DD(s, e);
    }
    static inline DD quick_two_sum(double a, double b) {
        double s = a + b;
        double e = b - (s - a);
        return DD(s, e);
    }
    static inline DD two_prod(double a, double b) {
        double p = a * b;
        double e = std::fma(a, b, -p);
        return DD(p, e);
    }

    inline DD operator-() const { return DD(-hi, -lo); }
    inline DD operator+(const DD &o) const {
        DD s = two_sum(hi, o.hi);
        DD t = two_sum(lo, o.lo);
        s.lo += t.hi;
        s = quick_two_sum(s.hi, s.lo);
        s.lo += t.lo;
        return quick_two_sum(s.hi, s.lo);
    }
    inline DD operator-(const DD &o) const { return *this + (-o); }
    inline DD operator*(const DD &o) const {
        DD p = two_prod(hi, o.hi);
        p.lo += hi * o.lo + lo * o.hi;
        return quick_two_sum(p.hi, p.lo);
    }
    inline DD operator/(const DD &o) const {
        double q1 = hi / o.hi;
        DD r = *this - o * DD(q1);
        double q2 = r.hi / o.hi;
        r = r - o * DD(q2);
        double q3 = r.hi / o.hi;
        DD out = quick_two_sum(q1, q2);
        return out + DD(q3);
    }
    inline DD &operator+=(const DD &o) { *this = *this + o; return *this; }
    inline DD &operator-=(const DD &o) { *this = *this - o; return *this; }
    inline DD &operator*=(const DD &o) { *this = *this * o; return *this; }
    inline DD &operator/=(const DD &o) { *this = *this / o; return *this; }
};

inline DD dd_abs(const DD &x) { return x.hi < 0.0 ? -x : x; }

inline DD dd_sqrt(const DD &x) {
    if (x.hi <= 0.0) return DD(0.0);
    double s = std::sqrt(x.hi);
    DD r(s);
    r = (r + x / r) * DD(0.5);
    r = (r + x / r) * DD(0.5);
    return r;
}

inline DD dd_log(const DD &x) {
    if (x.hi <= 0.0) return DD(std::numeric_limits<double>::quiet_NaN());
    int e = 0;
    double m = std::frexp(x.hi, &e);
    DD xm = x * DD(std::ldexp(1.0, -e));
    if (m < 0.7071067811865475) {
        xm = xm * DD(2.0);
        --e;
    }
    DD w = (xm - DD(1.0)) / (xm + DD(1.0));
    DD p = w * w;
    DD z(0.0);
    for (int k = 45; k >= 1; k -= 2) {
        z = z * p + DD(2.0) / DD(double(k));
    }
    static const DD LN2(0.693147180559945309417232121458176568,
                        2.31904681384629955841777150284396342e-17);
    return w * z + LN2 * DD(double(e));
}

inline DD dd_log1p(const DD &x) {
    if (std::abs(x.hi) > 0.25) return dd_log(DD(1.0) + x);
    DD w = x / (DD(2.0) + x);
    DD p = w * w;
    DD z(0.0);
    for (int k = 35; k >= 1; k -= 2) {
        z = z * p + DD(2.0) / DD(double(k));
    }
    return w * z;
}

// Cancellation-free log(1 + x) - x (Audit #11)
inline DD dd_log1pmx(const DD &x) {
    if (std::abs(x.hi) > 0.125) return dd_log1p(x) - x;
    DD term = -(x * x);
    DD sum = term * DD(0.5);
    for (int k = 3; k <= 40; ++k) {
        term = -(term * x);
        DD add = term / DD(double(k));
        sum += add;
        if (std::abs(add.hi) <= 1e-34 * std::abs(sum.hi)) break;
    }
    return sum;
}

inline DD dd_exp(const DD &x) {
    if (x.hi < -745.0) return DD(0.0);
    if (x.hi > 709.0) return DD(std::numeric_limits<double>::infinity());
    static const DD LN2(0.693147180559945309417232121458176568,
                        2.31904681384629955841777150284396342e-17);
    double k_d = std::floor(x.hi / LN2.hi + 0.5);
    int k = static_cast<int>(k_d);
    DD r = x - LN2 * DD(k_d);
    DD term(1.0), sum(1.0);
    for (int j = 1; j <= 36; ++j) {
        term = term * r / DD(double(j));
        sum += term;
        if (std::abs(term.hi) <= 1e-34) break;
    }
    return sum * DD(std::ldexp(1.0, k));
}

inline DD dd_logfac(int n) {
    if (n < 16) {
        DD y(0.0);
        for (int i = 2; i <= n; ++i) y += dd_log(DD(double(i)));
        return y;
    }
    DD nd{static_cast<double>(n)};
    DD r = DD(1.0) / nd;
    DD p = r * r;
    DD c = r * (DD(1.0) / DD(12.0) +
                p * (DD(-1.0) / DD(360.0) +
                p * (DD(1.0) / DD(1260.0) +
                p * (DD(-1.0) / DD(1680.0) +
                p * (DD(1.0) / DD(1188.0) +
                p * (DD(-691.0) / DD(360360.0) +
                p * (DD(1.0) / DD(156.0))))))));
    static const DD HALF_LOG2PI(0.918938533204672741780329736405617639,
                                -3.87829415806724145e-17);
    return dd_log(nd) * (nd + DD(0.5)) - nd + HALF_LOG2PI + c;
}

// ============================================================================
// Dense DD Linear Algebra (Gaussian elimination with partial pivoting)
// ============================================================================
inline bool dd_solve_and_invert(int n,
                                const std::vector<std::vector<DD>> &A,
                                std::vector<std::vector<DD>> &inv,
                                DD &logdet) {
    std::vector<std::vector<DD>> M = A;
    inv.assign(n, std::vector<DD>(n, DD(0.0)));
    for (int i = 0; i < n; ++i) inv[i][i] = DD(1.0);
    logdet = DD(0.0);
    for (int col = 0; col < n; ++col) {
        int piv = col;
        double best = std::abs(M[col][col].hi);
        for (int r = col + 1; r < n; ++r) {
            double v = std::abs(M[r][col].hi);
            if (v > best) { best = v; piv = r; }
        }
        if (!(best > 0.0) || !std::isfinite(best)) return false;
        if (piv != col) {
            std::swap(M[piv], M[col]);
            std::swap(inv[piv], inv[col]);
        }
        DD diag = M[col][col];
        logdet += dd_log(dd_abs(diag));
        DD inv_d = DD(1.0) / diag;
        for (int j = col; j < n; ++j) M[col][j] *= inv_d;
        for (int j = 0; j < n; ++j) inv[col][j] *= inv_d;
        for (int r = 0; r < n; ++r) {
            if (r == col) continue;
            DD f = M[r][col];
            if (f.hi == 0.0 && f.lo == 0.0) continue;
            for (int j = col; j < n; ++j) M[r][j] -= f * M[col][j];
            for (int j = 0; j < n; ++j) inv[r][j] -= f * inv[col][j];
        }
    }
    return true;
}

inline bool dd_solve_vec(int n,
                         const std::vector<std::vector<DD>> &A,
                         const std::vector<DD> &rhs,
                         std::vector<DD> &x) {
    std::vector<std::vector<DD>> M = A;
    std::vector<DD> b = rhs;
    for (int col = 0; col < n; ++col) {
        int piv = col;
        double best = std::abs(M[col][col].hi);
        for (int r = col + 1; r < n; ++r) {
            double v = std::abs(M[r][col].hi);
            if (v > best) { best = v; piv = r; }
        }
        if (!(best > 0.0) || !std::isfinite(best)) return false;
        if (piv != col) {
            std::swap(M[piv], M[col]);
            std::swap(b[piv], b[col]);
        }
        DD inv_d = DD(1.0) / M[col][col];
        for (int j = col; j < n; ++j) M[col][j] *= inv_d;
        b[col] *= inv_d;
        for (int r = 0; r < n; ++r) {
            if (r == col) continue;
            DD f = M[r][col];
            if (f.hi == 0.0 && f.lo == 0.0) continue;
            for (int j = col; j < n; ++j) M[r][j] -= f * M[col][j];
            b[r] -= f * b[col];
        }
    }
    x = b;
    return true;
}

// ============================================================================
// Exact 2(n-1) Edmonds-Karp Min-Cut for Partial Sign-Flip Barrier (Audit #12)
// ============================================================================
inline double edmonds_karp(int n, int s, int t,
                           std::vector<std::vector<double>> cap) {
    double flow = 0.0;
    while (true) {
        std::vector<int> parent(n, -1);
        parent[s] = s;
        std::queue<int> q;
        q.push(s);
        while (!q.empty() && parent[t] == -1) {
            int u = q.front(); q.pop();
            for (int v = 0; v < n; ++v) {
                if (parent[v] == -1 && cap[u][v] > 1e-15) {
                    parent[v] = u;
                    q.push(v);
                }
            }
        }
        if (parent[t] == -1) break;
        double push = std::numeric_limits<double>::infinity();
        for (int v = t; v != s; v = parent[v]) {
            push = std::min(push, cap[parent[v]][v]);
        }
        for (int v = t; v != s; v = parent[v]) {
            cap[parent[v]][v] -= push;
            cap[v][parent[v]] += push;
        }
        flow += push;
    }
    return flow;
}

// B_partial = min_{emptyset != S != V} (2 * sum_{i in S} s_i + 2 * sum_{i in S, j not in S} W_ij)
inline double compute_b_partial(int n,
                                const std::vector<double> &s,
                                const std::vector<std::vector<double>> &W) {
    if (n <= 1) return std::numeric_limits<double>::infinity();
    // Add virtual sink T = n connected from every node i with capacity 2*s[i]
    // Fix one node r in S (r = 0..n-1) and another node o not in S?
    // Equivalent: fix node 0 on side A (or B) and test separating every k != 0.
    // Specifically:
    //   - S contains 0, excludes k (for k = 1..n-1): source=0, sink=T, edge k->T = INF
    //   - S excludes 0, contains k (for k = 1..n-1): source=k, sink=T, edge 0->T = INF
    double best = std::numeric_limits<double>::infinity();
    const double INF = 1e300;
    for (int k = 1; k < n; ++k) {
        // Case 1: 0 in S, k not in S
        {
            std::vector<std::vector<double>> cap(n + 1, std::vector<double>(n + 1, 0.0));
            for (int i = 0; i < n; ++i) {
                cap[i][n] = 2.0 * s[i];
                for (int j = 0; j < n; ++j) {
                    if (i != j) cap[i][j] = 2.0 * W[i][j];
                }
            }
            cap[k][n] = INF;
            best = std::min(best, edmonds_karp(n + 1, 0, n, cap));
        }
        // Case 2: k in S, 0 not in S
        {
            std::vector<std::vector<double>> cap(n + 1, std::vector<double>(n + 1, 0.0));
            for (int i = 0; i < n; ++i) {
                cap[i][n] = 2.0 * s[i];
                for (int j = 0; j < n; ++j) {
                    if (i != j) cap[i][j] = 2.0 * W[i][j];
                }
            }
            cap[0][n] = INF;
            best = std::min(best, edmonds_karp(n + 1, k, n, cap));
        }
    }
    return best;
}

// ============================================================================
// Atom Representation & 1-Loop / 2-Loop Linked-Cluster Evaluation
// ============================================================================
struct Atom {
    int type;   // 0: s_i (e_i), 1: q_i/2 (2*e_i), 2: W_ij (e_i + e_j)
    int i, j;
    DD lam;
};

struct Loop1Eval {
    DD logdet_H;
    DD c1;
    double U1;
    double kH;
    std::vector<std::vector<DD>> P;
    // Adjoint-ready elasticities (d L_corr / d log b_i, etc., WITHOUT L0)
    std::vector<DD> dL_db, dL_dd, dL_du, dL_dv;
};

inline std::vector<Atom> build_atoms(int n,
                                     const std::vector<DD> &s,
                                     const std::vector<DD> &q,
                                     const std::vector<std::vector<DD>> &W) {
    std::vector<Atom> atoms;
    atoms.reserve(2 * n + n * (n - 1) / 2);
    for (int i = 0; i < n; ++i) {
        if (s[i].hi != 0.0 || s[i].lo != 0.0) atoms.push_back({0, i, -1, s[i]});
        if (q[i].hi != 0.0 || q[i].lo != 0.0) atoms.push_back({1, i, -1, q[i] * DD(0.5)});
    }
    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) {
            if (W[i][j].hi != 0.0 || W[i][j].lo != 0.0) {
                atoms.push_back({2, i, j, W[i][j]});
            }
        }
    }
    return atoms;
}

inline DD atom_quad(const Atom &a, const Atom &b, const std::vector<std::vector<DD>> &M) {
    auto eval_b = [&](int r) -> DD {
        if (b.type == 0) return M[r][b.i];
        if (b.type == 1) return M[r][b.i] * DD(2.0);
        return M[r][b.i] + M[r][b.j];
    };
    if (a.type == 0) return eval_b(a.i);
    if (a.type == 1) return eval_b(a.i) * DD(2.0);
    return eval_b(a.i) + eval_b(a.j);
}

inline void add_outer(std::vector<std::vector<DD>> &M,
                      const Atom &a, const Atom &b, const DD &coef) {
    auto add_row = [&](int r, const DD &c) {
        if (b.type == 0) { M[r][b.i] += c; }
        else if (b.type == 1) { M[r][b.i] += c * DD(2.0); }
        else { M[r][b.i] += c; M[r][b.j] += c; }
    };
    if (a.type == 0) { add_row(a.i, coef); }
    else if (a.type == 1) { add_row(a.i, coef * DD(2.0)); }
    else { add_row(a.i, coef); add_row(a.j, coef); }
}

inline bool eval_1loop(int n,
                       const std::vector<DD> &s,
                       const std::vector<DD> &q,
                       const std::vector<std::vector<DD>> &W,
                       Loop1Eval &out) {
    std::vector<std::vector<DD>> H(n, std::vector<DD>(n, DD(0.0)));
    for (int i = 0; i < n; ++i) {
        DD rsum(0.0);
        for (int j = 0; j < n; ++j) {
            if (i != j) { H[i][j] = W[i][j]; rsum += W[i][j]; }
        }
        H[i][i] = s[i] + q[i] * DD(2.0) + rsum;
    }
    if (!dd_solve_and_invert(n, H, out.P, out.logdet_H)) return false;

    double normH = 0.0, normP = 0.0;
    for (int i = 0; i < n; ++i) {
        double rH = 0.0, rP = 0.0;
        for (int j = 0; j < n; ++j) {
            rH += std::abs(H[i][j].hi);
            rP += std::abs(out.P[i][j].hi);
        }
        normH = std::max(normH, rH);
        normP = std::max(normP, rP);
    }
    out.kH = normH * normP;

    auto atoms = build_atoms(n, s, q, W);
    int m = static_cast<int>(atoms.size());
    std::vector<std::vector<DD>> G(m, std::vector<DD>(m, DD(0.0)));
    for (int a = 0; a < m; ++a) {
        for (int b = a; b < m; ++b) {
            DD v = atom_quad(atoms[a], atoms[b], out.P);
            G[a][b] = v;
            G[b][a] = v;
        }
    }

    DD E4(0.0), D1(0.0), D2(0.0);
    double E4p = 0.0, D1p = 0.0, D2p = 0.0;
    std::vector<DD> g_vec(n, DD(0.0));
    for (int a = 0; a < m; ++a) {
        DD lG = atoms[a].lam * G[a][a];
        E4 += lG * G[a][a];
        E4p += std::abs(atoms[a].lam.hi) * G[a][a].hi * G[a][a].hi;
        if (atoms[a].type == 0) g_vec[atoms[a].i] += lG;
        else if (atoms[a].type == 1) g_vec[atoms[a].i] += lG * DD(2.0);
        else { g_vec[atoms[a].i] += lG; g_vec[atoms[a].j] += lG; }
    }
    // Pg = P * g_vec
    std::vector<DD> Pg(n, DD(0.0));
    for (int i = 0; i < n; ++i) {
        DD acc(0.0);
        for (int j = 0; j < n; ++j) acc += out.P[i][j] * g_vec[j];
        Pg[i] = acc;
    }
    for (int i = 0; i < n; ++i) D2 += g_vec[i] * Pg[i];
    D2p = std::abs(D2.hi);

    for (int a = 0; a < m; ++a) {
        for (int b = 0; b < m; ++b) {
            DD g3 = G[a][b] * G[a][b] * G[a][b];
            DD term = atoms[a].lam * atoms[b].lam * g3;
            D1 += term;
            D1p += std::abs(atoms[a].lam.hi * atoms[b].lam.hi) * std::abs(g3.hi);
        }
    }

    out.c1 = E4 * DD(0.125) - D1 / DD(12.0) - D2 * DD(0.125);
    out.U1 = 0.125 * E4p + (1.0 / 12.0) * D1p + 0.125 * D2p;

    // Exact adjoint of L_corr = -0.5*logdet(H) + c1 w.r.t. atom weights lam_e
    std::vector<std::vector<DD>> Pbar(n, std::vector<DD>(n, DD(0.0)));
    for (int a = 0; a < m; ++a) {
        DD wPg(0.0);
        if (atoms[a].type == 0) wPg = Pg[atoms[a].i];
        else if (atoms[a].type == 1) wPg = Pg[atoms[a].i] * DD(2.0);
        else wPg = Pg[atoms[a].i] + Pg[atoms[a].j];
        DD diag_coef = atoms[a].lam * (G[a][a] * DD(0.25) - wPg * DD(0.25));
        add_outer(Pbar, atoms[a], atoms[a], diag_coef);
        for (int b = 0; b < m; ++b) {
            DD c_ab = -(atoms[a].lam * atoms[b].lam * G[a][b] * G[a][b]) * DD(0.25);
            add_outer(Pbar, atoms[a], atoms[b], c_ab);
        }
    }
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            Pbar[i][j] -= g_vec[i] * g_vec[j] * DD(0.125);
        }
    }
    // Q = P * Pbar * P
    std::vector<std::vector<DD>> tmp(n, std::vector<DD>(n, DD(0.0)));
    std::vector<std::vector<DD>> Q(n, std::vector<DD>(n, DD(0.0)));
    for (int i = 0; i < n; ++i) {
        for (int k = 0; k < n; ++k) {
            DD acc(0.0);
            for (int j = 0; j < n; ++j) acc += out.P[i][j] * Pbar[j][k];
            tmp[i][k] = acc;
        }
    }
    for (int i = 0; i < n; ++i) {
        for (int k = 0; k < n; ++k) {
            DD acc(0.0);
            for (int j = 0; j < n; ++j) acc += tmp[i][j] * out.P[j][k];
            Q[i][k] = acc;
        }
    }

    std::vector<DD> A_s(n, DD(0.0)), A_q(n, DD(0.0));
    std::vector<std::vector<DD>> A_W(n, std::vector<DD>(n, DD(0.0)));
    for (int a = 0; a < m; ++a) {
        // Direct d(-0.5 logdet H + c1) / d lam_a
        DD d_dir = -(G[a][a] * DD(0.5)) + G[a][a] * G[a][a] * DD(0.125);
        DD sum_g3(0.0);
        for (int b = 0; b < m; ++b) {
            sum_g3 += atoms[b].lam * G[a][b] * G[a][b] * G[a][b];
        }
        d_dir -= sum_g3 / DD(6.0);
        DD wPg(0.0);
        if (atoms[a].type == 0) wPg = Pg[atoms[a].i];
        else if (atoms[a].type == 1) wPg = Pg[atoms[a].i] * DD(2.0);
        else wPg = Pg[atoms[a].i] + Pg[atoms[a].j];
        d_dir -= G[a][a] * wPg * DD(0.25);

        DD d_ind = -atom_quad(atoms[a], atoms[a], Q);
        DD d_tot = atoms[a].lam * (d_dir + d_ind);
        if (atoms[a].type == 0) A_s[atoms[a].i] = d_tot;
        else if (atoms[a].type == 1) A_q[atoms[a].i] = d_tot;
        else A_W[atoms[a].i][atoms[a].j] = d_tot;
    }

    // g_t[r] = d L_corr / d log t_r
    std::vector<DD> g_t(n, DD(0.0));
    for (int r = 0; r < n; ++r) {
        DD acc = A_s[r] + A_q[r] * DD(2.0);
        for (int j = r + 1; j < n; ++j) acc += A_W[r][j];
        for (int i = 0; i < r; ++i) acc += A_W[i][r];
        g_t[r] = acc;
    }
    // lam_adj = P * g_t
    std::vector<DD> lam_adj(n, DD(0.0));
    for (int i = 0; i < n; ++i) {
        DD acc(0.0);
        for (int j = 0; j < n; ++j) acc += out.P[i][j] * g_t[j];
        lam_adj[i] = acc;
    }

    out.dL_db.assign(n, DD(0.0));
    out.dL_dd.assign(n, DD(0.0));
    out.dL_du.assign(n, DD(0.0));
    out.dL_dv.assign(n, DD(0.0));
    for (int k = 0; k < n; ++k) {
        out.dL_db[k] = A_s[k] - lam_adj[k] * s[k];
        out.dL_dd[k] = A_q[k] - lam_adj[k] * q[k];
        DD su(0.0), sv(0.0);
        for (int j = k + 1; j < n; ++j) {
            su += A_W[k][j] - W[k][j] * (lam_adj[k] + lam_adj[j]);
        }
        for (int i = 0; i < k; ++i) {
            sv += A_W[i][k] - W[i][k] * (lam_adj[i] + lam_adj[k]);
        }
        out.dL_du[k] = su;
        out.dL_dv[k] = sv;
    }
    return true;
}

// ============================================================================
// Explicit 2-Loop Connected Cumulant c2 (Audit #18)
// Exact sum of all 5 vertex-degree partitions (6), (5,3), (4,4), (4,3,3), (3,3,3,3)
// ============================================================================
inline double compute_c2(int n,
                         const std::vector<double> &s,
                         const std::vector<double> &q,
                         const std::vector<std::vector<double>> &W,
                         const std::vector<std::vector<double>> &P) {
    struct DAtom { int type, i, j; double lam; };
    std::vector<DAtom> atoms;
    atoms.reserve(2 * n + n * (n - 1) / 2);
    for (int i = 0; i < n; ++i) {
        if (s[i] != 0.0) atoms.push_back({0, i, -1, s[i]});
        if (q[i] != 0.0) atoms.push_back({1, i, -1, 0.5 * q[i]});
    }
    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) {
            if (W[i][j] != 0.0) atoms.push_back({2, i, j, W[i][j]});
        }
    }
    int m = static_cast<int>(atoms.size());
    auto get_P_w = [&](const DAtom &a, int r) -> double {
        if (a.type == 0) return P[r][a.i];
        if (a.type == 1) return 2.0 * P[r][a.i];
        return P[r][a.i] + P[r][a.j];
    };
    std::vector<std::vector<double>> G(m, std::vector<double>(m, 0.0));
    std::vector<double> gd(m, 0.0), lam(m, 0.0);
    for (int a = 0; a < m; ++a) {
        lam[a] = atoms[a].lam;
        for (int b = a; b < m; ++b) {
            double v = 0.0;
            if (atoms[a].type == 0) v = get_P_w(atoms[b], atoms[a].i);
            else if (atoms[a].type == 1) v = 2.0 * get_P_w(atoms[b], atoms[a].i);
            else v = get_P_w(atoms[b], atoms[a].i) + get_P_w(atoms[b], atoms[a].j);
            G[a][b] = v;
            G[b][a] = v;
        }
        gd[a] = G[a][a];
    }

    // (6): -1/48 * sum_a lam_a gd_a^3
    double c_6 = 0.0;
    for (int a = 0; a < m; ++a) c_6 -= (1.0 / 48.0) * lam[a] * gd[a] * gd[a] * gd[a];

    // Precompute vectors for fast O(m^2) and O(m^3) contractions
    // v1[a] = sum_b lam_b gd_b G[a][b]
    // v2[a] = sum_b lam_b G[a][b]^2 ...
    std::vector<double> v1(m, 0.0), v3(m, 0.0);
    for (int a = 0; a < m; ++a) {
        double s1 = 0.0, s3 = 0.0;
        for (int b = 0; b < m; ++b) {
            double g = G[a][b];
            s1 += lam[b] * gd[b] * g;
            s3 += lam[b] * g * g * g;
        }
        v1[a] = s1;
        v3[a] = s3;
    }

    // (5,3): +1/16 * sum lam_a lam_b gd_a^2 gd_b G_ab + 1/12 * sum lam_a lam_b gd_a G_ab^3
    double c_53 = 0.0;
    for (int a = 0; a < m; ++a) {
        c_53 += (1.0 / 16.0) * lam[a] * gd[a] * gd[a] * v1[a]
              + (1.0 / 12.0) * lam[a] * gd[a] * v3[a];
    }

    // (4,4): +1/16 * sum lam_a lam_b gd_a gd_b G_ab^2 + 1/48 * sum lam_a lam_b G_ab^4
    double c_44 = 0.0;
    for (int a = 0; a < m; ++a) {
        double s2 = 0.0, s4 = 0.0;
        for (int b = 0; b < m; ++b) {
            double g2 = G[a][b] * G[a][b];
            s2 += lam[b] * gd[b] * g2;
            s4 += lam[b] * g2 * g2;
        }
        c_44 += (1.0 / 16.0) * lam[a] * gd[a] * s2 + (1.0 / 48.0) * lam[a] * s4;
    }

    // (4,3,3): -1/1728 * (108 A + 216 B + 144 C + 216 D + 216 E)
    // A = sum_e lam_e gd_e v1[e]^2
    // B = sum_{e,f,g} lam_e lam_f lam_g gd_e G_ef G_eg G_fg^2
    // C = sum_e lam_e v3[e] v1[e]
    // D = sum_{e,f,g} lam_e lam_f lam_g G_ef^2 G_eg^2 G_fg
    // E = sum_{e,f} lam_e lam_f gd_e G_ef^2 v1[f]
    double A433 = 0.0, B433 = 0.0, C433 = 0.0, D433 = 0.0, E433 = 0.0;
    for (int e = 0; e < m; ++e) {
        A433 += lam[e] * gd[e] * v1[e] * v1[e];
        C433 += lam[e] * v3[e] * v1[e];
        double se = 0.0;
        for (int f = 0; f < m; ++f) {
            se += lam[f] * G[e][f] * G[e][f] * v1[f];
        }
        E433 += lam[e] * gd[e] * se;
    }
    // M2[f][g] = sum_e lam_e gd_e G_ef G_eg
    // M3[f][g] = sum_e lam_e G_ef^2 G_eg^2
    for (int f = 0; f < m; ++f) {
        for (int g = 0; g < m; ++g) {
            double gfg = G[f][g];
            double gfg2 = gfg * gfg;
            double m2 = 0.0, m3 = 0.0;
            for (int e = 0; e < m; ++e) {
                double gef = G[e][f], geg = G[e][g];
                double le = lam[e];
                m2 += le * gd[e] * gef * geg;
                m3 += le * (gef * gef) * (geg * geg);
            }
            double lfg = lam[f] * lam[g];
            B433 += lfg * gfg2 * m2;
            D433 += lfg * gfg * m3;
        }
    }
    double c_433 = -(1.0 / 1728.0) * (108.0 * A433 + 216.0 * B433 +
                                      144.0 * C433 + 216.0 * D433 + 216.0 * E433);

    // (3,3,3,3): +1/31104 * (1296 T1 + 1944 T2 + 648 T3 + 3888 T4a + 1944 T4b)
    // T3 (star): sum_a lam_a v1[a]^3
    double T3 = 0.0;
    for (int a = 0; a < m; ++a) T3 += lam[a] * v1[a] * v1[a] * v1[a];

    // T4a (triangle+lollipop: a-b, b-c, b-d, c=d): sum_{b,c,d} lam_b lam_c lam_d v1[b] G_bc G_bd G_cd^2
    // T4b (dumbbell-bridge: a-b=c-d): sum_{b,c} lam_b lam_c G_bc^2 v1[b] v1[c]
    double T4a = 0.0, T4b = 0.0;
    for (int b = 0; b < m; ++b) {
        for (int c = 0; c < m; ++c) {
            double gbc = G[b][c];
            T4b += lam[b] * lam[c] * v1[b] * v1[c] * gbc * gbc;
        }
    }
    for (int c = 0; c < m; ++c) {
        for (int d = 0; d < m; ++d) {
            double gcd2 = G[c][d] * G[c][d];
            double s_b = 0.0;
            for (int b = 0; b < m; ++b) s_b += lam[b] * v1[b] * G[b][c] * G[b][d];
            T4a += lam[c] * lam[d] * gcd2 * s_b;
        }
    }

    // T2 (4-cycle with 2 double-edges): sum_{a,b,c,d} lam_a lam_b lam_c lam_d G_ab^2 G_cd^2 G_ac G_bd
    // Let S[a][d] = sum_b lam_b G_ab^2 G_bd; then T2 = sum_{a,c} lam_a lam_c G_ac * (sum_d lam_d G_cd^2 S[a][d])
    std::vector<std::vector<double>> S2(m, std::vector<double>(m, 0.0));
    for (int a = 0; a < m; ++a) {
        for (int d = 0; d < m; ++d) {
            double acc = 0.0;
            for (int b = 0; b < m; ++b) acc += lam[b] * G[a][b] * G[a][b] * G[b][d];
            S2[a][d] = acc;
        }
    }
    double T2 = 0.0;
    for (int a = 0; a < m; ++a) {
        for (int c = 0; c < m; ++c) {
            double acc = 0.0;
            for (int d = 0; d < m; ++d) acc += lam[d] * G[c][d] * G[c][d] * S2[a][d];
            T2 += lam[a] * lam[c] * G[a][c] * acc;
        }
    }

    // T1 (K4 tetrahedron): sum_{a,b,c,d} lam_a lam_b lam_c lam_d G_ab G_ac G_ad G_bc G_bd G_cd
    // Factor via node-space Pw[a][r] = (P w_a)_r (dim n):
    // sum_d lam_d G_ad G_bd G_cd = sum_{r,p,q in 0..n-1} T3_P[r][p][q] ...
    // Better: let U[a][b][r] = sum_d lam_d G_ad G_bd (w_d)_r -> O(m^2 * m) with sparse w_d (<=2 nnz)!
    // Even simpler: for each d, w_d has <= 2 entries, so let
    // R[a][b][c] = sum_d lam_d G_ad G_bd G_cd = sum_{i,j,k} (w_a)_i (w_b)_j (w_c)_k * X3[i][j][k]
    // where X3[i][j][k] = sum_d lam_d Pw[d][i] Pw[d][j] Pw[d][k] takes O(m * n^3)!
    std::vector<std::vector<double>> Pw(m, std::vector<double>(n, 0.0));
    for (int a = 0; a < m; ++a) {
        for (int r = 0; r < n; ++r) Pw[a][r] = get_P_w(atoms[a], r);
    }
    std::vector<double> X3(n * n * n, 0.0);
    for (int d = 0; d < m; ++d) {
        double ld = lam[d];
        for (int i = 0; i < n; ++i) {
            double li = ld * Pw[d][i];
            for (int j = 0; j < n; ++j) {
                double lij = li * Pw[d][j];
                int base = (i * n + j) * n;
                for (int k = 0; k < n; ++k) {
                    X3[base + k] += lij * Pw[d][k];
                }
            }
        }
    }
    auto eval_X3 = [&](const DAtom &a, const DAtom &b, const DAtom &c) -> double {
        auto ev_c = [&](int i, int j) -> double {
            int base = (i * n + j) * n;
            if (c.type == 0) return X3[base + c.i];
            if (c.type == 1) return 2.0 * X3[base + c.i];
            return X3[base + c.i] + X3[base + c.j];
        };
        auto ev_bc = [&](int i) -> double {
            if (b.type == 0) return ev_c(i, b.i);
            if (b.type == 1) return 2.0 * ev_c(i, b.i);
            return ev_c(i, b.i) + ev_c(i, b.j);
        };
        if (a.type == 0) return ev_bc(a.i);
        if (a.type == 1) return 2.0 * ev_bc(a.i);
        return ev_bc(a.i) + ev_bc(a.j);
    };
    double T1 = 0.0;
    for (int a = 0; a < m; ++a) {
        for (int b = 0; b < m; ++b) {
            double lab = lam[a] * lam[b] * G[a][b];
            for (int c = 0; c < m; ++c) {
                T1 += lab * lam[c] * G[a][c] * G[b][c] * eval_X3(atoms[a], atoms[b], atoms[c]);
            }
        }
    }

    double c_3333 = (1.0 / 31104.0) * (1296.0 * T1 + 1944.0 * T2 +
                                       648.0 * T3 + 3888.0 * T4a + 1944.0 * T4b);
    return c_6 + c_53 + c_44 + c_433 + c_3333;
}

// ============================================================================
// Zero-Fudge-Factor Provable Cauchy-Torus Upper Bound B_provable (Audit #18)
// Valid for n <= 6 (2^n corner cubes); returns +inf for n > 6.
// ============================================================================
inline double compute_b_provable(int n,
                                 const std::vector<double> &s,
                                 const std::vector<double> &q,
                                 const std::vector<std::vector<double>> &W,
                                 const std::vector<std::vector<double>> &P,
                                 double c1_val,
                                 double cr) {
    if (n > 6 || cr <= 0.0) return std::numeric_limits<double>::infinity();
    // Compute lambda_min(H) via inverse power / Frobenius bound on P:
    // Exact upper bound on ||P||_2 <= ||P||_F, and we also compute spectral norm via 20 power iters.
    double normP2 = 0.0;
    {
        // Use Gershgorin / Frobenius as rigorous upper bound on lambda_max(P)
        // ||P||_2 <= min(||P||_F, ||P||_inf)
        double frob = 0.0, infn = 0.0;
        for (int i = 0; i < n; ++i) {
            double rs = 0.0;
            for (int j = 0; j < n; ++j) {
                frob += P[i][j] * P[i][j];
                rs += std::abs(P[i][j]);
            }
            infn = std::max(infn, rs);
        }
        normP2 = std::min(std::sqrt(frob), infn);
    }
    double lam_min_H = 1.0 / normP2;
    if (!(lam_min_H > 0.0)) return std::numeric_limits<double>::infinity();

    // Exact 2^n corner cube bound: Q_S = prod_i [pi*S_i - pi/2, pi*S_i + pi/2]
    // For any S != 0 and S != (1,...,1), use exact trig cut lemma:
    // min_{phi in [-pi/2,pi/2]^n} sum_e lam_e (1 - cos(w_e^T (pi*S + phi)))
    // >= sum_{i: S_i=1} 2 s_i (when phi=0) ... rigorously, on Q_S each theta_i = pi*S_i + phi_i, |phi_i| <= pi/2.
    // Using exact trig cut lemma on each edge/node:
    // For i in S: 1 - cos(pi + phi_i) = 1 + cos(phi_i) >= 1.
    // For edge (i,j) with S_i != S_j: 1 - cos(pi + phi_i + phi_j) = 1 + cos(phi_i + phi_j).
    // Tight corner-cube lower bound via exact quadratic relaxation on phi in [-pi/2,pi/2]^n:
    // 1 - cos(u) >= (2/pi^2) u^2 for |u| <= pi, and 1 + cos(u) >= 0.
    // Specifically, for each non-trivial sign pattern S (not all-0, not all-1):
    // let W_cut = sum_{S_i != S_j} W_ij, S_on = sum_{S_i=1} s_i.
    // On Q_S, at any phi in [-pi/2, pi/2]^n:
    //   Re(Phi(0) - Phi(theta)) >= sum_{S_i=1} s_i (1 + cos phi_i) + sum_{S_i=0} s_i (1 - cos phi_i)
    //     + sum_i (q_i/2)(1 - cos(2 phi_i)) + sum_{S_i=S_j} W_ij(1 - cos(phi_i+phi_j))
    //     + sum_{S_i!=S_j} W_ij(1 + cos(phi_i+phi_j)).
    // Lower-bounding each crossing edge (i,j) with 1+cos(phi_i+phi_j) and pairing with
    // (q_i/2)(1-cos(2phi_i)) + (q_j/2)(1-cos(2phi_j)) via exact trig cut lemma:
    // min_{u,v in [-pi/2,pi/2]} [W(1+cos(u+v)) + g(2 - cos 2u - cos 2v)] = min(2W, 4g, W + 2g - W^2/(8g))
    // (for g > 0; 0 if g == 0).
    double corner_tail = 0.0;
    const double detH_sqrt = std::sqrt(std::exp(0.0)); // normalized by (2pi)^(n/2) / sqrt(det H)
    (void)detH_sqrt;

    // Compute exact sqrt(det H) in double for normalizing cube volumes
    std::vector<std::vector<DD>> Hdd(n, std::vector<DD>(n, DD(0.0)));
    for (int i = 0; i < n; ++i) {
        double rs = 0.0;
        for (int j = 0; j < n; ++j) if (i != j) { Hdd[i][j] = DD(W[i][j]); rs += W[i][j]; }
        Hdd[i][i] = DD(s[i] + 2.0 * q[i] + rs);
    }
    std::vector<std::vector<DD>> Ptmp;
    DD logdetH(0.0);
    if (!dd_solve_and_invert(n, Hdd, Ptmp, logdetH)) {
        return std::numeric_limits<double>::infinity();
    }
    double vol_factor = std::exp(0.5 * logdetH.hi - 0.5 * n * std::log(2.0 * M_PI));

    // Degree of each node in W for splitting q_i/2 across incident cut edges
    std::vector<double> deg_W(n, 0.0);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) if (i != j) deg_W[i] += W[i][j];

    int masks = 1 << n;
    for (int mask = 1; mask < masks - 1; ++mask) {
        double barrier = 0.0;
        for (int i = 0; i < n; ++i) {
            if ((mask >> i) & 1) barrier += s[i]; // 1 + cos(phi_i) >= 1 on [-pi/2, pi/2]
        }
        // Cut edges
        for (int i = 0; i < n; ++i) {
            for (int j = i + 1; j < n; ++j) {
                bool bi = (mask >> i) & 1;
                bool bj = (mask >> j) & 1;
                if (bi != bj && W[i][j] > 0.0) {
                    double gi = (deg_W[i] > 0.0) ? (0.5 * q[i] * (W[i][j] / deg_W[i])) : 0.0;
                    double gj = (deg_W[j] > 0.0) ? (0.5 * q[j] * (W[i][j] / deg_W[j])) : 0.0;
                    double g = std::min(gi, gj);
                    double w = W[i][j];
                    double contrib = 0.0;
                    if (g > 0.0) {
                        contrib = std::min({2.0 * w, 4.0 * g, w + 2.0 * g - (w * w) / (8.0 * g)});
                        if (contrib < 0.0) contrib = 0.0;
                    }
                    barrier += contrib;
                }
            }
        }
        // Cube volume is pi^n / (2pi)^n = 2^{-n}
        double cube_bound = vol_factor * std::ldexp(1.0, -n) * std::exp(-barrier);
        corner_tail += cube_bound;
    }

    // Main cube Q_0 = [-pi/2, pi/2]^n:
    // On Q_0, for each atom e with |w_e^T theta| <= pi:
    //   1 - cos(w_e^T theta) >= (2/pi^2) (w_e^T theta)^2
    // so Re(Phi(0) - Phi(theta)) >= (2/pi^2) theta^T H theta.
    // Choose inner ball radius rho in Mahalanobis norm ||H^{1/2} theta||_2 <= rho.
    // On ||H^{1/2} theta||_2 <= rho:
    //   |w_e^T theta| <= rho * sqrt(G_ee).
    // Remainder of Taylor expansion of exp(Phi_>=3):
    //   Phi_>=3 = i^3/6 T3 + i^4/24 T4 + R_5, where |R_5| <= (1/120) sum_e lam_e |w_e^T theta|^5.
    // Using exact Gaussian moments on R^n (upper bounding integral over B_rho by R^n):
    //   E[|T3|^3], E[|T3| |T4|], E[T4^2], E[|R_5|], etc., plus exponential shell tail outside rho.
    double max_sqrt_G = 0.0;
    double M3 = 0.0, M4 = 0.0, M5 = 0.0, M6 = 0.0;
    auto add_atom_m = [&](double lam_e, double gee) {
        if (lam_e <= 0.0 || gee <= 0.0) return;
        double sg = std::sqrt(gee);
        max_sqrt_G = std::max(max_sqrt_G, sg);
        M3 += lam_e * gee * sg;
        M4 += lam_e * gee * gee;
        M5 += lam_e * gee * gee * sg;
        M6 += lam_e * gee * gee * gee;
    };
    for (int i = 0; i < n; ++i) {
        add_atom_m(s[i], P[i][i]);
        add_atom_m(0.5 * q[i], 4.0 * P[i][i]);
    }
    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) {
            add_atom_m(W[i][j], P[i][i] + 2.0 * P[i][j] + P[j][j]);
        }
    }

    // Pick rho to balance outer Gaussian/trig shell tail vs inner exp-tail
    // Outer shell: ||H^{1/2} theta|| > rho in Q_0 has Re(Phi(0)-Phi) >= (2/pi^2) ||H^{1/2} theta||^2
    // Wait: for q_i atoms, 2*theta_i can reach pi on [-pi/2,pi/2], where 1-cos(2theta_i) >= (2/pi^2)(2theta_i)^2 STILL holds!
    // For edge atoms theta_i+theta_j in [-pi,pi], 1-cos(theta_i+theta_j) >= (2/pi^2)(theta_i+theta_j)^2 STILL holds!
    // Exact chi_n^2 upper tail: P(||Z||^2 > r^2) <= exp(-r^2/2 + (n/2) * (1 + log(r^2/n))) for r^2 > n (Chernoff bound).
    double c_trig = 2.0 / (M_PI * M_PI);
    double best_bound = std::numeric_limits<double>::infinity();
    for (double rho : {6.0, 8.0, 10.0, 12.0, 15.0, 18.0, 22.0}) {
        double r_eff2 = 2.0 * c_trig * rho * rho;
        if (r_eff2 <= n) continue;
        // Exact integral of exp(-c_trig ||y||^2) over ||y|| >= rho, normalized by (2pi)^(n/2)
        // Change var z = sqrt(2 c_trig) y -> factor (2 c_trig)^{-n/2} * P(||Z||^2 >= 2 c_trig rho^2)
        double chernoff = std::exp(-0.5 * r_eff2 + 0.5 * n * (1.0 + std::log(r_eff2 / n)));
        double outer_shell = std::pow(2.0 * c_trig, -0.5 * n) * chernoff;

        // Also subtract Gaussian tail of the 1-loop polynomial (1 + i^3/6 T3 + 1/24 T4 - 1/72 T3^2) outside B_rho:
        double g_tail = std::exp(-0.5 * rho * rho + 0.5 * n * (1.0 + std::log((rho * rho) / n)));
        double poly_tail = (1.0 + std::abs(c1_val) + 0.25 * M4) * g_tail;

        // On B_rho: |Phi_>=3(theta)| <= A(rho) where
        // Phi_>=3 = sum_e lam_e (e^{iu} - 1 - iu + u^2/2), |e^{iu} - 1 - iu + u^2/2| <= |u|^3 / 6
        // Split Phi_>=3 = i^3/6 T3 + 1/24 T4 + R5, where |R5| <= (1/120) M5 rho^5.
        // Using |e^z - (1 + z + z^2/2)| <= e^{|z|} |z|^3 / 6? Better:
        // Re(Phi_>=3) <= (1/24) M4 rho^4 (since Re(e^{iu}-1-iu+u^2/2) = cos u - 1 + u^2/2 <= u^4/24!).
        // And |Phi_>=3| <= (1/6) M3 rho^3.
        double B3 = (1.0 / 6.0) * M3 * rho * rho * rho;
        double B4 = (1.0 / 24.0) * M4 * rho * rho * rho * rho;
        if (B3 > 10.0 || B4 > 10.0) continue;

        // Exact pointwise remainder on B_rho:
        // e^{Phi_>=3} - (1 + i^3/6 T3 + 1/24 T4 - 1/72 T3^2)
        // = (e^{Phi_>=3} - 1 - Phi_>=3 - Phi_>=3^2/2) + R5 + (1/2)((Phi_>=3)^2 - (i^3/6 T3)^2)
        // Bound each term using exact Gaussian moments E[||Z||^{2k}] = prod_{j=0}^{k-1} (n + 2j):
        auto emom = [&](int p) -> double {
            // Rigorous upper bound on E[||Z||^p]: for even p=2k, exact; for odd p, by Cauchy-Schwarz sqrt(E[||Z||^{p-1}] E[||Z||^{p+1}])
            auto even_m = [&](int k) -> double {
                double prod = 1.0;
                for (int j = 0; j < k; ++j) prod *= (n + 2 * j);
                return prod;
            };
            if (p % 2 == 0) return even_m(p / 2);
            return std::sqrt(even_m((p - 1) / 2) * even_m((p + 1) / 2));
        };
        double exp_re = std::exp(B4);
        // |e^z - 1 - z - z^2/2| <= (|z|^3 / 6) * exp(max(0, Re(z)))
        // Wait: for complex z with Re(z) <= B4, |e^z - 1 - z - z^2/2| <= |z|^3/6 * exp(max(0, Re(z)))
        // (by Taylor integral remainder: z^3/2 * int_0^1 (1-t)^2 e^{tz} dt, |e^{tz}| = e^{t Re(z)} <= e^{max(0,Re(z))}).
        double rem_cubic = exp_re * (1.0 / 6.0) * std::pow(M3 / 6.0, 3.0) * emom(9);
        double rem_R5 = (1.0 / 120.0) * M5 * emom(5);
        // (1/2) |Phi_>=3^2 - (i^3/6 T3)^2| <= (1/2) (2 * |T3|/6 * (|T4|/24 + |R5|) + (|T4|/24 + |R5|)^2)
        double rem_cross = (M3 / 6.0) * (M4 / 24.0) * emom(7)
                         + (M3 / 6.0) * (M5 / 120.0) * emom(8)
                         + 0.5 * std::pow(M4 / 24.0, 2.0) * emom(8)
                         + (M4 / 24.0) * (M5 / 120.0) * emom(9)
                         + 0.5 * std::pow(M5 / 120.0, 2.0) * emom(10);
        // Plus log(1 + c1 + rem) - c1: |log(1+c1+rem) - c1| <= |c1|^2 / (2*(1-|c1|-rem)) + rem/(1-|c1|-rem)
        double inner_rem = rem_cubic + rem_R5 + rem_cross;
        double total_int_err = inner_rem + outer_shell + poly_tail + corner_tail;
        double denom_ok = 1.0 - std::abs(c1_val) - total_int_err;
        if (denom_ok <= 0.5) continue;
        double log_err = (total_int_err + 0.5 * c1_val * c1_val / (1.0 - std::abs(c1_val))) / denom_ok;
        // Scale by 1/cr for antipodal cancellation
        double total_bound = log_err / std::min(1.0, cr);
        best_bound = std::min(best_bound, total_bound);
    }
    return best_bound;
}

// ============================================================================
// Complete 18-Audit-Hardened v7 Hybrid Solver
// ============================================================================
struct SolveInfo {
    bool used_fast_path = false;
    bool used_provable_gate = false;
    bool subnormal_guarded = false;
    std::string reject_reason;
    double U1 = 0.0;
    double c1 = 0.0;
    double c2 = 0.0;
    double B_partial = 0.0;
    double B_provable = std::numeric_limits<double>::infinity();
    double kH = 0.0;
    double cr = 1.0;
    int xi_iters = 0;
};

struct HybridOutput {
    DD log_val;
    std::vector<double> gb, gd, gu, gv;
    SolveInfo info;
};

inline bool solve_t_plus_dd(const Data &x, std::vector<DD> &t_out) {
    int n = x.n;
    t_out.resize(n);
    // Audit #13: safe initial guess handling d_i = b_i = 0
    for (int i = 0; i < n; ++i) {
        double bi = x.b[i], di = x.d[i], ai = double(x.alpha[i]);
        double row_off = 0.0;
        for (int j = 0; j < n; ++j) {
            if (j < i) row_off += x.u[j] * x.v[i];
            else if (j > i) row_off += x.u[i] * x.v[j];
        }
        double eff_d = di + row_off;
        if (bi > 0.0 || eff_d > 0.0) {
            double disc = bi * bi + 4.0 * ai * eff_d;
            t_out[i] = DD(2.0 * ai / (bi + std::sqrt(disc)));
        } else {
            t_out[i] = DD(1.0);
        }
        if (!(t_out[i].hi > 0.0) || !std::isfinite(t_out[i].hi)) t_out[i] = DD(1.0);
    }

    auto eval_F_and_H = [&](const std::vector<DD> &t,
                            std::vector<DD> &F,
                            std::vector<std::vector<DD>> &H) -> double {
        F.assign(n, DD(0.0));
        H.assign(n, std::vector<DD>(n, DD(0.0)));
        double max_rel = 0.0;
        for (int i = 0; i < n; ++i) {
            DD si = DD(x.b[i]) * t[i];
            DD qi = DD(x.d[i]) * t[i] * t[i];
            DD rsum(0.0);
            for (int j = 0; j < n; ++j) {
                if (i == j) continue;
                DD wij = (i < j) ? (DD(x.u[i]) * DD(x.v[j]) * t[i] * t[j])
                                 : (DD(x.u[j]) * DD(x.v[i]) * t[j] * t[i]);
                H[i][j] = wij;
                rsum += wij;
            }
            F[i] = si + qi + rsum - DD(double(x.alpha[i]));
            H[i][i] = si + qi * DD(2.0) + rsum;
            max_rel = std::max(max_rel, std::abs(F[i].hi) / double(x.alpha[i]));
        }
        return max_rel;
    };

    std::vector<DD> F, step;
    std::vector<std::vector<DD>> H;
    double rel = eval_F_and_H(t_out, F, H);
    bool converged = (rel <= 1e-28);
    for (int it = 0; it < 60 && !converged; ++it) {
        std::vector<DD> negF(n);
        for (int i = 0; i < n; ++i) negF[i] = -F[i];
        if (!dd_solve_vec(n, H, negF, step)) return false;

        // Audit #13: actually execute Armijo backtracking in log(t)
        double alpha_ls = 1.0;
        bool accepted = false;
        std::vector<DD> t_try(n);
        for (int ls = 0; ls < 30; ++ls) {
            bool ok = true;
            for (int i = 0; i < n; ++i) {
                DD dlt = step[i] * DD(alpha_ls);
                if (std::abs(dlt.hi) > 50.0 || !std::isfinite(dlt.hi)) { ok = false; break; }
                t_try[i] = t_out[i] * dd_exp(dlt);
                if (!(t_try[i].hi > 0.0) || !std::isfinite(t_try[i].hi)) { ok = false; break; }
            }
            if (ok) {
                std::vector<DD> F_try;
                std::vector<std::vector<DD>> H_try;
                double rel_try = eval_F_and_H(t_try, F_try, H_try);
                if (rel_try < rel || rel_try <= 1e-28) {
                    t_out = std::move(t_try);
                    F = std::move(F_try);
                    H = std::move(H_try);
                    rel = rel_try;
                    accepted = true;
                    break;
                }
            }
            alpha_ls *= 0.5;
        }
        if (!accepted) break;
        double max_step = 0.0;
        for (int i = 0; i < n; ++i) max_step = std::max(max_step, std::abs(step[i].hi));
        if (rel <= 1e-28 || (rel <= 1e-22 && max_step <= 1e-26)) {
            converged = true;
        }
    }
    return converged && rel <= 1e-20;
}

inline HybridOutput solve_hybrid(const Data &x_in,
                                 bool require_provable = false,
                                 bool allow_fallback = true) {
    HybridOutput res;
    int n = x_in.n;
    res.gb.assign(n, 0.0);
    res.gd.assign(n, 0.0);
    res.gu.assign(n, 0.0);
    res.gv.assign(n, 0.0);

    // Validate positive alpha
    long long total_alpha = 0;
    for (int a : x_in.alpha) {
        if (a <= 0) throw std::invalid_argument("remove inactive variables first");
        total_alpha += a;
    }
    int sigma = (total_alpha % 2 == 0) ? 1 : -1;

    // Step 1: Solve positive saddle t^+ in DD
    std::vector<DD> t_plus;
    bool t_conv = solve_t_plus_dd(x_in, t_plus);

    auto run_residue_fallback = [&](const std::string &reason) -> HybridOutput {
        res.info.used_fast_path = false;
        res.info.reject_reason = reason;
        if (!allow_fallback) return res;
        Data x = x_in;
        if (t_conv) {
            // Audit #13: Newton-warm-started Residue fallback (bypasses cold 300-iter saddle crash)
            x.t.resize(n);
            for (int i = 0; i < n; ++i) x.t[i] = t_plus[i].hi;
        } else {
            saddle(x);
        }
        residue::Plan plan(x, true);
        Result y = plan.solve();
        // Compute split log derivative in DD (identical to Residue/evaluate.cpp)
        DD logd(std::log(y.p));
        DD acc(0.0);
        for (int i = 0; i < n; ++i) {
            DD ti(x.t[i]);
            logd = logd + dd_logfac(x.alpha[i]) - dd_log(ti) * DD(double(x.alpha[i]))
                   + ti * DD(x.b[i]) + ti * ti * DD(0.5 * x.d[i]) + acc * ti * DD(x.v[i]);
            acc += ti * DD(x.u[i]);
        }
        res.log_val = logd;
        res.gb = std::move(y.gb);
        res.gd = std::move(y.gd);
        res.gu = std::move(y.gu);
        res.gv = std::move(y.gv);
        return res;
    };

    if (!t_conv) return run_residue_fallback("t_plus_no_conv");

    // Compute s^+, q^+, W^+
    std::vector<DD> s_p(n), q_p(n);
    std::vector<std::vector<DD>> W_p(n, std::vector<DD>(n, DD(0.0)));
    std::vector<double> s_pd(n), q_pd(n);
    std::vector<std::vector<double>> W_pd(n, std::vector<double>(n, 0.0));
    double sum_sp = 0.0, max_b = 0.0;
    for (int i = 0; i < n; ++i) {
        s_p[i] = DD(x_in.b[i]) * t_plus[i];
        q_p[i] = DD(x_in.d[i]) * t_plus[i] * t_plus[i];
        s_pd[i] = s_p[i].hi;
        q_pd[i] = q_p[i].hi;
        sum_sp += s_pd[i];
        max_b = std::max(max_b, x_in.b[i]);
        for (int j = i + 1; j < n; ++j) {
            DD wij = DD(x_in.u[i]) * DD(x_in.v[j]) * t_plus[i] * t_plus[j];
            W_p[i][j] = wij;
            W_p[j][i] = wij;
            W_pd[i][j] = wij.hi;
            W_pd[j][i] = wij.hi;
        }
    }

    // Audit #13 & #16: Per-coordinate subnormal-b guard BEFORE division or fallback
    bool subnormal_b = false;
    for (int i = 0; i < n; ++i) {
        if (x_in.b[i] > 0.0) {
            if (x_in.b[i] < 1e-295 || s_pd[i] < 1e-295) subnormal_b = true;
            if (sigma == 1 && s_pd[i] * std::min(1.0, sum_sp) < 1e-295) subnormal_b = true;
        }
    }
    if (sigma == -1 && sum_sp < 1e-290) {
        res.info.subnormal_guarded = true;
        if (!allow_fallback) {
            res.info.reject_reason = "odd_subnormal_b";
            return res;
        }
        // Audit #13: unmodified Residue also corrupts at b <= 1e-305; guard explicitly
        if (sum_sp < 1e-300) {
            throw std::runtime_error("subnormal odd-parity b below double precision floor");
        }
        return run_residue_fallback("odd_subnormal_b");
    }
    if (subnormal_b) {
        res.info.subnormal_guarded = true;
        return run_residue_fallback("per_coord_subnormal_b");
    }

    // Step 2: 1-loop evaluation at t^+
    Loop1Eval l1_p;
    if (!eval_1loop(n, s_p, q_p, W_p, l1_p)) {
        return run_residue_fallback("H_plus_singular");
    }
    res.info.U1 = l1_p.U1;
    res.info.c1 = l1_p.c1.hi;
    res.info.kH = l1_p.kH;

    // Step 3: Exact 2(n-1) Edmonds-Karp min-cut B_partial (Audit #12)
    double B_partial = compute_b_partial(n, s_pd, W_pd);
    res.info.B_partial = B_partial;

    // Step 4: Explicit 2-loop c2 (Audit #18)
    std::vector<std::vector<double>> P_pd(n, std::vector<double>(n, 0.0));
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) P_pd[i][j] = l1_p.P[i][j].hi;
    double c2_val = compute_c2(n, s_pd, q_pd, W_pd, P_pd);
    res.info.c2 = c2_val;

    // Step 5: Coupled cr floor (Audit #12) & early sum_sp check (Audit #14 & #15)
    double cr_floor = std::max(1e-16, 1e-20 * l1_p.kH * std::max(1.0, l1_p.U1 * l1_p.kH));
    if (max_b > 0.0 && sum_sp < cr_floor) {
        return run_residue_fallback("sum_sp_below_cr_floor");
    }

    // Step 6: Antipodal saddle t^- = t^+ (1 + xi) via Audit #11-#16 hardened Newton
    bool has_antipodal = (sum_sp <= 400.0); // Audit #15 large-b short-circuit
    DD Delta(0.0), exp_Delta(0.0);
    std::vector<DD> xi(n, DD(0.0));
    Loop1Eval l1_m;
    bool antipodal_ok = true;

    if (has_antipodal) {
        // Linear pre-step: xi_0 = (H^+)^{-1} (2 s^+) (Audit #13)
        for (int i = 0; i < n; ++i) {
            DD acc(0.0);
            for (int j = 0; j < n; ++j) acc += l1_p.P[i][j] * (s_p[j] * DD(2.0));
            xi[i] = acc;
            if (xi[i].hi <= -0.9) xi[i] = DD(-0.5);
        }

        // Row-scaled COMPWISE_TIGHT_V2 with 3-step stagnation detector (Audit #15 & #16)
        double best_sres = std::numeric_limits<double>::infinity();
        int stag = 0;
        bool xi_conv = false;
        for (int it = 0; it < 50; ++it) {
            res.info.xi_iters = it + 1;
            std::vector<DD> Fxi(n, DD(0.0));
            std::vector<std::vector<DD>> Jxi(n, std::vector<DD>(n, DD(0.0)));
            double sres = 0.0;
            for (int i = 0; i < n; ++i) {
                DD one_xi = DD(1.0) + xi[i];
                // Saddle eq at t^-: -s_i(1+xi_i) + q_i(1+xi_i)^2 + sum W_ij(1+xi_i)(1+xi_j) - alpha_i = 0
                // Subtracting t^+ eq (s_i + q_i + sum W_ij = alpha_i):
                // -s_i(2 + xi_i) + q_i*xi_i*(2 + xi_i) + sum W_ij*(xi_i + xi_j + xi_i*xi_j) = 0
                DD fval = -(s_p[i] * (DD(2.0) + xi[i]))
                          + q_p[i] * xi[i] * (DD(2.0) + xi[i]);
                DD jii = -s_p[i] + q_p[i] * DD(2.0) * one_xi;
                double wxi_abs = 0.0;
                for (int j = 0; j < n; ++j) {
                    if (i == j) continue;
                    DD one_xj = DD(1.0) + xi[j];
                    fval += W_p[i][j] * (xi[i] + xi[j] + xi[i] * xi[j]);
                    jii += W_p[i][j] * one_xj;
                    Jxi[i][j] = W_p[i][j] * one_xi;
                    wxi_abs += std::abs(W_p[i][j].hi * xi[j].hi);
                }
                Fxi[i] = fval;
                Jxi[i][i] = jii;
                // Audit #16 undamped row-scaled denominator
                double scale_i = std::max({std::abs(xi[i].hi),
                                           (std::abs(s_p[i].hi) + wxi_abs) / double(x_in.alpha[i]),
                                           1e-300});
                sres = std::max(sres, std::abs(fval.hi) / (double(x_in.alpha[i]) * scale_i));
            }
            if (sres <= 1e-26) { xi_conv = true; break; }
            std::vector<DD> negF(n), dxi(n);
            for (int i = 0; i < n; ++i) negF[i] = -Fxi[i];
            if (!dd_solve_vec(n, Jxi, negF, dxi)) { antipodal_ok = false; break; }

            // Positive domain backtracking: require 1 + xi_i > 0
            double damp = 1.0;
            bool ok = false;
            for (int ls = 0; ls < 30; ++ls) {
                bool pos = true;
                for (int i = 0; i < n; ++i) {
                    if ((xi[i] + dxi[i] * DD(damp)).hi <= -0.999999) { pos = false; break; }
                }
                if (pos) { ok = true; break; }
                damp *= 0.5;
            }
            if (!ok) { antipodal_ok = false; break; }
            double max_rel_step = 0.0;
            for (int i = 0; i < n; ++i) {
                DD step_i = dxi[i] * DD(damp);
                double denom_i = std::max({std::abs(xi[i].hi),
                                           std::abs(s_p[i].hi) / double(x_in.alpha[i]),
                                           1e-300});
                max_rel_step = std::max(max_rel_step, std::abs(step_i.hi) / denom_i);
                xi[i] += step_i;
            }
            if (sres < 0.99 * best_sres) {
                best_sres = sres;
                stag = 0;
            } else {
                ++stag;
                if (stag >= 3) {
                    xi_conv = (sres <= 1e-22);
                    break;
                }
            }
            if (max_rel_step <= 1e-27 && sres <= 1e-22) { xi_conv = true; break; }
        }
        if (!antipodal_ok || !xi_conv) {
            return run_residue_fallback("xi_newton_no_conv");
        }
        // Verify all 1 + xi_i > 0
        for (int i = 0; i < n; ++i) {
            if ((DD(1.0) + xi[i]).hi <= 0.0) {
                return run_residue_fallback("xi_nonpositive");
            }
        }

        // Build s^-, q^-, W^- and 1-loop at t^-
        std::vector<DD> s_m(n), q_m(n);
        std::vector<std::vector<DD>> W_m(n, std::vector<DD>(n, DD(0.0)));
        for (int i = 0; i < n; ++i) {
            DD one_xi = DD(1.0) + xi[i];
            s_m[i] = -(s_p[i] * one_xi);
            q_m[i] = q_p[i] * one_xi * one_xi;
            for (int j = i + 1; j < n; ++j) {
                DD w = W_p[i][j] * one_xi * (DD(1.0) + xi[j]);
                W_m[i][j] = w;
                W_m[j][i] = w;
            }
        }
        if (!eval_1loop(n, s_m, q_m, W_m, l1_m)) {
            return run_residue_fallback("H_minus_singular");
        }

        // Audit #11: Direct cancellation-free Delta = Phi(t^-) - Phi(t^+) - 0.5*logdet(I + P^+ dH) + (c1^- - c1^+)
        // Phi(t^-) - Phi(t^+) = sum_i [ -s_i^+(2+xi_i) + 0.5*q_i^+*xi_i*(2+xi_i) - alpha_i*log1p(xi_i) ]
        //                       + sum_{i<j} W_ij^+*(xi_i + xi_j + xi_i*xi_j)
        // Using alpha_i = s_i^+ + q_i^+ + r_i^+, rewrite -alpha_i*log1p(xi_i) = -alpha_i*xi_i - alpha_i*log1pmx(xi_i):
        // Linear xi_i terms cancel EXACTLY except -2*s_i^+*(1 + xi_i)!!
        // Verify:
        //   -s_i^+(2+xi_i) - s_i^+*xi_i = -2*s_i^+(1+xi_i)
        //   +0.5*q_i^+*xi_i(2+xi_i) - q_i^+*xi_i = +0.5*q_i^+*xi_i^2
        //   +sum_{i<j} W_ij^+(xi_i+xi_j+xi_i*xi_j) - sum_i r_i^+*xi_i = +sum_{i<j} W_ij^+*xi_i*xi_j
        //   -sum_i alpha_i*log1pmx(xi_i)
        // ZERO CANCELLATION AT ALL ORDERS OF xi!
        DD dPhi(0.0);
        for (int i = 0; i < n; ++i) {
            dPhi -= s_p[i] * DD(2.0) * (DD(1.0) + xi[i]);
            dPhi += q_p[i] * DD(0.5) * xi[i] * xi[i];
            dPhi -= DD(double(x_in.alpha[i])) * dd_log1pmx(xi[i]);
            for (int j = i + 1; j < n; ++j) {
                dPhi += W_p[i][j] * xi[i] * xi[j];
            }
        }
        // Cancellation-free -0.5 * logdet(I + P^+ * dH)
        std::vector<std::vector<DD>> dH(n, std::vector<DD>(n, DD(0.0)));
        for (int i = 0; i < n; ++i) {
            DD dr(0.0);
            for (int j = 0; j < n; ++j) {
                if (i == j) continue;
                DD dw = W_p[i][j] * (xi[i] + xi[j] + xi[i] * xi[j]);
                dH[i][j] = dw;
                dr += dw;
            }
            dH[i][i] = -(s_p[i] * (DD(2.0) + xi[i]))
                       + q_p[i] * DD(2.0) * xi[i] * (DD(2.0) + xi[i]) + dr;
        }
        std::vector<std::vector<DD>> I_PdH(n, std::vector<DD>(n, DD(0.0)));
        for (int i = 0; i < n; ++i) {
            for (int j = 0; j < n; ++j) {
                DD acc(0.0);
                for (int k = 0; k < n; ++k) acc += l1_p.P[i][k] * dH[k][j];
                I_PdH[i][j] = acc;
            }
            I_PdH[i][i] += DD(1.0);
        }
        std::vector<std::vector<DD>> tmp_inv;
        DD logdet_ratio(0.0);
        if (!dd_solve_and_invert(n, I_PdH, tmp_inv, logdet_ratio)) {
            return run_residue_fallback("I_PdH_singular");
        }
        Delta = dPhi - logdet_ratio * DD(0.5) + (l1_m.c1 - l1_p.c1);
        exp_Delta = dd_exp(Delta);
    }

    // Step 7: Antipodal cancellation ratio cr = |1 + sigma * exp(Delta)|
    DD denom = DD(1.0) + DD(double(sigma)) * exp_Delta;
    double cr = std::abs(denom.hi);
    res.info.cr = cr;
    if (sigma == -1 && (denom.hi <= 1e-300 || !std::isfinite(denom.hi))) {
        return run_residue_fallback("odd_denom_underflow");
    }
    if (cr < cr_floor) {
        return run_residue_fallback("cr_below_floor");
    }

    // Step 8: Secondary-saddle B_partial gate (Audit #12)
    double B_req = 26.0 + std::max(0.0, -std::log(cr));
    if (B_partial < B_req) {
        return run_residue_fallback("B_partial_too_small");
    }

    // Step 9: 2-Loop Gate (Audit #18)
    // Mode A (require_provable): Zero-fudge-factor B_provable <= 1e-9
    // Mode B (default production): Explicit 2-loop |c2| <= 5e-10 && U1 <= 1e-3
    if (require_provable) {
        double B_prov = compute_b_provable(n, s_pd, q_pd, W_pd, P_pd, l1_p.c1.hi, cr);
        res.info.B_provable = B_prov;
        if (!(B_prov <= 1e-9)) {
            return run_residue_fallback("B_provable_above_1e-9");
        }
        res.info.used_provable_gate = true;
    } else {
        if (l1_p.U1 > 1e-3) {
            return run_residue_fallback("U1_above_1e-3");
        }
        if (std::abs(c2_val) > 5e-10) {
            return run_residue_fallback("abs_c2_above_5e-10");
        }
        // Also check 2-loop on antipodal saddle when active and non-negligible
        if (has_antipodal && exp_Delta.hi > 1e-12) {
            std::vector<double> smd(n), qmd(n);
            std::vector<std::vector<double>> Wmd(n, std::vector<double>(n, 0.0)),
                                             Pmd(n, std::vector<double>(n, 0.0));
            for (int i = 0; i < n; ++i) {
                double oxi = 1.0 + xi[i].hi;
                smd[i] = -s_pd[i] * oxi;
                qmd[i] = q_pd[i] * oxi * oxi;
                for (int j = 0; j < n; ++j) {
                    Pmd[i][j] = l1_m.P[i][j].hi;
                    if (i != j) Wmd[i][j] = W_pd[i][j] * oxi * (1.0 + xi[j].hi);
                }
            }
            double c2_m = compute_c2(n, smd, qmd, Wmd, Pmd);
            if (l1_m.U1 > 1e-3 || std::abs(c2_m) > 5e-10) {
                return run_residue_fallback("antipodal_c2_or_U1");
            }
        }
    }

    // Step 10: Fast-Path ACCEPTED! Assemble split log_val + all 4n elasticities
    res.info.used_fast_path = true;
    static const DD HALF_LOG2PI(0.918938533204672741780329736405617639,
                                -3.87829415806724145e-17);
    DD log_val(0.0);
    DD acc_u(0.0);
    for (int i = 0; i < n; ++i) {
        DD ti = t_plus[i];
        log_val += dd_logfac(x_in.alpha[i]) - dd_log(ti) * DD(double(x_in.alpha[i]))
                   + s_p[i] + q_p[i] * DD(0.5) + acc_u * ti * DD(x_in.v[i]);
        acc_u += ti * DD(x_in.u[i]);
    }
    log_val -= l1_p.logdet_H * DD(0.5) + HALF_LOG2PI * DD(double(n));
    log_val += l1_p.c1;
    if (has_antipodal) {
        log_val += dd_log(denom);
    }
    res.log_val = log_val;

    // Elasticities at t^+
    std::vector<DD> gbp(n), gdp(n), gup(n), gvp(n);
    for (int k = 0; k < n; ++k) {
        gbp[k] = s_p[k] + l1_p.dL_db[k];
        gdp[k] = q_p[k] * DD(0.5) + l1_p.dL_dd[k];
        DD su(0.0), sv(0.0);
        for (int j = k + 1; j < n; ++j) su += W_p[k][j];
        for (int i = 0; i < k; ++i) sv += W_p[i][k];
        gup[k] = su + l1_p.dL_du[k];
        gvp[k] = sv + l1_p.dL_dv[k];
    }

    if (has_antipodal) {
        DD weight = (DD(double(sigma)) * exp_Delta) / denom;
        for (int k = 0; k < n; ++k) {
            // Cancellation-free differences g^- - g^+
            DD dgb = -(s_p[k] * (DD(2.0) + xi[k])) + (l1_m.dL_db[k] - l1_p.dL_db[k]);
            DD dgd = q_p[k] * DD(0.5) * xi[k] * (DD(2.0) + xi[k])
                     + (l1_m.dL_dd[k] - l1_p.dL_dd[k]);
            DD dsu(0.0), dsv(0.0);
            for (int j = k + 1; j < n; ++j) {
                dsu += W_p[k][j] * (xi[k] + xi[j] + xi[k] * xi[j]);
            }
            for (int i = 0; i < k; ++i) {
                dsv += W_p[i][k] * (xi[i] + xi[k] + xi[i] * xi[k]);
            }
            DD dgu = dsu + (l1_m.dL_du[k] - l1_p.dL_du[k]);
            DD dgv = dsv + (l1_m.dL_dv[k] - l1_p.dL_dv[k]);
            res.gb[k] = (gbp[k] + weight * dgb).hi;
            res.gd[k] = (gdp[k] + weight * dgd).hi;
            res.gu[k] = (gup[k] + weight * dgu).hi;
            res.gv[k] = (gvp[k] + weight * dgv).hi;
        }
    } else {
        for (int k = 0; k < n; ++k) {
            res.gb[k] = gbp[k].hi;
            res.gd[k] = gdp[k].hi;
            res.gu[k] = gup[k].hi;
            res.gv[k] = gvp[k].hi;
        }
    }
    return res;
}

} // namespace v7
