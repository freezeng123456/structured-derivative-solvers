#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <limits>
#include <vector>

namespace {

inline double logaddexp_safe(double a, double b) {
    const double neg_inf = -std::numeric_limits<double>::infinity();
    if (a == neg_inf) return b;
    if (b == neg_inf) return a;
    if (a < b) std::swap(a, b);
    return a + std::log1p(std::exp(b - a));
}

// Solve dense m x m linear system A x = rhs using Gaussian elimination with partial pivoting.
static bool solve_linear_system(int m, std::vector<double>& A, std::vector<double>& rhs,
                                std::vector<double>& x) {
    x.assign(m, 0.0);
    for (int k = 0; k < m; ++k) {
        int piv_row = k;
        double piv_max = std::abs(A[k * m + k]);
        for (int i = k + 1; i < m; ++i) {
            double v = std::abs(A[i * m + k]);
            if (v > piv_max) {
                piv_max = v;
                piv_row = i;
            }
        }
        if (piv_max < 1e-30) return false;
        if (piv_row != k) {
            for (int j = k; j < m; ++j) {
                std::swap(A[k * m + j], A[piv_row * m + j]);
            }
            std::swap(rhs[k], rhs[piv_row]);
        }
        double piv = A[k * m + k];
        for (int i = k + 1; i < m; ++i) {
            double fac = A[i * m + k] / piv;
            rhs[i] -= fac * rhs[k];
            double* row_i = &A[i * m];
            const double* row_k = &A[k * m];
            for (int j = k + 1; j < m; ++j) {
                row_i[j] -= fac * row_k[j];
            }
        }
    }
    for (int i = m - 1; i >= 0; --i) {
        double s = rhs[i];
        const double* row_i = &A[i * m];
        for (int j = i + 1; j < m; ++j) {
            s -= row_i[j] * x[j];
        }
        x[i] = s / row_i[i];
    }
    return true;
}

static void solve_positive_saddlepoint(int n, const int* alpha, const double* b,
                                       const double* d, const double* u, const double* v,
                                       std::vector<double>& x_full) {
    x_full.assign(n, 0.0);
    std::vector<int> idx;
    idx.reserve(n);
    for (int i = 0; i < n; ++i) {
        if (alpha[i] > 0) idx.push_back(i);
    }
    int m = static_cast<int>(idx.size());
    if (m == 0) return;

    std::vector<double> a_sub(m), b_sub(m), K_sub(m * m, 0.0);
    double max_a = 0.0;
    for (int ii = 0; ii < m; ++ii) {
        int i = idx[ii];
        a_sub[ii] = static_cast<double>(alpha[i]);
        if (a_sub[ii] > max_a) max_a = a_sub[ii];
        b_sub[ii] = b[i];
        K_sub[ii * m + ii] = d[i];
        for (int jj = ii + 1; jj < m; ++jj) {
            int j = idx[jj];
            double kij = u[i] * v[j];
            K_sub[ii * m + jj] = kij;
            K_sub[jj * m + ii] = kij;
        }
    }

    std::vector<double> y(m);
    for (int ii = 0; ii < m; ++ii) {
        double d_ii = std::max(K_sub[ii * m + ii], 0.0);
        double x0 = std::max(a_sub[ii] / (b_sub[ii] + std::sqrt(d_ii * a_sub[ii]) + 1.0), 1e-8);
        y[ii] = std::log(x0);
    }

    auto eval_obj = [&](const std::vector<double>& yv) -> double {
        double val = 0.0;
        std::vector<double> xv(m);
        for (int ii = 0; ii < m; ++ii) xv[ii] = std::exp(yv[ii]);
        for (int ii = 0; ii < m; ++ii) {
            double kx = 0.0;
            const double* row = &K_sub[ii * m];
            for (int jj = 0; jj < m; ++jj) kx += row[jj] * xv[jj];
            val += b_sub[ii] * xv[ii] + 0.5 * xv[ii] * kx - a_sub[ii] * yv[ii];
        }
        return val;
    };

    std::vector<double> x(m), Kx(m), grad(m), H(m * m), step(m), y_new(m);
    for (int iter = 0; iter < 50; ++iter) {
        for (int ii = 0; ii < m; ++ii) x[ii] = std::exp(y[ii]);
        double max_grad = 0.0;
        for (int ii = 0; ii < m; ++ii) {
            double kx = 0.0;
            const double* row = &K_sub[ii * m];
            for (int jj = 0; jj < m; ++jj) kx += row[jj] * x[jj];
            Kx[ii] = kx;
            grad[ii] = x[ii] * (b_sub[ii] + kx) - a_sub[ii];
            max_grad = std::max(max_grad, std::abs(grad[ii]));
        }
        if (max_grad < 1e-12 * (1.0 + max_a)) break;

        for (int ii = 0; ii < m; ++ii) {
            for (int jj = 0; jj < m; ++jj) {
                H[ii * m + jj] = x[ii] * K_sub[ii * m + jj] * x[jj];
            }
            H[ii * m + ii] += x[ii] * (b_sub[ii] + Kx[ii]) + 1e-14;
        }

        std::vector<double> rhs = grad;
        if (!solve_linear_system(m, H, rhs, step)) break;

        double f0 = eval_obj(y);
        double t_step = 1.0;
        bool accepted = false;
        while (t_step > 1e-10) {
            double max_y = -std::numeric_limits<double>::infinity();
            for (int ii = 0; ii < m; ++ii) {
                y_new[ii] = y[ii] - t_step * step[ii];
                if (y_new[ii] > max_y) max_y = y_new[ii];
            }
            if (max_y < 500.0 && eval_obj(y_new) < f0) {
                y = y_new;
                accepted = true;
                break;
            }
            t_step *= 0.5;
        }
        if (!accepted) break;
    }

    for (int ii = 0; ii < m; ++ii) {
        x_full[idx[ii]] = std::exp(y[ii]);
    }
}

}  // namespace

extern "C" {

// ---------------------------------------------------------------------------
// 1. C++ -O3 Log-Space Stabilized Banded + Adaptive Window Residue Solver
// ---------------------------------------------------------------------------
int cpp_residue_positive_rank1(
    int n,
    const int* alpha,
    const double* b,
    const double* d,
    const double* u,
    const double* v,
    double tau,
    int use_window,
    double* out_log_deriv,
    int* out_max_width,
    int* out_full_cap_max
) {
    const double neg_inf = -std::numeric_limits<double>::infinity();
    int S = 0;
    for (int i = 0; i < n; ++i) S += alpha[i];

    // Precompute lgamma(k + 1) for k = 0..S+1
    std::vector<double> lg(S + 2, 0.0);
    for (int k = 1; k <= S + 1; ++k) {
        lg[k] = std::lgamma(static_cast<double>(k + 1));
    }

    std::vector<double> W_hat(n, 0.0);
    if (use_window) {
        std::vector<double> x_hat;
        solve_positive_saddlepoint(n, alpha, b, d, u, v, x_hat);
        for (int i = 0; i < n - 1; ++i) {
            double w = 0.0;
            for (int j = i + 1; j < n; ++j) w += v[j] * x_hat[j];
            W_hat[i] = w;
        }
    }

    std::vector<int> suffix_sum(n, 0);
    for (int i = n - 2; i >= 0; --i) {
        suffix_sum[i] = suffix_sum[i + 1] + alpha[i + 1];
    }

    int k_min = 0, k_max = 0;
    std::vector<double> log_p(1, 0.0);
    double log_scale = 0.0;
    int max_width = 1;
    int full_cap_max = 1;
    int pref_sum = 0;

    std::vector<double> lh, F_scaled, H_scaled, B_scaled, row_shift, log_B, log_p_new;

    for (int i = 0; i < n; ++i) {
        int ai = alpha[i];
        int ap1 = ai + 1;
        pref_sum += ai;
        int cap_k = std::min(pref_sum, suffix_sum[i]);
        if (cap_k + 1 > full_cap_max) full_cap_max = cap_k + 1;

        // 1D log Hermite tilde
        lh.assign(ap1, neg_inf);
        lh[0] = 0.0;
        double lb = (b[i] > 0.0) ? std::log(b[i]) : neg_inf;
        double ld = (d[i] > 0.0) ? std::log(d[i]) : neg_inf;
        if (ai >= 1) lh[1] = lb;
        for (int t = 2; t <= ai; ++t) {
            double t1 = (std::isfinite(lb) && std::isfinite(lh[t - 1])) ? (lb + lh[t - 1]) : neg_inf;
            double t2 = (std::isfinite(ld) && std::isfinite(lh[t - 2])) ? (ld + lh[t - 2]) : neg_inf;
            if (std::isfinite(t1) || std::isfinite(t2)) {
                lh[t] = logaddexp_safe(t1, t2) - std::log(static_cast<double>(t));
            }
        }

        double log_u = (u[i] > 0.0) ? std::log(u[i]) : neg_inf;
        double log_v = (v[i] > 0.0) ? std::log(v[i]) : neg_inf;
        bool has_v = std::isfinite(log_v);
        bool has_u = std::isfinite(log_u);

        int q_min = std::max(0, k_min - ai);
        int q_max = std::min(cap_k, k_max);
        if (q_min > q_max) {
            *out_log_deriv = neg_inf;
            *out_max_width = max_width;
            *out_full_cap_max = full_cap_max;
            return 0;
        }
        int Wq = q_max - q_min + 1;

        // Build row-shifted F_scaled (Wq x ap1)
        row_shift.assign(Wq, neg_inf);
        F_scaled.assign(static_cast<size_t>(Wq) * ap1, 0.0);
        std::vector<double> tmp_row(ap1);

        for (int qi = 0; qi < Wq; ++qi) {
            int q = q_min + qi;
            double rmax = neg_inf;
            if (has_v) {
                int m_lo = std::max(0, k_min - q);
                int m_hi = std::min(ai, k_max - q);
                for (int m = 0; m < ap1; ++m) tmp_row[m] = neg_inf;
                double lg_q = lg[q];
                for (int m = m_lo; m <= m_hi; ++m) {
                    int j = q + m;
                    double lp = log_p[j - k_min];
                    if (std::isfinite(lp)) {
                        double val = lp + (lg[j] - lg_q - lg[m]) + static_cast<double>(m) * log_v;
                        tmp_row[m] = val;
                        if (val > rmax) rmax = val;
                    }
                }
                row_shift[qi] = rmax;
                if (std::isfinite(rmax)) {
                    double* f_row = &F_scaled[static_cast<size_t>(qi) * ap1];
                    for (int m = m_lo; m <= m_hi; ++m) {
                        if (std::isfinite(tmp_row[m])) {
                            f_row[m] = std::exp(tmp_row[m] - rmax);
                        }
                    }
                }
            } else {
                if (q >= k_min && q <= k_max) {
                    double lp = log_p[q - k_min];
                    row_shift[qi] = lp;
                    if (std::isfinite(lp)) {
                        F_scaled[static_cast<size_t>(qi) * ap1] = 1.0;
                    }
                }
            }
        }

        // Upper-triangular Toeplitz H_scaled (ap1 x ap1)
        double shift_H = neg_inf;
        for (int t = 0; t <= ai; ++t) {
            if (lh[t] > shift_H) shift_H = lh[t];
        }
        H_scaled.assign(static_cast<size_t>(ap1) * ap1, 0.0);
        for (int m = 0; m < ap1; ++m) {
            double* h_row = &H_scaled[static_cast<size_t>(m) * ap1];
            for (int s = m; s < ap1; ++s) {
                double v_lh = lh[s - m];
                if (std::isfinite(v_lh)) {
                    h_row[s] = std::exp(v_lh - shift_H);
                }
            }
        }

        // Cache-friendly B_scaled = F_scaled @ H_scaled (Wq x ap1)
        B_scaled.assign(static_cast<size_t>(Wq) * ap1, 0.0);
        for (int qi = 0; qi < Wq; ++qi) {
            if (!std::isfinite(row_shift[qi])) continue;
            const double* f_row = &F_scaled[static_cast<size_t>(qi) * ap1];
            double* b_row = &B_scaled[static_cast<size_t>(qi) * ap1];
            for (int m = 0; m < ap1; ++m) {
                double fm = f_row[m];
                if (fm == 0.0) continue;
                const double* h_row = &H_scaled[static_cast<size_t>(m) * ap1];
                for (int s = m; s < ap1; ++s) {
                    b_row[s] += fm * h_row[s];
                }
            }
        }

        log_B.assign(static_cast<size_t>(Wq) * ap1, neg_inf);
        for (int qi = 0; qi < Wq; ++qi) {
            double rs = row_shift[qi];
            if (!std::isfinite(rs)) continue;
            const double* b_row = &B_scaled[static_cast<size_t>(qi) * ap1];
            double* lb_row = &log_B[static_cast<size_t>(qi) * ap1];
            double base = rs + shift_H;
            for (int s = 0; s < ap1; ++s) {
                if (b_row[s] > 0.0) {
                    lb_row[s] = base + std::log(b_row[s]);
                }
            }
        }

        // Precompute u_term[r] = r * log_u - lgamma(r + 1)
        std::vector<double> u_term(ap1, neg_inf);
        if (has_u) {
            for (int r = 0; r < ap1; ++r) {
                u_term[r] = static_cast<double>(r) * log_u - lg[r];
            }
        } else {
            u_term[0] = 0.0;
        }

        // Stage 2: k = q + r
        int new_k_min = q_min;
        int new_k_max = std::min(cap_k, q_max + ai);
        if (i == n - 1) {
            new_k_min = 0;
            new_k_max = 0;
        }
        int Wk = new_k_max - new_k_min + 1;
        log_p_new.assign(Wk, neg_inf);
        double step_max = neg_inf;

        for (int ki = 0; ki < Wk; ++ki) {
            int k = new_k_min + ki;
            int r_lo = std::max(0, k - q_max);
            int r_hi = std::min(ai, k - q_min);
            if (!has_u) {
                r_lo = std::max(r_lo, 0);
                r_hi = std::min(r_hi, 0);
            }
            double tmax = neg_inf;
            for (int r = r_lo; r <= r_hi; ++r) {
                int qi = (k - r) - q_min;
                double lb_val = log_B[static_cast<size_t>(qi) * ap1 + (ai - r)];
                if (std::isfinite(lb_val)) {
                    double term = lb_val + u_term[r];
                    if (term > tmax) tmax = term;
                }
            }
            if (std::isfinite(tmax)) {
                double sum_exp = 0.0;
                for (int r = r_lo; r <= r_hi; ++r) {
                    int qi = (k - r) - q_min;
                    double lb_val = log_B[static_cast<size_t>(qi) * ap1 + (ai - r)];
                    if (std::isfinite(lb_val)) {
                        sum_exp += std::exp((lb_val + u_term[r]) - tmax);
                    }
                }
                double val = tmax + std::log(sum_exp);
                log_p_new[ki] = val;
                if (val > step_max) step_max = val;
            }
        }

        if (!std::isfinite(step_max)) {
            *out_log_deriv = neg_inf;
            *out_max_width = max_width;
            *out_full_cap_max = full_cap_max;
            return 0;
        }
        log_scale += step_max;
        for (int ki = 0; ki < Wk; ++ki) {
            if (std::isfinite(log_p_new[ki])) log_p_new[ki] -= step_max;
        }

        // Adaptive saddlepoint-tilted Chernoff window truncation
        if (use_window && i < n - 1) {
            if (W_hat[i] > 0.0) {
                double log_W = std::log(W_hat[i]);
                double tilt_max = neg_inf;
                for (int ki = 0; ki < Wk; ++ki) {
                    if (std::isfinite(log_p_new[ki])) {
                        double tv = log_p_new[ki] + static_cast<double>(new_k_min + ki) * log_W;
                        if (tv > tilt_max) tilt_max = tv;
                    }
                }
                double thresh = tilt_max - tau;
                int lo = -1, hi = -1;
                for (int ki = 0; ki < Wk; ++ki) {
                    if (std::isfinite(log_p_new[ki])) {
                        double tv = log_p_new[ki] + static_cast<double>(new_k_min + ki) * log_W;
                        if (tv >= thresh) {
                            if (lo == -1) lo = ki;
                            hi = ki;
                        }
                    }
                }
                if (lo != -1) {
                    int kept_k_min = new_k_min + lo;
                    int kept_k_max = new_k_min + hi;
                    std::vector<double> sliced(log_p_new.begin() + lo, log_p_new.begin() + hi + 1);
                    log_p_new.swap(sliced);
                    new_k_min = kept_k_min;
                    new_k_max = kept_k_max;
                }
            } else if (new_k_min == 0) {
                new_k_max = 0;
                log_p_new.resize(1);
            }
        }

        k_min = new_k_min;
        k_max = new_k_max;
        log_p.swap(log_p_new);
        int w_cur = static_cast<int>(log_p.size());
        if (w_cur > max_width) max_width = w_cur;
    }

    double sum_lg = 0.0;
    for (int i = 0; i < n; ++i) sum_lg += lg[alpha[i]];
    *out_log_deriv = log_scale + log_p[0] + sum_lg;
    *out_max_width = max_width;
    *out_full_cap_max = full_cap_max;
    return 1;
}

// ---------------------------------------------------------------------------
// 2. C++ -O3 Hubbard-Stratonovich Tensor-Grid Evaluator (Real Path)
// ---------------------------------------------------------------------------
void cpp_hs_eval_real(
    int n,
    int R,
    int Q,
    const int* alpha,
    const double* b,
    const double* d,
    const double* W,          // R x n row-major
    const double* CZ,         // Q x R row-major
    const double* log_w,      // Q
    const int* coarse_mask,   // Q (nullable)
    double coarse_log_mult,
    int* out_sign,
    double* out_log_abs,
    double* out_cond_ratio,
    int* out_coarse_sign,
    double* out_coarse_log_abs,
    double* out_x_hat,        // length n (nullable)
    int* out_overflow_count   // nullable
) {
    const double neg_inf = -std::numeric_limits<double>::infinity();
    std::vector<double> log_mag(static_cast<size_t>(Q), neg_inf);
    std::vector<int> sgn_arr(static_cast<size_t>(Q), 0);

    double max_log = neg_inf;
    double max_log_c = neg_inf;
    int q_best = -1;
    int overflow_count = 0;

    for (int q = 0; q < Q; ++q) {
        const double* cz_q = &CZ[static_cast<size_t>(q) * static_cast<size_t>(R)];
        double lm = log_w[q];
        if (!std::isfinite(lm)) {
            if (lm > 0.0 || std::isnan(lm)) {
                ++overflow_count;
            }
            continue;
        }
        double prod = 1.0;
        bool is_zero = false;
        bool node_overflow = false;

        for (int i = 0; i < n && !is_zero && !node_overflow; ++i) {
            double bt = b[i];
            for (int r = 0; r < R; ++r) {
                bt += W[static_cast<size_t>(r) * static_cast<size_t>(n) + static_cast<size_t>(i)] * cz_q[r];
            }
            if (!std::isfinite(bt)) {
                node_overflow = true;
                break;
            }
            int ai = alpha[i];
            double h_val = 1.0;
            double h_log = 0.0;
            if (ai == 1) {
                h_val = bt;
            } else if (ai >= 2) {
                double h0 = 1.0;
                double h1 = bt;
                double di = d[i];
                for (int k = 2; k <= ai; ++k) {
                    double m = std::max(std::abs(h0), std::abs(h1));
                    if (m > 1e100 || (m < 1e-100 && m > 0.0)) {
                        if (!std::isfinite(m)) {
                            node_overflow = true;
                            break;
                        }
                        double inv_m = 1.0 / m;
                        h0 *= inv_m;
                        h1 *= inv_m;
                        h_log += std::log(m);
                    }
                    double h2 = bt * h1 + static_cast<double>(k - 1) * di * h0;
                    if (!std::isfinite(h2)) {
                        node_overflow = true;
                        break;
                    }
                    h0 = h1;
                    h1 = h2;
                }
                h_val = h1;
            }
            if (node_overflow || !std::isfinite(h_val) || !std::isfinite(h_log)) {
                node_overflow = true;
                break;
            }
            lm += h_log;
            if (h_val == 0.0) {
                is_zero = true;
            } else {
                prod *= h_val;
                double ap = std::abs(prod);
                if (!std::isfinite(ap)) {
                    node_overflow = true;
                    break;
                }
                if (ap > 1e120 || ap < 1e-120) {
                    lm += std::log(ap);
                    prod = (prod > 0.0) ? 1.0 : -1.0;
                }
            }
        }
        if (node_overflow) {
            ++overflow_count;
            continue;
        }
        int sg = 0;
        if (!is_zero) {
            double ap = std::abs(prod);
            if (!std::isfinite(ap)) {
                ++overflow_count;
                continue;
            }
            if (ap == 0.0) {
                is_zero = true;
            } else {
                lm += std::log(ap);
                sg = (prod > 0.0) ? 1 : -1;
            }
        }

        if (!is_zero) {
            if (!std::isfinite(lm)) {
                if (lm > 0.0 || std::isnan(lm)) {
                    ++overflow_count;
                }
                continue;
            }
            log_mag[static_cast<size_t>(q)] = lm;
            sgn_arr[static_cast<size_t>(q)] = sg;
            if (lm > max_log) {
                max_log = lm;
                q_best = q;
            }
            if (coarse_mask && coarse_mask[q]) {
                if (lm > max_log_c) max_log_c = lm;
            }
        }
    }

    if (out_overflow_count) {
        *out_overflow_count = overflow_count;
    }

    if (!std::isfinite(max_log)) {
        *out_sign = 0;
        *out_log_abs = neg_inf;
        *out_cond_ratio = (overflow_count > 0) ? std::numeric_limits<double>::infinity() : 1.0;
        *out_coarse_sign = 0;
        *out_coarse_log_abs = neg_inf;
        if (out_x_hat) {
            for (int i = 0; i < n; ++i) out_x_hat[i] = 0.0;
        }
        return;
    }

    double total = 0.0;
    double abs_sum = 0.0;
    double total_c = 0.0;
    for (int q = 0; q < Q; ++q) {
        if (sgn_arr[static_cast<size_t>(q)] == 0) continue;
        double mag = std::exp(log_mag[static_cast<size_t>(q)] - max_log);
        total += static_cast<double>(sgn_arr[static_cast<size_t>(q)]) * mag;
        abs_sum += mag;
        if (coarse_mask && coarse_mask[q] && std::isfinite(max_log_c)) {
            double mag_c = std::exp(log_mag[static_cast<size_t>(q)] - max_log_c);
            total_c += static_cast<double>(sgn_arr[static_cast<size_t>(q)]) * mag_c;
        }
    }

    if (total == 0.0) {
        *out_sign = 0;
        *out_log_abs = neg_inf;
        *out_cond_ratio = std::numeric_limits<double>::infinity();
    } else {
        *out_sign = (total > 0.0) ? 1 : -1;
        *out_log_abs = max_log + std::log(std::abs(total));
        *out_cond_ratio = (overflow_count > 0)
            ? std::numeric_limits<double>::infinity()
            : (abs_sum / std::abs(total));
    }

    if (coarse_mask && std::isfinite(max_log_c) && total_c != 0.0) {
        *out_coarse_sign = (total_c > 0.0) ? 1 : -1;
        *out_coarse_log_abs = max_log_c + coarse_log_mult + std::log(std::abs(total_c));
    } else {
        *out_coarse_sign = 0;
        *out_coarse_log_abs = neg_inf;
    }

    if (out_x_hat && q_best >= 0) {
        const double* cz_q = &CZ[static_cast<size_t>(q_best) * static_cast<size_t>(R)];
        for (int i = 0; i < n; ++i) {
            int ai = alpha[i];
            if (ai == 0) {
                out_x_hat[i] = 0.0;
                continue;
            }
            double bt = b[i];
            for (int r = 0; r < R; ++r) {
                bt += W[static_cast<size_t>(r) * static_cast<size_t>(n) + static_cast<size_t>(i)] * cz_q[r];
            }
            double h0 = 1.0, h1 = bt;
            double di = d[i];
            for (int k = 2; k <= ai; ++k) {
                double m = std::max(std::abs(h0), std::abs(h1));
                if (m > 1e100 || (m < 1e-100 && m > 0.0)) {
                    if (!std::isfinite(m)) break;
                    double inv_m = 1.0 / m;
                    h0 *= inv_m;
                    h1 *= inv_m;
                }
                double h2 = bt * h1 + static_cast<double>(k - 1) * di * h0;
                h0 = h1;
                h1 = h2;
            }
            double ah1 = std::abs(h1);
            out_x_hat[i] = (std::isfinite(ah1) && ah1 > 1e-300)
                ? (static_cast<double>(ai) * std::abs(h0 / h1))
                : 0.0;
        }
    }
}

// ---------------------------------------------------------------------------
// 3. C++ -O3 Hubbard-Stratonovich Tensor-Grid Evaluator (Complex Path)
// ---------------------------------------------------------------------------
void cpp_hs_eval_complex(
    int n,
    int R,
    int Q,
    const int* alpha,
    const double* b,
    const double* d,
    const double* W,          // R x n row-major
    const double* CZ_re,      // Q x R row-major
    const double* CZ_im,      // Q x R row-major
    const double* log_w_re,   // Q
    const double* log_w_im,   // Q
    const int* coarse_mask,   // Q (nullable)
    double coarse_log_mult,
    const int* boundary_mask, // Q (nullable)
    int* out_sign,
    double* out_log_abs,
    double* out_cond_ratio,
    int* out_coarse_sign,
    double* out_coarse_log_abs,
    double* out_boundary_ratio,
    double* out_x_hat,        // length n (nullable)
    int* out_overflow_count   // nullable
) {
    const double neg_inf = -std::numeric_limits<double>::infinity();
    std::vector<double> log_mag(static_cast<size_t>(Q), neg_inf);
    std::vector<double> unit_re(static_cast<size_t>(Q), 0.0);
    std::vector<double> unit_im(static_cast<size_t>(Q), 0.0);
    std::vector<char> valid(static_cast<size_t>(Q), 0);

    double max_log = neg_inf;
    double max_log_c = neg_inf;
    int q_best = -1;
    int overflow_count = 0;

    for (int q = 0; q < Q; ++q) {
        const double* cz_re_q = &CZ_re[static_cast<size_t>(q) * static_cast<size_t>(R)];
        const double* cz_im_q = &CZ_im[static_cast<size_t>(q) * static_cast<size_t>(R)];
        double lm = log_w_re[q];
        if (!std::isfinite(lm)) {
            if (lm > 0.0 || std::isnan(lm)) {
                ++overflow_count;
            }
            continue;
        }
        double u_re = std::cos(log_w_im[q]);
        double u_im = std::sin(log_w_im[q]);
        bool is_zero = false;
        bool node_overflow = false;

        for (int i = 0; i < n; ++i) {
            double bt_re = b[i];
            double bt_im = 0.0;
            for (int r = 0; r < R; ++r) {
                double w_ri = W[static_cast<size_t>(r) * static_cast<size_t>(n) + static_cast<size_t>(i)];
                bt_re += w_ri * cz_re_q[r];
                bt_im += w_ri * cz_im_q[r];
            }
            if (!std::isfinite(bt_re) || !std::isfinite(bt_im)) {
                node_overflow = true;
                break;
            }
            int ai = alpha[i];
            double h_re = 1.0, h_im = 0.0;
            double h_log = 0.0;
            if (ai == 1) {
                h_re = bt_re;
                h_im = bt_im;
            } else if (ai >= 2) {
                double h0_re = 1.0, h0_im = 0.0;
                double h1_re = bt_re, h1_im = bt_im;
                double di = d[i];
                for (int k = 2; k <= ai; ++k) {
                    double m = std::max(
                        std::max(std::abs(h0_re), std::abs(h0_im)),
                        std::max(std::abs(h1_re), std::abs(h1_im))
                    );
                    if (m > 1e100 || (m < 1e-100 && m > 0.0)) {
                        if (!std::isfinite(m)) {
                            node_overflow = true;
                            break;
                        }
                        double inv_m = 1.0 / m;
                        h0_re *= inv_m; h0_im *= inv_m;
                        h1_re *= inv_m; h1_im *= inv_m;
                        h_log += std::log(m);
                    }
                    double c = static_cast<double>(k - 1) * di;
                    double h2_re = (bt_re * h1_re - bt_im * h1_im) + c * h0_re;
                    double h2_im = (bt_re * h1_im + bt_im * h1_re) + c * h0_im;
                    if (!std::isfinite(h2_re) || !std::isfinite(h2_im)) {
                        node_overflow = true;
                        break;
                    }
                    h0_re = h1_re; h0_im = h1_im;
                    h1_re = h2_re; h1_im = h2_im;
                }
                h_re = h1_re;
                h_im = h1_im;
            }
            if (node_overflow || !std::isfinite(h_re) || !std::isfinite(h_im) || !std::isfinite(h_log)) {
                node_overflow = true;
                break;
            }
            lm += h_log;

            double nr = u_re * h_re - u_im * h_im;
            double ni = u_re * h_im + u_im * h_re;
            double mag2 = nr * nr + ni * ni;
            if (!std::isfinite(mag2) || mag2 > 1e180 || mag2 < 1e-180) {
                // Safe normalization for both underflow (including mag2 == 0.0) and overflow;
                // preserves unitary rotation via local temporaries (ur, ui, hr, hi).
                double hm = std::hypot(h_re, h_im);
                double um = std::hypot(u_re, u_im);
                if (hm == 0.0 || um == 0.0) {
                    is_zero = true;
                    break;
                }
                if (!std::isfinite(hm) || !std::isfinite(um)) {
                    node_overflow = true;
                    break;
                }
                lm += std::log(hm) + std::log(um);
                double inv_h = 1.0 / hm;
                double inv_u = 1.0 / um;
                double hr = h_re * inv_h, hi = h_im * inv_h;
                double ur = u_re * inv_u, ui = u_im * inv_u;
                u_re = ur * hr - ui * hi;
                u_im = ur * hi + ui * hr;
            } else {
                u_re = nr;
                u_im = ni;
            }
        }
        if (node_overflow) {
            ++overflow_count;
            continue;
        }
        if (!is_zero) {
            double mag2 = u_re * u_re + u_im * u_im;
            double mag = (mag2 > 1e-250 && mag2 < 1e250) ? std::sqrt(mag2) : std::hypot(u_re, u_im);
            if (!std::isfinite(mag)) {
                ++overflow_count;
                continue;
            }
            if (mag == 0.0) {
                is_zero = true;
            } else {
                lm += std::log(mag);
                double inv_m = 1.0 / mag;
                u_re *= inv_m;
                u_im *= inv_m;
            }
        }

        if (!is_zero) {
            if (!std::isfinite(lm)) {
                if (lm > 0.0 || std::isnan(lm)) {
                    ++overflow_count;
                }
                continue;
            }
            log_mag[static_cast<size_t>(q)] = lm;
            unit_re[static_cast<size_t>(q)] = u_re;
            unit_im[static_cast<size_t>(q)] = u_im;
            valid[static_cast<size_t>(q)] = 1;
            if (lm > max_log) {
                max_log = lm;
                q_best = q;
            }
            if (coarse_mask && coarse_mask[q]) {
                if (lm > max_log_c) max_log_c = lm;
            }
        }
    }

    if (out_overflow_count) {
        *out_overflow_count = overflow_count;
    }

    if (!std::isfinite(max_log)) {
        *out_sign = 0;
        *out_log_abs = neg_inf;
        *out_cond_ratio = (overflow_count > 0) ? std::numeric_limits<double>::infinity() : 1.0;
        *out_coarse_sign = 0;
        *out_coarse_log_abs = neg_inf;
        *out_boundary_ratio = (overflow_count > 0) ? 1.0 : 0.0;
        if (out_x_hat) {
            for (int i = 0; i < n; ++i) out_x_hat[i] = 0.0;
        }
        return;
    }

    double total_re = 0.0;
    double abs_sum = 0.0;
    double total_c_re = 0.0;
    double bnd_abs_sum = 0.0;

    for (int q = 0; q < Q; ++q) {
        if (!valid[static_cast<size_t>(q)]) continue;
        double mag = std::exp(log_mag[static_cast<size_t>(q)] - max_log);
        total_re += mag * unit_re[static_cast<size_t>(q)];
        abs_sum += mag;
        if (boundary_mask && boundary_mask[q]) {
            bnd_abs_sum += mag;
        }
        if (coarse_mask && coarse_mask[q] && std::isfinite(max_log_c)) {
            double mag_c = std::exp(log_mag[static_cast<size_t>(q)] - max_log_c);
            total_c_re += mag_c * unit_re[static_cast<size_t>(q)];
        }
    }

    if (total_re == 0.0) {
        *out_sign = 0;
        *out_log_abs = neg_inf;
        *out_cond_ratio = std::numeric_limits<double>::infinity();
        *out_boundary_ratio = 1.0;
    } else {
        *out_sign = (total_re > 0.0) ? 1 : -1;
        *out_log_abs = max_log + std::log(std::abs(total_re));
        *out_cond_ratio = (overflow_count > 0)
            ? std::numeric_limits<double>::infinity()
            : (abs_sum / std::abs(total_re));
        *out_boundary_ratio = bnd_abs_sum / std::abs(total_re);
    }

    if (coarse_mask && std::isfinite(max_log_c) && total_c_re != 0.0) {
        *out_coarse_sign = (total_c_re > 0.0) ? 1 : -1;
        *out_coarse_log_abs = max_log_c + coarse_log_mult + std::log(std::abs(total_c_re));
    } else {
        *out_coarse_sign = 0;
        *out_coarse_log_abs = neg_inf;
    }

    if (out_x_hat && q_best >= 0) {
        const double* cz_re_q = &CZ_re[static_cast<size_t>(q_best) * static_cast<size_t>(R)];
        const double* cz_im_q = &CZ_im[static_cast<size_t>(q_best) * static_cast<size_t>(R)];
        for (int i = 0; i < n; ++i) {
            int ai = alpha[i];
            if (ai == 0) {
                out_x_hat[i] = 0.0;
                continue;
            }
            double bt_re = b[i], bt_im = 0.0;
            for (int r = 0; r < R; ++r) {
                double w_ri = W[static_cast<size_t>(r) * static_cast<size_t>(n) + static_cast<size_t>(i)];
                bt_re += w_ri * cz_re_q[r];
                bt_im += w_ri * cz_im_q[r];
            }
            double h0_re = 1.0, h0_im = 0.0;
            double h1_re = bt_re, h1_im = bt_im;
            double di = d[i];
            for (int k = 2; k <= ai; ++k) {
                double m = std::max(
                    std::max(std::abs(h0_re), std::abs(h0_im)),
                    std::max(std::abs(h1_re), std::abs(h1_im))
                );
                if (m > 1e100 || (m < 1e-100 && m > 0.0)) {
                    if (!std::isfinite(m)) break;
                    double inv_m = 1.0 / m;
                    h0_re *= inv_m; h0_im *= inv_m;
                    h1_re *= inv_m; h1_im *= inv_m;
                }
                double c = static_cast<double>(k - 1) * di;
                double h2_re = (bt_re * h1_re - bt_im * h1_im) + c * h0_re;
                double h2_im = (bt_re * h1_im + bt_im * h1_re) + c * h0_im;
                h0_re = h1_re; h0_im = h1_im;
                h1_re = h2_re; h1_im = h2_im;
            }
            double m1 = std::hypot(h1_re, h1_im);
            double m0 = std::hypot(h0_re, h0_im);
            out_x_hat[i] = (std::isfinite(m1) && m1 > 1e-300)
                ? (static_cast<double>(ai) * (m0 / m1))
                : 0.0;
        }
    }
}

}  // extern "C"
