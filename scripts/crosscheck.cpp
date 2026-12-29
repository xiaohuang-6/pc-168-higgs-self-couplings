// Independent zero-dependency ISO C++17 long-double cross-check for PC-168:
//   "Trilinear and quartic Higgs self-couplings at the electroweak minimum"
// Compile: g++ -std=c++17 -O2 -Wall -Wextra -Werror scripts/crosscheck.cpp -o scripts/crosscheck_bin
//
// Reads numeric inputs from data/sm_inputs.json (lightweight key extractor — zero deps)
// and emits deterministic JSON to stdout (or --out data/results_cpp.json).

#include <algorithm>
#include <cmath>
#include <complex>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using ld = long double;
static constexpr ld PI = 3.141592653589793238462643383279502884L;

// 64-point Gauss-Legendre rule on [-1, 1] computed via Newton iteration on P_N(x)
static void gauss_legendre(int n, std::vector<ld>& x, std::vector<ld>& w) {
    x.assign(n, 0.0L);
    w.assign(n, 0.0L);
    const int m = (n + 1) / 2;
    for (int i = 0; i < m; ++i) {
        ld z = std::cos(PI * (static_cast<ld>(i) + 0.75L) / (static_cast<ld>(n) + 0.5L));
        ld pp = 0.0L;
        for (int iter = 0; iter < 50; ++iter) {
            ld p1 = 1.0L, p2 = 0.0L;
            for (int j = 1; j <= n; ++j) {
                ld p3 = p2;
                p2 = p1;
                p1 = ((2.0L * j - 1.0L) * z * p2 - (j - 1.0L) * p3) / static_cast<ld>(j);
            }
            pp = static_cast<ld>(n) * (z * p1 - p2) / (z * z - 1.0L);
            ld dz = p1 / pp;
            z -= dz;
            if (std::fabs(dz) < 1e-18L) break;
        }
        x[i] = -z;
        x[n - 1 - i] = z;
        ld wi = 2.0L / ((1.0L - z * z) * pp * pp);
        w[i] = wi;
        w[n - 1 - i] = wi;
    }
}

// Extract a quoted numeric value inside an object block "key": { ... "value": "NUM" ... }
static ld extract_nested_value(const std::string& json, const std::string& key, const std::string& field) {
    std::string kpat = "\"" + key + "\"";
    auto pos = json.find(kpat);
    if (pos == std::string::npos) throw std::runtime_error("Missing key: " + key);
    std::string fpat = "\"" + field + "\"";
    auto fpos = json.find(fpat, pos);
    if (fpos == std::string::npos) throw std::runtime_error("Missing field: " + field + " in " + key);
    auto col = json.find(':', fpos + fpat.size());
    if (col == std::string::npos) throw std::runtime_error("Malformed JSON for " + key + "." + field);
    auto start = json.find_first_not_of(" \t\r\n\"", col + 1);
    auto end = json.find_first_of("\",}\n\r", start);
    return std::stold(json.substr(start, end - start));
}

// 3x3 symmetric Jacobi eigensolver
static std::vector<ld> jacobi_eigs_3x3(ld a[3][3]) {
    ld m[3][3];
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            m[i][j] = a[i][j];
    for (int sweep = 0; sweep < 60; ++sweep) {
        int p = 0, q = 1;
        ld max_off = std::fabs(m[0][1]);
        if (std::fabs(m[0][2]) > max_off) { p = 0; q = 2; max_off = std::fabs(m[0][2]); }
        if (std::fabs(m[1][2]) > max_off) { p = 1; q = 2; max_off = std::fabs(m[1][2]); }
        if (max_off < 1e-18L) break;
        ld diff = m[q][q] - m[p][p];
        ld t;
        if (std::fabs(m[p][q]) < std::fabs(diff) * 1e-36L) {
            t = m[p][q] / diff;
        } else {
            ld phi = diff / (2.0L * m[p][q]);
            t = 1.0L / (std::fabs(phi) + std::sqrt(phi * phi + 1.0L));
            if (phi < 0.0L) t = -t;
        }
        ld c = 1.0L / std::sqrt(1.0L + t * t);
        ld s = t * c;
        ld mpp = m[p][p], mqq = m[q][q], mpq = m[p][q];
        m[p][p] = c * c * mpp - 2.0L * s * c * mpq + s * s * mqq;
        m[q][q] = s * s * mpp + 2.0L * s * c * mpq + c * c * mqq;
        m[p][q] = m[q][p] = 0.0L;
        for (int r = 0; r < 3; ++r) {
            if (r != p && r != q) {
                ld mrp = m[r][p], mrq = m[r][q];
                m[r][p] = m[p][r] = c * mrp - s * mrq;
                m[r][q] = m[q][r] = s * mrp + c * mrq;
            }
        }
    }
    return {m[0][0], m[1][1], m[2][2]};
}

// Incomplete gamma / regularized chi2 survival function for 1 dof (erfc) and 2 dof (exp(-x/2))
static ld chi2_sf_1dof(ld x) { return std::erfc(std::sqrt(x / 2.0L)); }
static ld chi2_sf_2dof(ld x) { return std::exp(-x / 2.0L); }

static ld bisect_chi2_1dof(ld cl) {
    ld target = 1.0L - cl;
    ld lo = 0.0L, hi = 50.0L;
    for (int i = 0; i < 120; ++i) {
        ld mid = 0.5L * (lo + hi);
        if (chi2_sf_1dof(mid) > target) lo = mid; else hi = mid;
    }
    return 0.5L * (lo + hi);
}

// 2-loop SM beta function (Buttazzo et al. 1307.3536 Appendix A, GUT-normalized g1)
struct SMState { ld g1, g2, g3, yt, lam; };

static SMState sm_beta(const SMState& y, bool two_loop) {
    const ld inv16 = 1.0L / (16.0L * PI * PI);
    const ld inv16_2 = inv16 * inv16;
    const ld g1_2 = y.g1 * y.g1;
    const ld g2_2 = y.g2 * y.g2;
    const ld g3_2 = y.g3 * y.g3;
    const ld yt_2 = y.yt * y.yt;
    const ld gp2 = (3.0L / 5.0L) * g1_2;
    const ld lam = y.lam;

    ld b1_g1 = (41.0L / 10.0L) * y.g1 * g1_2;
    ld b1_g2 = -(19.0L / 6.0L) * y.g2 * g2_2;
    ld b1_g3 = -7.0L * y.g3 * g3_2;
    ld b1_yt = y.yt * (4.5L * yt_2 - ((17.0L / 12.0L) * gp2 + 2.25L * g2_2 + 8.0L * g3_2));
    ld b1_lam = 24.0L * lam * lam - (3.0L * gp2 + 9.0L * g2_2) * lam + 12.0L * yt_2 * lam
              + (3.0L / 8.0L) * gp2 * gp2 + 0.75L * gp2 * g2_2 + (9.0L / 8.0L) * g2_2 * g2_2
              - 6.0L * yt_2 * yt_2;

    if (!two_loop) {
        return {inv16 * b1_g1, inv16 * b1_g2, inv16 * b1_g3, inv16 * b1_yt, inv16 * b1_lam};
    }
    ld b2_g1 = y.g1 * g1_2 * ((199.0L / 50.0L) * g1_2 + (27.0L / 10.0L) * g2_2 + (44.0L / 5.0L) * g3_2 - (17.0L / 10.0L) * yt_2);
    ld b2_g2 = y.g2 * g2_2 * ((9.0L / 10.0L) * g1_2 + (35.0L / 6.0L) * g2_2 + 12.0L * g3_2 - 1.5L * yt_2);
    ld b2_g3 = y.g3 * g3_2 * ((11.0L / 10.0L) * g1_2 + 4.5L * g2_2 - 26.0L * g3_2 - 2.0L * yt_2);
    ld b2_yt = y.yt * (-12.0L * yt_2 * yt_2 + 6.0L * lam * lam - 12.0L * lam * yt_2
              + yt_2 * ((131.0L / 16.0L) * gp2 + (225.0L / 16.0L) * g2_2 + 36.0L * g3_2)
              + (1187.0L / 216.0L) * gp2 * gp2 - 0.75L * gp2 * g2_2 + (19.0L / 9.0L) * gp2 * g3_2
              - (23.0L / 4.0L) * g2_2 * g2_2 + 9.0L * g2_2 * g3_2 - 108.0L * g3_2 * g3_2);
    ld b2_lam = -312.0L * lam * lam * lam
              + 36.0L * lam * lam * (gp2 + 3.0L * g2_2)
              - lam * ((73.0L / 8.0L) * g2_2 * g2_2 - (39.0L / 4.0L) * g2_2 * gp2 - (629.0L / 24.0L) * gp2 * gp2)
              + (305.0L / 16.0L) * g2_2 * g2_2 * g2_2
              - (289.0L / 48.0L) * g2_2 * g2_2 * gp2
              - (559.0L / 48.0L) * g2_2 * gp2 * gp2
              - (379.0L / 48.0L) * gp2 * gp2 * gp2
              - 144.0L * lam * lam * yt_2
              + lam * yt_2 * ((85.0L / 6.0L) * gp2 + 22.5L * g2_2 + 80.0L * g3_2)
              - 3.0L * lam * yt_2 * yt_2
              + yt_2 * (-(19.0L / 4.0L) * gp2 * gp2 + (21.0L / 2.0L) * gp2 * g2_2 - 2.25L * g2_2 * g2_2)
              + yt_2 * yt_2 * (-(8.0L / 3.0L) * gp2 - 32.0L * g3_2)
              + 30.0L * yt_2 * yt_2 * yt_2;
    return {
        inv16 * b1_g1 + inv16_2 * b2_g1,
        inv16 * b1_g2 + inv16_2 * b2_g2,
        inv16 * b1_g3 + inv16_2 * b2_g3,
        inv16 * b1_yt + inv16_2 * b2_yt,
        inv16 * b1_lam + inv16_2 * b2_lam
    };
}

static SMState add_scaled(const SMState& a, const SMState& b, ld s) {
    return {a.g1 + s * b.g1, a.g2 + s * b.g2, a.g3 + s * b.g3, a.yt + s * b.yt, a.lam + s * b.lam};
}

static ld F_tri_exact(ld s, ld mt, std::complex<ld>& out_c) {
    ld tau = 4.0L * mt * mt / s;
    std::complex<ld> ftau;
    if (tau >= 1.0L) {
        ld a = std::asin(1.0L / std::sqrt(tau));
        ftau = std::complex<ld>(a * a, 0.0L);
    } else {
        ld b = std::sqrt(1.0L - tau);
        std::complex<ld> lg(std::log((1.0L + b) / (1.0L - b)), -PI);
        ftau = -0.25L * lg * lg;
    }
    out_c = tau * (std::complex<ld>(1.0L, 0.0L) + (1.0L - tau) * ftau);
    return std::abs(out_c);
}

static ld a0_hh(ld x, ld k3, ld k4, ld pref) {
    ld beta = std::sqrt(1.0L - 4.0L / x);
    ld tu = (std::fabs(x - 4.0L) < 1e-15L) ? -2.0L : (-2.0L * std::log(x - 3.0L) / (x - 4.0L));
    return -pref * beta * (k4 + 3.0L * k3 * k3 * (1.0L / (x - 1.0L) + tu));
}

int main(int argc, char** argv) {
    std::string inputs_path = "data/sm_inputs.json";
    std::string out_path = "";
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--inputs" && i + 1 < argc) inputs_path = argv[++i];
        else if (a == "--out" && i + 1 < argc) out_path = argv[++i];
    }
    std::ifstream ifs(inputs_path);
    if (!ifs) throw std::runtime_error("Cannot open " + inputs_path);
    std::stringstream ss;
    ss << ifs.rdbuf();
    std::string jtxt = ss.str();

    const ld mH = extract_nested_value(jtxt, "m_H_GeV", "value");
    const ld GF = extract_nested_value(jtxt, "G_F_GeV2", "value");
    const ld mt = extract_nested_value(jtxt, "m_t_GeV", "value");
    const ld mu0 = extract_nested_value(jtxt, "rge_mt_boundary", "mu0_GeV");
    const ld gp0 = extract_nested_value(jtxt, "rge_mt_boundary", "gp_mt");
    const ld g0 = extract_nested_value(jtxt, "rge_mt_boundary", "g_mt");
    const ld g30 = extract_nested_value(jtxt, "rge_mt_boundary", "g3_mt");
    const ld yt0 = extract_nested_value(jtxt, "rge_mt_boundary", "yt_mt");
    const ld lam0 = extract_nested_value(jtxt, "rge_mt_boundary", "lam_mt");

    // --- T1: SM couplings ---
    const ld v = 1.0L / std::sqrt(std::sqrt(2.0L) * GF);
    const ld lam_sm = (mH * mH) / (2.0L * v * v);
    const ld lam3_sm = (mH * mH) / (2.0L * v);
    const ld lam4_sm = (mH * mH) / (8.0L * v * v);
    const ld feyn3 = 3.0L * mH * mH / v;
    const ld feyn4 = 3.0L * mH * mH / (v * v);

    // Pure dim-6 numeric check at e6 = 0.2:
    const ld e6 = 0.2L;
    const ld k3_d6 = 1.0L + e6 / (1.0L + 1.5L * e6);
    const ld k4_d6 = 1.0L + 6.0L * e6 / (1.0L + 1.5L * e6);
    const ld ratio_d6 = (k4_d6 - 1.0L) / (k3_d6 - 1.0L);

    // --- T2: Finite-m_t F_tri vs 64-pt GL Feynman C0 quadrature ---
    std::vector<ld> gx, gw;
    gauss_legendre(64, gx, gw);
    auto C0_tri_gl = [&](ld s) -> ld {
        ld sum = 0.0L;
        for (int i = 0; i < 64; ++i) {
            ld x1 = 0.5L * (gx[i] + 1.0L);
            ld wx = 0.5L * gw[i];
            ld upper = 1.0L - x1;
            ld inner = 0.0L;
            for (int j = 0; j < 64; ++j) {
                ld y1 = 0.5L * upper * (gx[j] + 1.0L);
                ld wy = 0.5L * upper * gw[j];
                inner += wy / (mt * mt - x1 * y1 * s);
            }
            sum += wx * inner;
        }
        return -sum;
    };
    const ld s4 = 4.0L * mH * mH;
    std::complex<ld> ftri_4;
    F_tri_exact(s4, mt, ftri_4);
    const ld ftri_4_gl = (2.0L * mt * mt / s4) * (2.0L + (4.0L * mt * mt - s4) * C0_tri_gl(s4));
    const ld ftri_rel_err = std::fabs(ftri_4.real() - ftri_4_gl) / std::fabs(ftri_4.real());

    const ld s36 = 36.0L * mH * mH; // 6 mH (above 2 m_t)
    std::complex<ld> ftri_6;
    F_tri_exact(s36, mt, ftri_6);

    // Cross-check F_tri small-x expansion through O(x^3) (52/1575 at x^3) at x = 1e-3
    const ld x_s = 1e-3L;
    const ld tau_s = 1.0L / x_s;
    const ld a_s = std::asin(1.0L / std::sqrt(tau_s));
    const ld ftri_sx_exact = tau_s * (1.0L + (1.0L - tau_s) * a_s * a_s);
    const ld ftri_sx_poly = (2.0L / 3.0L) + (7.0L / 45.0L) * x_s + (4.0L / 63.0L) * x_s * x_s + (52.0L / 1575.0L) * x_s * x_s * x_s;
    const ld ftri_sx_rel_err = std::fabs(ftri_sx_exact - ftri_sx_poly) / ftri_sx_exact;

    // --- T3: LQT 3x3 eigenvalues, peak finite-s hh->hh bound via 64-pt GL ---
    ld lqt[3][3] = {
        {4.0L, std::sqrt(2.0L), std::sqrt(2.0L)},
        {std::sqrt(2.0L), 3.0L, 1.0L},
        {std::sqrt(2.0L), 1.0L, 3.0L}
    };
    auto eigs = jacobi_eigs_3x3(lqt);
    ld max_eig = std::max({eigs[0], eigs[1], eigs[2]});
    const ld mH_lqt_half = std::sqrt(8.0L * PI * v * v / 3.0L);
    const ld k4_max_half = 8.0L * PI / (3.0L * lam_sm);
    const ld pref = 3.0L * mH * mH / (32.0L * PI * v * v);

    // 64-pt GL cross-check of t+u integral at x = 7.0
    const ld x_chk = 7.0L;
    ld gl_tu = 0.0L;
    for (int i = 0; i < 64; ++i) {
        ld c = gx[i];
        ld t_m = -0.5L * (x_chk - 4.0L) * (1.0L - c);
        ld u_m = -0.5L * (x_chk - 4.0L) * (1.0L + c);
        gl_tu += gw[i] * (1.0L / (t_m - 1.0L) + 1.0L / (u_m - 1.0L));
    }
    const ld ana_tu = -4.0L * std::log(x_chk - 3.0L) / (x_chk - 4.0L);
    const ld tu_rel_err = std::fabs(gl_tu - ana_tu) / std::fabs(ana_tu);

    // Peak x_star of g(x) = beta*(2*ln(x-3)/(x-4) - 1/(x-1)) and |k3| bound at k4=1
    auto g_fn = [](ld x) -> ld {
        return std::sqrt(1.0L - 4.0L / x) * (2.0L * std::log(x - 3.0L) / (x - 4.0L) - 1.0L / (x - 1.0L));
    };
    ld best_x = 5.0L, best_g = g_fn(5.0L);
    for (int k = 1; k < 20000; ++k) {
        ld x = 4.0L + static_cast<ld>(k) * 0.001L;
        ld gv = g_fn(x);
        if (gv > best_g) { best_g = gv; best_x = x; }
    }
    auto max_a0_k4_1 = [&](ld k3) -> ld {
        ld bv = std::fabs(a0_hh(best_x, k3, 1.0L, pref));
        for (int k = 1; k < 2000; ++k) {
            ld x = 4.0L + std::pow(10.0L, -2.0L + static_cast<ld>(k) * 0.002L);
            ld val = std::fabs(a0_hh(x, k3, 1.0L, pref));
            if (val > bv) bv = val;
        }
        return bv;
    };
    ld lo_k = 1.0L, hi_k = 12.0L;
    for (int i = 0; i < 80; ++i) {
        ld mid = 0.5L * (lo_k + hi_k);
        if (max_a0_k4_1(mid) < 0.5L) lo_k = mid; else hi_k = mid;
    }
    const ld k3_unitarity_bound = 0.5L * (lo_k + hi_k);

    // Independent check of 2D U_2 boundary |k3|_max(k4) at k4 = +k4_max_half and k4 = -30
    auto k3_max_u2 = [&](ld k4_val) -> ld {
        auto rhs = [&](ld x) -> ld {
            ld b = std::sqrt(1.0L - 4.0L / x);
            ld h = 2.0L * std::log(x - 3.0L) / (x - 4.0L) - 1.0L / (x - 1.0L);
            return (k4_max_half + k4_val * b) / (3.0L * b * h);
        };
        ld best_u = -1.0L, best_r = rhs(4.0L + std::exp(-1.0L));
        for (int i = 0; i < 400; ++i) {
            ld u = -9.0L + static_cast<ld>(i) * 16.0L / 399.0L;
            ld r = rhs(4.0L + std::exp(u));
            if (r < best_r) { best_r = r; best_u = u; }
        }
        ld phi_g = 0.5L * (std::sqrt(5.0L) - 1.0L);
        ld a_u = best_u - 0.5L, b_u = best_u + 0.5L;
        for (int iter = 0; iter < 80; ++iter) {
            ld c1 = b_u - phi_g * (b_u - a_u);
            ld c2 = a_u + phi_g * (b_u - a_u);
            if (rhs(4.0L + std::exp(c1)) < rhs(4.0L + std::exp(c2))) b_u = c2; else a_u = c1;
        }
        return std::sqrt(rhs(4.0L + std::exp(0.5L * (a_u + b_u))));
    };
    const ld u2_k3_at_pos_k4max = k3_max_u2(k4_max_half);
    const ld u2_k3_at_neg30 = k3_max_u2(-30.0L);

    // Direct 2->2 hh->hh |a0| at withdrawn rev1 contact-only scales (615.7 GeV @ k4=185, 843.6 GeV @ k4=99)
    const ld a0_615p7_k4_185 = std::fabs(a0_hh((615.7L / mH) * (615.7L / mH), 1.0L, 185.0L, pref));
    const ld a0_843p6_k4_99 = std::fabs(a0_hh((843.6L / mH) * (843.6L / mH), 1.0L, 99.0L, pref));

    // --- T4: 64-pt GL check of I_B and delta_Z_H, Coleman-Weinberg, 2-loop RGE RK4 ---
    ld IB_gl = 0.0L;
    for (int i = 0; i < 64; ++i) {
        ld t = 0.5L * (gx[i] + 1.0L);
        IB_gl += 0.5L * gw[i] * (t * (1.0L - t)) / (1.0L - t + t * t);
    }
    const ld IB_ana = 2.0L * PI / (3.0L * std::sqrt(3.0L)) - 1.0L;
    const ld dZH = -(9.0L * GF * mH * mH / (16.0L * std::sqrt(2.0L) * PI * PI)) * IB_gl;
    const ld dZH_125 = -(9.0L * GF * 125.0L * 125.0L / (16.0L * std::sqrt(2.0L) * PI * PI)) * IB_gl;
    const ld ZH_125_k5 = 1.0L / (1.0L - 25.0L * dZH_125);
    const ld dgmp_ttH_k5_pct = (ZH_125_k5 - (1.0L + dZH_125) + (ZH_125_k5 * 5.0L - 1.0L) * 0.0351L) * 100.0L;
    const ld dgmp_ZH_k5_pct = (ZH_125_k5 - (1.0L + dZH_125) + (ZH_125_k5 * 5.0L - 1.0L) * 0.0119L) * 100.0L;
    const ld cw_d3 = -std::pow(mt, 4) / (PI * PI * mH * mH * v * v);

    // 2-loop RGE integration from mu0 to M_Pl = 1.22089e19 GeV
    const ld M_Pl = 1.22089e19L;
    const ld t_end = std::log(M_Pl / mu0);
    const int N = 1200;
    const ld dt = t_end / static_cast<ld>(N);
    SMState y = {std::sqrt(5.0L / 3.0L) * gp0, g0, g30, yt0, lam0};
    ld log10_I = -1.0L;
    bool crossed = false;
    ld t = 0.0L;
    for (int step = 0; step < N; ++step) {
        ld prev_lam = y.lam;
        auto k1 = sm_beta(y, true);
        auto k2 = sm_beta(add_scaled(y, k1, 0.5L * dt), true);
        auto k3 = sm_beta(add_scaled(y, k2, 0.5L * dt), true);
        auto k4 = sm_beta(add_scaled(y, k3, dt), true);
        SMState yn = {
            y.g1 + (dt / 6.0L) * (k1.g1 + 2.0L * k2.g1 + 2.0L * k3.g1 + k4.g1),
            y.g2 + (dt / 6.0L) * (k1.g2 + 2.0L * k2.g2 + 2.0L * k3.g2 + k4.g2),
            y.g3 + (dt / 6.0L) * (k1.g3 + 2.0L * k2.g3 + 2.0L * k3.g3 + k4.g3),
            y.yt + (dt / 6.0L) * (k1.yt + 2.0L * k2.yt + 2.0L * k3.yt + k4.yt),
            y.lam + (dt / 6.0L) * (k1.lam + 2.0L * k2.lam + 2.0L * k3.lam + k4.lam)
        };
        if (!crossed && prev_lam > 0.0L && yn.lam <= 0.0L) {
            ld frac = prev_lam / (prev_lam - yn.lam);
            ld tc = t + frac * dt;
            log10_I = std::log10(mu0) + tc / std::log(10.0L);
            crossed = true;
        }
        y = yn;
        t += dt;
    }

    // --- T5: Exact chi2 thresholds ---
    const ld chi2_1dof_68 = bisect_chi2_1dof(std::erf(1.0L / std::sqrt(2.0L)));
    const ld chi2_1dof_95 = bisect_chi2_1dof(0.95L);
    const ld chi2_2dof_68 = -2.0L * std::log(1.0L - std::erf(1.0L / std::sqrt(2.0L)));
    const ld chi2_2dof_95 = -2.0L * std::log(0.05L);
    (void)chi2_sf_2dof(chi2_2dof_95);

    std::ostringstream out;
    out << std::setprecision(16);
    out << "{\n";
    out << "  \"engine\": \"ISO C++17 long double (zero external deps, 64-pt GL, Jacobi 3x3, RK4)\",\n";
    out << "  \"t1\": {\n";
    out << "    \"v_GeV\": " << v << ",\n";
    out << "    \"lambda_SM\": " << lam_sm << ",\n";
    out << "    \"lambda3_SM_GeV\": " << lam3_sm << ",\n";
    out << "    \"lambda4_SM\": " << lam4_sm << ",\n";
    out << "    \"feynman_3mH2_over_v_GeV\": " << feyn3 << ",\n";
    out << "    \"feynman_3mH2_over_v2\": " << feyn4 << ",\n";
    out << "    \"dim6_dk4_over_dk3_at_e6_0p2\": " << ratio_d6 << "\n";
    out << "  },\n";
    out << "  \"t2\": {\n";
    out << "    \"F_tri_4mH2_re\": " << ftri_4.real() << ",\n";
    out << "    \"F_tri_4mH2_gl_re\": " << ftri_4_gl << ",\n";
    out << "    \"F_tri_4mH2_rel_err\": " << ftri_rel_err << ",\n";
    out << "    \"F_tri_36mH2_re\": " << ftri_6.real() << ",\n";
    out << "    \"F_tri_36mH2_im\": " << ftri_6.imag() << ",\n";
    out << "    \"F_tri_series_x3_1e3_rel_err\": " << ftri_sx_rel_err << "\n";
    out << "  },\n";
    out << "  \"t3\": {\n";
    out << "    \"LQT_max_eig_over_lam\": " << max_eig << ",\n";
    out << "    \"mH_LQT_Re_a0_le_half_GeV\": " << mH_lqt_half << ",\n";
    out << "    \"k4_max_hh_Re_a0_le_half\": " << k4_max_half << ",\n";
    out << "    \"tu_integral_x7_rel_err\": " << tu_rel_err << ",\n";
    out << "    \"peak_x_star\": " << best_x << ",\n";
    out << "    \"k3_unitarity_bound_k4_1\": " << k3_unitarity_bound << ",\n";
    out << "    \"u2_k3_max_at_pos_k4max\": " << u2_k3_at_pos_k4max << ",\n";
    out << "    \"u2_k3_max_at_neg30\": " << u2_k3_at_neg30 << ",\n";
    out << "    \"abs_a0_hh_615p7_k4_185\": " << a0_615p7_k4_185 << ",\n";
    out << "    \"abs_a0_hh_843p6_k4_99\": " << a0_843p6_k4_99 << "\n";
    out << "  },\n";
    out << "  \"t4\": {\n";
    out << "    \"IB_gl\": " << IB_gl << ",\n";
    out << "    \"IB_rel_err\": " << std::fabs(IB_gl - IB_ana) / IB_ana << ",\n";
    out << "    \"delta_ZH\": " << dZH << ",\n";
    out << "    \"dgmp_ttH_k5_eq26_pct\": " << dgmp_ttH_k5_pct << ",\n";
    out << "    \"dgmp_ZH_k5_eq26_pct\": " << dgmp_ZH_k5_pct << ",\n";
    out << "    \"cw_d3_rel\": " << cw_d3 << ",\n";
    out << "    \"rge_2loop_log10_Lambda_I\": " << log10_I << ",\n";
    out << "    \"rge_2loop_lambda_MPl\": " << y.lam << "\n";
    out << "  },\n";
    out << "  \"t5\": {\n";
    out << "    \"chi2_1dof_68\": " << chi2_1dof_68 << ",\n";
    out << "    \"chi2_1dof_95\": " << chi2_1dof_95 << ",\n";
    out << "    \"chi2_2dof_68\": " << chi2_2dof_68 << ",\n";
    out << "    \"chi2_2dof_95\": " << chi2_2dof_95 << "\n";
    out << "  }\n";
    out << "}\n";

    if (!out_path.empty()) {
        std::ofstream ofs(out_path);
        if (!ofs) throw std::runtime_error("Cannot write " + out_path);
        ofs << out.str();
    } else {
        std::cout << out.str();
    }
    return 0;
}
