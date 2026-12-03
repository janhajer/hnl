#include <cmath>
#include <cstdlib>

#include <boost/math/quadrature/gauss_kronrod.hpp>

#include "ExcitedCharm.hh"
#include "id.hh"
#include "util/math.hh"

namespace hnl {

namespace {

double kallen(double a, double b, double c) {
    return sqr(a) + sqr(b) + sqr(c) - 2. * (a * b + a * c + b * c);
}

// epsilon_{mu nu rho sigma} a^mu b^nu c^rho d^sigma and epsilon^mu_{nu rho sigma} b^nu c^rho d^sigma, as in MesonDecays.cpp
double levi_civita(Pythia8::Vec4 const& a, Pythia8::Vec4 const& b, Pythia8::Vec4 const& c, Pythia8::Vec4 const& d) {
    double m[4][4] = {{a.e(), a.px(), a.py(), a.pz()}, {b.e(), b.px(), b.py(), b.pz()}, {c.e(), c.px(), c.py(), c.pz()}, {d.e(), d.px(), d.py(), d.pz()}};
    double det = 0.;
    for (int i = 0; i < 4; ++i) for (int j = 0; j < 4; ++j) if (j != i) for (int k = 0; k < 4; ++k) if (k != i && k != j) {
        int l = 6 - i - j - k;
        int sign = ((i < j) + (i < k) + (i < l) + (j < k) + (j < l) + (k < l)) % 2 == 0 ? 1 : -1;
        det += sign * m[0][i] * m[1][j] * m[2][k] * m[3][l];
    }
    return det;
}

Pythia8::Vec4 levi_civita(Pythia8::Vec4 const& b, Pythia8::Vec4 const& c, Pythia8::Vec4 const& d) {
    double e = levi_civita(Pythia8::Vec4(0., 0., 0., 1.), b, c, d);
    double x = levi_civita(Pythia8::Vec4(1., 0., 0., 0.), b, c, d);
    double y = levi_civita(Pythia8::Vec4(0., 1., 0., 0.), b, c, d);
    double z = levi_civita(Pythia8::Vec4(0., 0., 1., 0.), b, c, d);
    return Pythia8::Vec4(-x, -y, -z, e);
}

enum class State { scalar, axial_half, axial_three_halves, tensor };

State state(int id) {
    using namespace pdg;
    switch (std::abs(id)) {
        case D_0_star_plus : case D_0_star_0 : case D_s0_star : return State::scalar;
        case D_1_prime_plus : case D_1_prime_0 : case D_s1_prime : return State::axial_half;
        case D_1_plus : case D_1_0 : case D_s1 : return State::axial_three_halves;
        default : return State::tensor;
    }
}

bool strange(int id) {
    using namespace pdg;
    auto a = std::abs(id);
    return a == D_s0_star || a == D_s1_prime || a == D_s1 || a == D_s2_star;
}

// table VII of 1606.09300 (Lambda-bar of the 1/2-, 1/2+ and 3/2+ multiplets, for B and B_s), m_b = 4.8, m_c = 1.4 GeV
// (its sec. II); approximation C of its table IV: tau(w) = tau(1) [1 + tau' (w - 1)], tau_1 = hat tau_1 tau,
// tau_2 = hat tau_2 tau, zeta(w) = zeta(1) [1 + zeta' (w - 1)], zeta_1 = hat zeta_1 zeta; chromomagnetic eta_i, chi_i = 0
double const eps_c = 1. / 2. / 1.4, eps_b = 1. / 2. / 4.8;
double const tau_1_0 = 0.71, tau_slope = -1.6, hat_tau_1 = -0.5, hat_tau_2 = 2.9;
double const zeta_1_0 = 0.68, zeta_slope = -0.2, hat_zeta_1 = 0.3;

}

bool is_excited_charm(int id) {
    using namespace pdg;
    switch (std::abs(id)) {
        case D_0_star_plus : case D_0_star_0 : case D_1_prime_plus : case D_1_prime_0 : case D_1_plus : case D_1_0 :
        case D_2_star_plus : case D_2_star_0 : case D_s0_star : case D_s1_prime : case D_s1 : case D_s2_star : return true;
        default : return false;
    }
}

// eqs. (B1)-(B4) of 1606.09300
std::array<double, 4> excited_charm_form_factors(int id_to, double w) {
    bool s = strange(id_to);
    double L = s ? 0.49 : 0.40, Lp = s ? 0.90 : 0.80, Ls = s ? 0.77 : 0.76; // Lambda-bar, Lambda-bar', Lambda-bar*
    switch (state(id_to)) {
        case State::scalar : case State::axial_half : {
            double zeta = zeta_1_0 * (1. + zeta_slope * (w - 1.)), zeta_1 = hat_zeta_1 * zeta;
            double b_term = (Ls * (2. * w + 1.) - L * (w + 2.)) / (w + 1.) * zeta - 2. * (w - 1.) * zeta_1;
            if (state(id_to) == State::scalar) {
                double g_plus = eps_c * (2. * (w - 1.) * zeta_1 - 3. * zeta * (w * Ls - L) / (w + 1.)) - eps_b * b_term;
                return {g_plus, zeta, 0., 0.};
            }
            double g_A = zeta + eps_c * (w * Ls - L) / (w + 1.) * zeta - eps_b * b_term;
            double g_V1 = (w - 1.) * zeta + eps_c * (w * Ls - L) * zeta - eps_b * ((Ls * (2. * w + 1.) - L * (w + 2.)) * zeta - 2. * (sqr(w) - 1.) * zeta_1);
            double g_V2 = 2. * eps_c * zeta_1;
            double g_V3 = - zeta - eps_c * ((w * Ls - L) / (w + 1.) * zeta + 2. * zeta_1) + eps_b * b_term;
            return {g_A, g_V1, g_V2, g_V3};
        }
        case State::axial_three_halves : case State::tensor : {
            double tau = tau_1_0 * (1. + tau_slope * (w - 1.)), tau_1 = hat_tau_1 * tau, tau_2 = hat_tau_2 * tau;
            double b_term = (Lp + L) * tau - (2. * w + 1.) * tau_1 - tau_2;
            if (state(id_to) == State::axial_three_halves) {
                double r6 = std::sqrt(6.);
                double f_A = (- (w + 1.) * tau - eps_b * (w - 1.) * b_term - eps_c * (4. * (w * Lp - L) * tau - 3. * (w - 1.) * (tau_1 - tau_2))) / r6;
                double f_V1 = ((1. - sqr(w)) * tau - eps_b * (sqr(w) - 1.) * b_term - eps_c * (4. * (w + 1.) * (w * Lp - L) * tau - (sqr(w) - 1.) * (3. * tau_1 - 3. * tau_2))) / r6;
                double f_V2 = (- 3. * tau - 3. * eps_b * b_term - eps_c * ((4. * w - 1.) * tau_1 + 5. * tau_2)) / r6;
                double f_V3 = ((w - 2.) * tau + eps_b * (2. + w) * b_term + eps_c * (4. * (w * Lp - L) * tau + (2. + w) * tau_1 + (2. + 3. * w) * tau_2)) / r6;
                return {f_A, f_V1, f_V2, f_V3};
            }
            double k_V = - tau - eps_b * b_term - eps_c * (tau_1 - tau_2);
            double k_A1 = - (1. + w) * tau - eps_b * (w - 1.) * b_term - eps_c * (w - 1.) * (tau_1 - tau_2);
            double k_A2 = - 2. * eps_c * tau_1;
            double k_A3 = tau + eps_b * b_term - eps_c * (tau_1 + tau_2);
            return {k_V, k_A1, k_A2, k_A3};
        }
    }
    return {0., 0., 0., 0.};
}

// H^mu = <D**| V^mu - A^mu |B> = a^mu + i b^mu with a, b real (real polarisations), eqs. (4), (5) of 1606.09300 with
// v = p / m_B, v' = p_to / m_D**; contracted with the V-A lepton tensor as in MesonDecays::matrix_element
double excited_charm_matrix_element(int id_to, Pythia8::Vec4 const& p, Pythia8::Vec4 const& p_to, Pythia8::Vec4 const& k_l, Pythia8::Vec4 const& k_N) {
    double m = p.mCalc(), m_to = p_to.mCalc();
    auto v = p / m, v_to = p_to / m_to;
    double w = v * v_to, norm = std::sqrt(m * m_to);
    auto f = excited_charm_form_factors(id_to, w);
    auto contract = [&](Pythia8::Vec4 const& a, Pythia8::Vec4 const& b) {
        return 2. * ((k_l * a) * (k_N * a) + (k_l * b) * (k_N * b)) - (a * a + b * b) * (k_l * k_N) + 2. * levi_civita(a, b, k_l, k_N);
    };
    if (state(id_to) == State::scalar) return contract(- norm * (f[0] * (v + v_to) + f[1] * (v - v_to)), Pythia8::Vec4());
    std::array<Pythia8::Vec4, 3> e{Pythia8::Vec4(1., 0., 0., 0.), Pythia8::Vec4(0., 1., 0., 0.), Pythia8::Vec4(0., 0., 1., 0.)};
    for (auto& e_i : e) e_i.bst(p_to, m_to);
    double result = 0.;
    if (state(id_to) != State::tensor) { // V real: F_1 e + (F_2 v + F_3 v') (e v); A = i F_A eps(e, v, v')
        for (auto const& e_i : e) result += contract(norm * (f[1] * e_i + (f[2] * v + f[3] * v_to) * (e_i * v)), norm * f[0] * levi_civita(e_i, v, v_to));
        return result;
    }
    // D_2*: the five real symmetric traceless polarisation tensors (e_i e_j + e_j e_i) / sqrt(2) (i < j),
    // (e_1 e_1 - e_2 e_2) / sqrt(2), (e_1 e_1 + e_2 e_2 - 2 e_3 e_3) / sqrt(6), given by u = eps^{mu alpha} v_alpha and
    // s = eps_{alpha beta} v^alpha v^beta; A real: k_A1 u + (k_A2 v + k_A3 v') s; V = i k_V eps(u, v, v')
    std::array<double, 3> ev{e[0] * v, e[1] * v, e[2] * v};
    auto add = [&](Pythia8::Vec4 const& u, double s) {
        result += contract(- norm * (f[1] * u + (f[2] * v + f[3] * v_to) * s), - norm * f[0] * levi_civita(u, v, v_to));
    };
    double r2 = std::sqrt(2.), r6 = std::sqrt(6.);
    for (auto [i, j] : {std::pair{0, 1}, std::pair{0, 2}, std::pair{1, 2}}) add((e[i] * ev[j] + e[j] * ev[i]) / r2, r2 * ev[i] * ev[j]);
    add((e[0] * ev[0] - e[1] * ev[1]) / r2, (sqr(ev[0]) - sqr(ev[1])) / r2);
    add((e[0] * ev[0] + e[1] * ev[1] - 2. * e[2] * ev[2]) / r6, (sqr(ev[0]) + sqr(ev[1]) - 2. * sqr(ev[2])) / r6);
    return result;
}

double excited_charm_width_integral(int id_to, double m_from, double m_to, double m_l, double m_N) {
    double q2_min = sqr(m_l + m_N), q2_max = sqr(m_from - m_to);
    if (q2_min >= q2_max) return 0.;
    auto at = [&](double q2) {
        double lambda_q = kallen(sqr(m_from), q2, sqr(m_to)), lambda_l = kallen(q2, sqr(m_l), sqr(m_N));
        if (lambda_q <= 0. || lambda_l <= 0.) return 0.;
        double p_l = std::sqrt(lambda_l / q2) / 2., p_q = std::sqrt(lambda_q) / 2. / m_from, beta = p_q / std::sqrt(sqr(p_q) + q2);
        auto p_to = Pythia8::Vec4(0., 0., -p_q, std::sqrt(sqr(p_q) + sqr(m_to)));
        auto angular = [&](double cos_theta) {
            double sin_theta = std::sqrt(std::max(0., 1. - sqr(cos_theta)));
            auto k_l = Pythia8::Vec4(p_l * sin_theta, 0., p_l * cos_theta, std::sqrt(sqr(p_l) + sqr(m_l)));
            auto k_N = Pythia8::Vec4(-k_l.px(), 0., -k_l.pz(), std::sqrt(sqr(p_l) + sqr(m_N)));
            k_l.bst(0., 0., beta);
            k_N.bst(0., 0., beta);
            return excited_charm_matrix_element(id_to, Pythia8::Vec4(0., 0., 0., m_from), p_to, k_l, k_N);
        };
        return boost::math::quadrature::gauss_kronrod<double, 15>::integrate(angular, -1., 1., 0, 1e-9) * std::sqrt(lambda_q * lambda_l) / q2;
    };
    return boost::math::quadrature::gauss_kronrod<double, 31>::integrate(at, q2_min, q2_max, 10, 1e-8);
}

}
