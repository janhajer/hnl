#include <cmath>
#include <complex>
#include <vector>

#include "Pythia8/Pythia.h"

#include "BaryonDecays.hh"
#include "id.hh"
#include "util/math.hh"
#include "pythia.hh"

namespace hnl {

namespace {

// --- Dirac matrices in the Dirac representation, as 4 x 4 complex arrays

using Complex = std::complex<double>;
using Matrix = std::array<Complex, 16>;

Matrix operator*(Matrix const& a, Matrix const& b) {
    Matrix c{};
    for (int i = 0; i < 4; ++i) for (int k = 0; k < 4; ++k) if (a[4 * i + k] != 0.)
        for (int j = 0; j < 4; ++j) c[4 * i + j] += a[4 * i + k] * b[4 * k + j];
    return c;
}

Matrix operator+(Matrix a, Matrix const& b) {
    for (int i = 0; i < 16; ++i) a[i] += b[i];
    return a;
}

Matrix operator-(Matrix a, Matrix const& b) {
    for (int i = 0; i < 16; ++i) a[i] -= b[i];
    return a;
}

Matrix operator*(Complex x, Matrix a) {
    for (auto& element : a) element *= x;
    return a;
}

Complex trace(Matrix const& a) {
    return a[0] + a[5] + a[10] + a[15];
}

Matrix make(std::array<Complex, 16> const& elements) {
    return elements;
}

const Complex I(0., 1.);
const Matrix one = make({1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1});
const std::array<Matrix, 4> gamma{
    make({1, 0, 0, 0, 0, 1, 0, 0, 0, 0, -1, 0, 0, 0, 0, -1}),
    make({0, 0, 0, 1, 0, 0, 1, 0, 0, -1, 0, 0, -1, 0, 0, 0}),
    make({0, 0, 0, -I, 0, 0, I, 0, 0, I, 0, 0, -I, 0, 0, 0}),
    make({0, 0, 1, 0, 0, 0, 0, -1, -1, 0, 0, 0, 0, 1, 0, 0})};
const Matrix gamma5 = make({0, 0, 1, 0, 0, 0, 0, 1, 1, 0, 0, 0, 0, 1, 0, 0});
const std::array<double, 4> metric{1., -1., -1., -1.};

// gamma^0 A^dagger gamma^0
Matrix bar(Matrix const& a) {
    Matrix dagger;
    for (int i = 0; i < 4; ++i) for (int j = 0; j < 4; ++j) dagger[4 * i + j] = std::conj(a[4 * j + i]);
    return gamma[0] * dagger * gamma[0];
}

double component(Pythia8::Vec4 const& v, int mu) {
    switch (mu) {
        case 0 : return v.e();
        case 1 : return v.px();
        case 2 : return v.py();
        default : return v.pz();
    }
}

Matrix slash(Pythia8::Vec4 const& v) {
    return Complex(v.e()) * gamma[0] - Complex(v.px()) * gamma[1] - Complex(v.py()) * gamma[2] - Complex(v.pz()) * gamma[3];
}

// --- form factors in the physical limit of the nominal fits of arXiv:1503.01421 (Lambda_b -> Lambda_c, ancillary file
//     LambdabLambdac_results.dat) and arXiv:1611.09696 (Lambda_c -> Lambda, LambdacLambda_results.dat), with their pole
//     masses and t_+: f(q2) = (a_0 + a_1 z + a_2 z^2) / (1 - q2 / m_pole^2), t_0 = (m_from - m_to)^2

double z_expansion(double q2, std::array<double, 3> const& a, double pole, double t_plus, double t_0) {
    double z = (std::sqrt(t_plus - q2) - std::sqrt(t_plus - t_0)) / (std::sqrt(t_plus - q2) + std::sqrt(t_plus - t_0));
    return (a[0] + a[1] * z + a[2] * sqr(z)) / (1. - q2 / sqr(pole));
}

const double m_Bc = 6.276; // GeV, as in arXiv:1503.01421

// masses at which the lattice form factors are evaluated (their q2 uses the experimental baryon masses)
const double m_Lambda_b = 5.61960;
const double m_Lambda_c = 2.28646;
const double m_Lambda = 1.115683;

// Gauss-Legendre nodes and weights on [0, 1]
std::pair<std::vector<double>, std::vector<double>> gauss_legendre(int n) {
    std::vector<double> x(n), w(n);
    for (int i = 0; i < n; ++i) {
        double z = std::cos(M_PI * (i + 0.75) / (n + 0.5));
        double derivative = 0.;
        for (int iteration = 0; iteration < 100; ++iteration) {
            double p0 = 1., p1 = z;
            for (int k = 2; k <= n; ++k) {
                double p2 = ((2. * k - 1.) * z * p1 - (k - 1.) * p0) / k;
                p0 = p1;
                p1 = p2;
            }
            derivative = n * (z * p1 - p0) / (sqr(z) - 1.);
            double step = p1 / derivative;
            z -= step;
            if (std::abs(step) < 1e-15) break;
        }
        x[i] = (1. - z) / 2.;
        w[i] = 1. / ((1. - sqr(z)) * sqr(derivative));
    }
    return {x, w};
}

// momenta in the Lambda_b rest frame for q2 = (k_l + k_N)^2 and the polar angle of l in the l N frame
void kinematics(double m_b, double m_c, double m_l, double m_N, double q2, double cos_theta, Pythia8::Vec4& p_c, Pythia8::Vec4& k_l, Pythia8::Vec4& k_N) {
    double p_l = std::sqrt(kallen(q2, sqr(m_l), sqr(m_N)) / q2) / 2.;
    double p_q = std::sqrt(kallen(sqr(m_b), q2, sqr(m_c))) / 2. / m_b;
    double sin_theta = std::sqrt(std::max(0., 1. - sqr(cos_theta)));
    k_l = Pythia8::Vec4(p_l * sin_theta, 0., p_l * cos_theta, std::sqrt(sqr(p_l) + sqr(m_l)));
    k_N = Pythia8::Vec4(-k_l.px(), 0., -k_l.pz(), std::sqrt(sqr(p_l) + sqr(m_N)));
    double beta = p_q / std::sqrt(sqr(p_q) + q2);
    k_l.bst(0., 0., beta);
    k_N.bst(0., 0., beta);
    p_c = Pythia8::Vec4(0., 0., -p_q, std::sqrt(sqr(p_q) + sqr(m_c)));
}

}

std::array<double, 6> lambda_b_form_factors(double q2) {
    double pole_f = m_Bc + 0.056, pole_f0 = m_Bc + 0.449, pole_g = m_Bc + 0.492, pole_g0 = m_Bc;
    double t_0 = sqr(m_Lambda_b - m_Lambda_c);
    double a0_gpp = 0.6846557018386; // shared by g_+ and g_perp: g_perp(q2_max) = g_+(q2_max)
    // t_+ = m_pole^2 for Lambda_b -> Lambda_c
    auto f = [&](std::array<double, 3> const& a, double pole) { return z_expansion(q2, a, pole, sqr(pole), t_0); };
    return {f({0.81458549275845, -4.8987680713973, 0.}, pole_f), f({0.74392566003686, -4.6476511382467, 0.}, pole_f0),
            f({1.077996185173, -6.4170836206134, 0.}, pole_f), f({a0_gpp, -4.4311552783827, 0.}, pole_g),
            f({0.73960499809758, -4.3664554520299, 0.}, pole_g0), f({a0_gpp, -4.4633624514401, 0.}, pole_g)};
}

// Lambda_b -> p of arXiv:1503.01421 (Lambdabproton_results.dat, its table VI): poles m_B + 46, 377, 427, 0 MeV,
// t_+ = (m_B + m_pi)^2
std::array<double, 6> lambda_b_proton_form_factors(double q2) {
    double m_B = 5.27934, pole_f = m_B + 0.046, pole_f0 = m_B + 0.377, pole_g = m_B + 0.427, pole_g0 = m_B;
    double t_plus = sqr(m_B + 0.13957), t_0 = sqr(m_Lambda_b - 0.938272);
    double a0_gpp = 0.39116348629312; // shared by g_+ and g_perp
    auto f = [&](std::array<double, 3> const& a, double pole) { return z_expansion(q2, a, pole, t_plus, t_0); };
    return {f({0.43817539648058, -0.6452395849282, 0.}, pole_f), f({0.41890986127995, -0.78618620944052, 0.}, pole_f0),
            f({0.5388845150459, -0.80694564151602, 0.}, pole_f), f({a0_gpp, -0.81669994580228, 0.}, pole_g),
            f({0.45264827168862, -0.78172072950235, 0.}, pole_g0), f({a0_gpp, -0.90610051390063, 0.}, pole_g)};
}

std::array<double, 6> lambda_c_form_factors(double q2) {
    double pole_f = 2.112, pole_f0 = 2.318, pole_g = 2.460, pole_g0 = 1.968; // D_s mesons
    double t_plus = sqr(1.870 + 0.494), t_0 = sqr(m_Lambda_c - m_Lambda); // t_+ = (m_D + m_K)^2
    double a0_gpp = 0.67568362532183; // shared by g_+ and g_perp
    auto f = [&](std::array<double, 3> const& a, double pole) { return z_expansion(q2, a, pole, t_plus, t_0); };
    return {f({0.80681305417928, -2.8862401794234, 7.8173654487099}, pole_f), f({0.77313413420789, -2.2356600619022, 5.3821053913979}, pole_f0),
            f({1.2955733552102, -3.2664775710397, 7.1587415496786}, pole_f), f({a0_gpp, -2.4371671687515, 13.70127301529}, pole_g),
            f({0.7146069790198, -2.8582829568773, 11.80480784834}, pole_g0), f({a0_gpp, -1.9073035414579, 6.2444334166104}, pole_g)};
}

namespace {

// Tr[(k_l + m_l) gamma_mu (1 - gamma_5)(k_N - m_N)(1 + gamma_5) gamma_nu] with lower indices: the spin sum of
// [ubar_l gamma_mu (1 - gamma_5) v_N] [ubar_l gamma_nu (1 - gamma_5) v_N]^*
std::array<std::array<Complex, 4>, 4> lepton_trace(Pythia8::Vec4 const& k_l, Pythia8::Vec4 const& k_N) {
    double m_l = k_l.mCalc(), m_N = k_N.mCalc();
    auto lepton = slash(k_l) + Complex(m_l) * one;
    auto neutrino = (one - gamma5) * (slash(k_N) - Complex(m_N) * one) * (one + gamma5);
    std::array<std::array<Complex, 4>, 4> result;
    for (int mu = 0; mu < 4; ++mu) for (int nu = 0; nu < 4; ++nu) result[mu][nu] = trace(lepton * gamma[mu] * neutrino * gamma[nu]) * metric[mu] * metric[nu];
    return result;
}

// sum over spins of |M|^2 / (G_F^2 |V|^2 |U|^2) for B(p) -> B'(p_c) a(k_a) b(k_b), M = G_F / sqrt(2) V U <B'|J^mu|B>
// [u_a gamma_mu (1 - gamma_5) v_b], averaged over the spin of B; form factors at q2 = (p - p_c)^2
double baryon_matrix_element(std::array<double, 6> const& form_factors, Pythia8::Vec4 const& p, Pythia8::Vec4 const& p_c, Pythia8::Vec4 const& k_l, Pythia8::Vec4 const& k_N) {
    double m_b = p.mCalc(), m_c = p_c.mCalc();
    auto q = p - p_c;
    double q2 = q.m2Calc();
    auto [f_plus, f_0, f_perp, g_plus, g_0, g_perp] = form_factors;
    double s_plus = sqr(m_b + m_c) - q2, s_minus = sqr(m_b - m_c) - q2;
    // <B'|q' gamma^mu (1 - gamma_5) q|B> = u_c J^mu u_b, with the helicity form factors as defined in arXiv:1503.01421
    std::array<Matrix, 4> current;
    for (int mu = 0; mu < 4; ++mu) {
        double p_mu = component(p, mu), p_c_mu = component(p_c, mu), q_mu = component(q, mu);
        double longitudinal = p_mu + p_c_mu - (sqr(m_b) - sqr(m_c)) * q_mu / q2;
        auto vector = Complex(f_0 * (m_b - m_c) * q_mu / q2 + f_plus * (m_b + m_c) / s_plus * longitudinal
                              - f_perp * (2. * m_c / s_plus * p_mu + 2. * m_b / s_plus * p_c_mu)) * one + Complex(f_perp) * gamma[mu];
        auto axial = Complex(-1.) * gamma5 * (Complex(g_0 * (m_b + m_c) * q_mu / q2 + g_plus * (m_b - m_c) / s_minus * longitudinal
                     + g_perp * (2. * m_c / s_minus * p_mu - 2. * m_b / s_minus * p_c_mu)) * one + Complex(g_perp) * gamma[mu]);
        current[mu] = vector - axial;
    }
    auto baryon_c = slash(p_c) + Complex(m_c) * one;
    auto baryon_b = slash(p) + Complex(m_b) * one;
    std::array<Matrix, 4> left, right;
    for (int mu = 0; mu < 4; ++mu) {
        left[mu] = baryon_c * current[mu] * baryon_b;
        right[mu] = bar(current[mu]);
    }
    auto leptonic = lepton_trace(k_l, k_N);
    Complex sum = 0.;
    for (int mu = 0; mu < 4; ++mu) for (int nu = 0; nu < 4; ++nu) sum += trace(left[mu] * right[nu]) * leptonic[mu][nu];
    return sum.real() / 4.; // 1/2 from G_F / sqrt(2), 1/2 from the spin of B
}

// Gamma / (G_F^2 |V|^2 |U|^2) [GeV^5] for the matrix element of B -> B' l N
template <typename MatrixElement>
double baryon_width(MatrixElement const& matrix_element, double m_b, double m_c, double m_l, double m_N) {
    double q2_min = sqr(m_l + m_N), q2_max = sqr(m_b - m_c);
    if (q2_min >= q2_max) return 0.;
    static auto const nodes_q = gauss_legendre(64);
    static auto const nodes_c = gauss_legendre(24);
    // q2 = q2_min + (q2_max - q2_min) (3 u^2 - 2 u^3), u in [0, 1], smooths the square-root endpoints
    double result = 0.;
    for (std::size_t i = 0; i < nodes_q.first.size(); ++i) {
        double u = nodes_q.first[i];
        double q2 = q2_min + (q2_max - q2_min) * (3. * sqr(u) - 2. * cube(u));
        double jacobian = (q2_max - q2_min) * 6. * u * (1. - u);
        double lambda_q = kallen(sqr(m_b), q2, sqr(m_c)), lambda_l = kallen(q2, sqr(m_l), sqr(m_N));
        if (lambda_q <= 0. || lambda_l <= 0.) continue;
        double inner = 0.;
        for (std::size_t j = 0; j < nodes_c.first.size(); ++j) {
            Pythia8::Vec4 p_c, k_l, k_N;
            kinematics(m_b, m_c, m_l, m_N, q2, 2. * nodes_c.first[j] - 1., p_c, k_l, k_N);
            inner += 2. * nodes_c.second[j] * matrix_element(Pythia8::Vec4(0., 0., 0., m_b), p_c, k_l, k_N);
        }
        result += nodes_q.second[i] * jacobian * std::sqrt(lambda_q * lambda_l) / q2 * inner;
    }
    // dGamma = |M|^2 dm_lN^2 dm_cl^2 / (256 pi^3 m_b^3), dm_cl^2 = sqrt(lambda_q lambda_l) / (2 q2) dcos_theta
    return result / 512. / Pythia8::pow3(M_PI) / Pythia8::pow3(m_b);
}

}

// --- Lambda_b -> Lambda_c(2595) (1/2-) and Lambda_c(2625) (3/2-): HQET to O(alpha_s, Lambda/m_c,b), eqs. (27), (28) of
//     Papucci, Robinson, arXiv:2105.09330 (v2), with the inputs of its table I and the Isgur-Wise parameters refitted to the
//     quark-model points of its fig. 1 (BaryonDecays.hh)

namespace {

// dilogarithm Li_2(x) for real x <= 1: the power series for |x| <= 1/2, otherwise reduced to it
double dilogarithm(double x) {
    if (x == 1.) return sqr(M_PI) / 6.;
    if (x < -1.) return - sqr(M_PI) / 6. - sqr(std::log(-x)) / 2. - dilogarithm(1. / x);
    if (x > .5) return sqr(M_PI) / 6. - std::log(x) * std::log(1. - x) - dilogarithm(1. - x);
    if (x < -.5) return - dilogarithm(x / (x - 1.)) - sqr(std::log(1. - x)) / 2.;
    double sum = 0., power = 1.;
    for (int k = 1; k < 80; ++k) {
        power *= x;
        sum += power / sqr(k);
    }
    return sum;
}

double const alpha_s_hat = .26 / M_PI; // alpha_s(sqrt(m_b m_c)) / pi
double const m_b_pole = 4.71 * (1. + 2. * sqr(.26) / 9.); // m_b^1S = 4.71 GeV in the 1S scheme
double const m_c_pole = m_b_pole - 3.40; // m_b - m_c = 3.40 GeV
double const eps_b = 1. / (2. * m_b_pole), eps_c = 1. / (2. * m_c_pole);
double const Lambda_bar = .81, Lambda_bar_prime = 1.10; // GeV, of the Lambda_Q and of the Lambda_Q* doublet
// sigma(1), sigma', sigma_1-hat [GeV], phi_c-hat [GeV], phi_b-hat: fit to the twelve quark-model points of fig. 1 of
// 2105.09330 (dGamma/dw for l and tau, 20 % errors as there); the printed eq. (31) values (1.0, -1.8, 0.9, 0.2) give 10-16 %
// more rate than the paper's own figure and f(Lambda_c*)
double const sigma_1 = .921, sigma_slope = -1.710, sigma_1_hat = .662, phi_c_hat = .351, phi_b_hat = 0.;

}

std::array<double, 8> heavy_quark_alpha_s_corrections(double w, double z) {
    w = std::max(w, 1. + 1e-9); // the expressions are finite but 0/0 at zero recoil
    double root = std::sqrt(sqr(w) - 1.), w_plus = w + root, w_minus = w - root, r = std::log(w_plus) / root;
    double w_z = (z + 1. / z) / 2., d = w - w_z, L = std::log(z);
    double omega = w / (2. * root) * (2. * dilogarithm(1. - w_minus * z) - 2. * dilogarithm(1. - w_plus * z) + dilogarithm(1. - sqr(w_plus)) - dilogarithm(1. - sqr(w_minus))) - w * r * L + 1.;
    double z2 = sqr(z), z3 = cube(z), w2 = sqr(w);
    double C_S = (2. * z * d * omega - (w - 1.) * sqr(z + 1.) * r + (z2 - 1.) * L) / (3. * z * d);
    double C_P = (2. * z * d * omega - (w + 1.) * sqr(z - 1.) * r + (z2 - 1.) * L) / (3. * z * d);
    double C_V1 = (2. * (w + 1.) * ((3. * w - 1.) * z - z2 - 1.) * r + 12. * z * (w_z - w) - (z2 - 1.) * L + 4. * z * d * omega) / (6. * z * d);
    double C_V2 = - (((4. * w2 + 2. * w) * z2 - (2. * w2 + 5. * w - 1.) * z - (w + 1.) * z3 + 2.) * r
                     + z * (2. * (z - 1.) * (w_z - w) + (z2 - (4. * w - 2.) * z + 3. - 2. * w) * L)) / (6. * z2 * sqr(d));
    double C_V3 = (((2. * w2 + 5. * w - 1.) * z2 - (4. * w2 + 2. * w) * z - 2. * z3 + w + 1.) * r
                   + 2. * z * (z - 1.) * (w_z - w) + ((3. - 2. * w) * z2 + (2. - 4. * w) * z + 1.) * L) / (6. * z * sqr(d));
    double C_A1 = (2. * (w - 1.) * ((3. * w + 1.) * z - z2 - 1.) * r + 12. * z * (w_z - w) - (z2 - 1.) * L + 4. * z * d * omega) / (6. * z * d);
    double C_A2 = - (((4. * w2 - 2. * w) * z2 + (2. * w2 - 5. * w - 1.) * z + (1. - w) * z3 + 2.) * r
                     + z * (2. * (z + 1.) * (w_z - w) + (z2 - (4. * w + 2.) * z + 2. * w + 3.) * L)) / (6. * z2 * sqr(d));
    double C_A3 = ((2. * z3 + (2. * w2 - 5. * w - 1.) * z2 + (4. * w2 - 2. * w) * z - w + 1.) * r
                   + 2. * z * (z + 1.) * (w_z - w) - ((2. * w + 3.) * z2 - (4. * w + 2.) * z + 1.) * L) / (6. * z * sqr(d));
    return {C_S, C_P, C_V1, C_V2, C_V3, C_A1, C_A2, C_A3};
}

std::array<double, 8> lambda_c_star_form_factors(int id_to, double w) {
    auto C = heavy_quark_alpha_s_corrections(w, m_c_pole / m_b_pole);
    double C_V1 = C[2], C_V2 = C[3], C_V3 = C[4], C_A1 = C[5], C_A2 = C[6], C_A3 = C[7];
    double a = alpha_s_hat, s = sigma_1_hat, L = Lambda_bar, Lp = Lambda_bar_prime, pc = phi_c_hat, pb = phi_b_hat;
    double sigma = sigma_1 * (1. + sigma_slope * (w - 1.));
    if (std::abs(id_to) == pdg::Lambda_c_2595) { // sqrt(3) d_X / sigma, eq. (27)
        double d_V1 = w - 1. + C_V1 * (w - 1.) * a + eps_b * (w * L - Lp) + eps_c * (3. * (Lp * w - L) - 2. * (sqr(w) - 1.) * s - 2. * (w - 1.) * pc);
        double d_V2 = - 2. - (2. * C_V1 + C_V2 * (w + 1.)) * a + 4. * eps_c * pc - 2. * eps_b * (L + Lp - (w + 1.) * s + pb);
        double d_V3 = - C_V3 * (w + 1.) * a + 2. * eps_b * (L + Lp - (w + 1.) * s - pb);
        double d_A1 = w + 1. + C_A1 * (w + 1.) * a + eps_b * (w * L - Lp) + eps_c * (3. * (Lp * w - L) - 2. * (sqr(w) - 1.) * s - 2. * (w + 1.) * pc);
        double d_A2 = - 2. - (2. * C_A1 + C_A2 * (w - 1.)) * a + 4. * eps_c * pc + 2. * eps_b * (Lp - L - (w - 1.) * s + pb);
        double d_A3 = - C_A3 * (w - 1.) * a - 2. * eps_b * (L - Lp + (w - 1.) * s + pb);
        double n = sigma / std::sqrt(3.);
        return {n * d_V1, n * d_V2, n * d_V3, n * d_A1, n * d_A2, n * d_A3, 0., 0.};
    }
    if (std::abs(id_to) != pdg::Lambda_c_2625) {
        warn("lambda_c_star_form_factors: no Lambda_c* with id", id_to);
        return {};
    }
    // l_X / sigma, eq. (28)
    double l_V1 = 1. + C_V1 * a + eps_c * ((w + 1.) * s + pc) + eps_b * (L + Lp - (w + 1.) * s + pb);
    double l_V2 = C_V2 * a - 2. * eps_c * s;
    double l_V3 = C_V3 * a - 2. * eps_b * (Lp - w * s + pb);
    double l_V4 = - 2. * eps_b * (L - w * Lp + (sqr(w) - 1.) * s - (w - 1.) * pb);
    double l_A1 = 1. + C_A1 * a + eps_c * ((w - 1.) * s + pc) + eps_b * (L - Lp + (w - 1.) * s - pb);
    double l_A2 = C_A2 * a - 2. * eps_c * s;
    double l_A3 = C_A3 * a + 2. * eps_b * (Lp - w * s + pb);
    double l_A4 = 2. * eps_b * (L - w * Lp + (sqr(w) - 1.) * s - (w + 1.) * pb);
    return {sigma * l_V1, sigma * l_V2, sigma * l_V3, sigma * l_V4, sigma * l_A1, sigma * l_A2, sigma * l_A3, sigma * l_A4};
}

namespace {

// The currents of eqs. (6) and (9) of 2105.09330 with v = p / m_b, v' = p_c / m_c:
// 1/2-: <Lambda_c*|cbar gamma^mu (1 - gamma_5) b|Lambda_b> = ubar_c [(d_V1 gamma^mu + d_V2 v^mu + d_V3 v'^mu) gamma_5
//       - (d_A1 gamma^mu + d_A2 v^mu + d_A3 v'^mu)] u_b, spin sum of the Lambda_c* (p_c + m_c);
// 3/2-: ubar_alpha Gamma^{alpha mu} u_b with Gamma = v^alpha (l_V1 gamma^mu + l_V2 v^mu + l_V3 v'^mu) + l_V4 g^{alpha mu}
//       - [v^alpha (l_A1 gamma^mu + l_A2 v^mu + l_A3 v'^mu) + l_A4 g^{alpha mu}] gamma_5, Rarita-Schwinger spin sum (eq. (4)
//       of arXiv:2103.08775, lower indices, p = p_c) sum u_beta ubar_alpha = -(p_c + m_c) [g_{beta alpha} - gamma_beta
//       gamma_alpha / 3 - 2 p_beta p_alpha / (3 m_c^2) - (gamma_beta p_alpha - gamma_alpha p_beta) / (3 m_c)].
// The traces equal explicit spinors (Clebsch-Gordan sums for the 3/2) and the helicity amplitudes of app. A of 2105.09330.
// The hadronic tensor H^{mu nu} of Lambda_b(p) -> Lambda_c*(p_c), summed over the spins; the last one is kept, since the
// width integral and the polarisation vary only the lepton momenta.
std::array<std::array<Complex, 4>, 4> const& lambda_c_star_hadronic_tensor(int id_to, Pythia8::Vec4 const& p, Pythia8::Vec4 const& p_c) {
    thread_local int last_id = 0;
    thread_local Pythia8::Vec4 last_p, last_p_c;
    thread_local std::array<std::array<Complex, 4>, 4> hadronic;
    auto same = [](Pythia8::Vec4 const& a, Pythia8::Vec4 const& b) { return a.e() == b.e() && a.px() == b.px() && a.py() == b.py() && a.pz() == b.pz(); };
    if (id_to == last_id && same(p, last_p) && same(p_c, last_p_c)) return hadronic;
    last_id = id_to;
    last_p = p;
    last_p_c = p_c;
    double m_b = p.mCalc(), m_c = p_c.mCalc();
    auto v = p / m_b, v_c = p_c / m_c;
    auto f = lambda_c_star_form_factors(id_to, v * v_c);
    auto baryon_b = slash(p) + Complex(m_b) * one;
    if (std::abs(id_to) == pdg::Lambda_c_2595) {
        std::array<Matrix, 4> left, right;
        auto baryon_c = slash(p_c) + Complex(m_c) * one;
        for (int mu = 0; mu < 4; ++mu) {
            auto current = (Complex(f[0]) * gamma[mu] + Complex(f[1] * component(v, mu) + f[2] * component(v_c, mu)) * one) * gamma5
                           - (Complex(f[3]) * gamma[mu] + Complex(f[4] * component(v, mu) + f[5] * component(v_c, mu)) * one);
            left[mu] = baryon_c * current * baryon_b;
            right[mu] = bar(current);
        }
        for (int mu = 0; mu < 4; ++mu) for (int nu = 0; nu < 4; ++nu) hadronic[mu][nu] = trace(left[mu] * right[nu]);
    } else { // Lambda_c(2625)
        std::array<std::array<Matrix, 4>, 4> current, spin_sum; // [alpha][mu] upper indices; [beta][alpha] lower indices
        for (int alpha = 0; alpha < 4; ++alpha) for (int mu = 0; mu < 4; ++mu) {
            double g = alpha == mu ? metric[mu] : 0., v_alpha = component(v, alpha);
            current[alpha][mu] = Complex(v_alpha) * (Complex(f[0]) * gamma[mu] + Complex(f[1] * component(v, mu) + f[2] * component(v_c, mu)) * one) + Complex(f[3] * g) * one
                                 - (Complex(v_alpha) * (Complex(f[4]) * gamma[mu] + Complex(f[5] * component(v, mu) + f[6] * component(v_c, mu)) * one) + Complex(f[7] * g) * one) * gamma5;
        }
        auto baryon_c = Complex(-1.) * (slash(p_c) + Complex(m_c) * one);
        for (int beta = 0; beta < 4; ++beta) for (int alpha = 0; alpha < 4; ++alpha) {
            double g = alpha == beta ? metric[beta] : 0., p_beta = metric[beta] * component(p_c, beta), p_alpha = metric[alpha] * component(p_c, alpha);
            auto gamma_beta = Complex(metric[beta]) * gamma[beta], gamma_alpha = Complex(metric[alpha]) * gamma[alpha];
            spin_sum[beta][alpha] = baryon_c * (Complex(g - 2. * p_beta * p_alpha / (3. * sqr(m_c))) * one - Complex(1. / 3.) * gamma_beta * gamma_alpha
                                                - Complex(1. / (3. * m_c)) * (Complex(p_alpha) * gamma_beta - Complex(p_beta) * gamma_alpha));
        }
        std::array<std::array<Matrix, 4>, 4> left, right; // [beta][mu]: sum_alpha S_{beta alpha} Gamma^{alpha mu} (p + m_b); bar(Gamma^{beta nu})
        for (int beta = 0; beta < 4; ++beta) for (int mu = 0; mu < 4; ++mu) {
            Matrix sum{};
            for (int alpha = 0; alpha < 4; ++alpha) sum = sum + spin_sum[beta][alpha] * current[alpha][mu];
            left[beta][mu] = sum * baryon_b;
            right[beta][mu] = bar(current[beta][mu]);
        }
        for (int mu = 0; mu < 4; ++mu) for (int nu = 0; nu < 4; ++nu) {
            Complex sum = 0.;
            for (int beta = 0; beta < 4; ++beta) sum += trace(left[beta][mu] * right[beta][nu]);
            hadronic[mu][nu] = sum;
        }
    }
    return hadronic;
}

}

double lambda_c_star_matrix_element(int id_to, Pythia8::Vec4 const& p, Pythia8::Vec4 const& p_c, Pythia8::Vec4 const& k_l, Pythia8::Vec4 const& k_N) {
    if (!is_excited_lambda_c(std::abs(id_to))) {
        warn("lambda_c_star_matrix_element: no Lambda_c* with id", id_to);
        return 0.;
    }
    auto const& hadronic = lambda_c_star_hadronic_tensor(id_to, p, p_c);
    auto leptonic = lepton_trace(k_l, k_N);
    Complex sum = 0.;
    for (int mu = 0; mu < 4; ++mu) for (int nu = 0; nu < 4; ++nu) sum += hadronic[mu][nu] * leptonic[mu][nu];
    return sum.real() / 4.;
}

double lambda_c_star_width(int id_to, double m_b, double m_c, double m_l, double m_N) {
    return baryon_width([id_to](Pythia8::Vec4 const& p, Pythia8::Vec4 const& p_c, Pythia8::Vec4 const& k_l, Pythia8::Vec4 const& k_N) {
        return lambda_c_star_matrix_element(id_to, p, p_c, k_l, k_N);
    }, m_b, m_c, m_l, m_N);
}

double lambda_b_matrix_element(Pythia8::Vec4 const& p, Pythia8::Vec4 const& p_c, Pythia8::Vec4 const& k_l, Pythia8::Vec4 const& k_N) {
    return baryon_matrix_element(lambda_b_form_factors((p - p_c).m2Calc()), p, p_c, k_l, k_N);
}

double lambda_b_proton_matrix_element(Pythia8::Vec4 const& p, Pythia8::Vec4 const& p_to, Pythia8::Vec4 const& k_l, Pythia8::Vec4 const& k_N) {
    return baryon_matrix_element(lambda_b_proton_form_factors((p - p_to).m2Calc()), p, p_to, k_l, k_N);
}

// c -> s emits a W+: the lepton current is [u_N gamma_mu (1 - gamma_5) v_l], that of b -> c with l and N exchanged
double lambda_c_matrix_element(Pythia8::Vec4 const& p, Pythia8::Vec4 const& p_to, Pythia8::Vec4 const& k_l, Pythia8::Vec4 const& k_N) {
    return baryon_matrix_element(lambda_c_form_factors((p - p_to).m2Calc()), p, p_to, k_N, k_l);
}

double lambda_b_width(double m_b, double m_c, double m_l, double m_N) {
    return baryon_width(lambda_b_matrix_element, m_b, m_c, m_l, m_N);
}

double lambda_b_proton_width(double m_b, double m_u, double m_l, double m_N) {
    return baryon_width(lambda_b_proton_matrix_element, m_b, m_u, m_l, m_N);
}

double lambda_c_width(double m_c, double m_s, double m_l, double m_N) {
    return baryon_width(lambda_c_matrix_element, m_c, m_s, m_l, m_N);
}

BaryonResonance::BaryonResonance(Pythia8::Pythia& pythia, Coupling const& neutrino_coupling_, int id_from) :
    Resonance(pythia, neutrino_coupling_, id_from) {}

void BaryonResonance::add_channels() {
    using namespace pdg;
    // b baryons: Lambda_b -> Lambda_c, p (b -> c, u), Lambda_c(2595), Lambda_c(2625); Xi_b -> Xi_c with the Lambda_b ->
    // Lambda_c form factors (flavour SU(3))
    int charmed = idRes == Lambda_b ? Lambda_c : idRes == Xi_b_minus ? Xi_c_0 : idRes == Xi_b_0 ? Xi_c_plus : 0;
    if (charmed) for (auto neutrino : heavy_neutral_leptons()) for (auto lepton : charged_leptons()) {
        particlePtr->addChannel(1, 0., 0, neutrino, lepton, charmed);
        if (idRes == Lambda_b) for (int baryon : {proton, Lambda_c_2595, Lambda_c_2625}) particlePtr->addChannel(1, 0., 0, neutrino, lepton, baryon);
    }
    if (idRes == Lambda_c) for (auto neutrino : heavy_neutral_leptons()) for (auto lepton : {electron, muon})
        particlePtr->addChannel(1, 0., 0, neutrino, -lepton, Lambda);
}

double BaryonResonance::hnl_width(Pythia8::DecayChannel const& channel) {
    int neutrino = std::abs(channel.product(0)), lepton = std::abs(channel.product(1)), baryon = std::abs(channel.product(2));
    double coupling = neutrino_coupling(neutrino, neutrino_of(lepton));
    if (coupling <= 0.) return 0.;
    double m_from = particleDataPtr->m0(idRes), m_to = particleDataPtr->m0(baryon), m_l = particleDataPtr->m0(lepton), m_N = particleDataPtr->m0(neutrino);
    using namespace pdg;
    return sqr(coupSMPtr->GF()) * coupling * (idRes == Lambda_c ? coupSMPtr->V2CKMid(charm, strange) * lambda_c_width(m_from, m_to, m_l, m_N)
                                              : baryon == proton ? coupSMPtr->V2CKMid(up, bottom) * lambda_b_proton_width(m_from, m_to, m_l, m_N)
                                              : is_excited_lambda_c(baryon) ? coupSMPtr->V2CKMid(charm, bottom) * lambda_c_star_width(baryon, m_from, m_to, m_l, m_N)
                                              : coupSMPtr->V2CKMid(charm, bottom) * lambda_b_width(m_from, m_to, m_l, m_N));
}

}
