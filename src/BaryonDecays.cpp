#include "PhysicsInputs.hh"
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

double kallen(double a, double b, double c) {
    return sqr(a) + sqr(b) + sqr(c) - 2. * a * b - 2. * a * c - 2. * b * c;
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

// sum over spins of |M|^2 / (G_F^2 |V|^2 |U|^2) for B(p) -> B'(p_c) a(k_a) b(k_b), M = G_F / sqrt(2) V U <B'|J^mu|B>
// [u_a gamma_mu (1 - gamma_5) v_b], averaged over the spin of B; form factors at q2 = (p - p_c)^2
double baryon_matrix_element(std::array<double, 6> const& form_factors, Pythia8::Vec4 const& p, Pythia8::Vec4 const& p_c, Pythia8::Vec4 const& k_l, Pythia8::Vec4 const& k_N) {
    double m_b = p.mCalc(), m_c = p_c.mCalc(), m_l = k_l.mCalc(), m_N = k_N.mCalc();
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
    auto lepton = slash(k_l) + Complex(m_l) * one;
    auto neutrino = (one - gamma5) * (slash(k_N) - Complex(m_N) * one) * (one + gamma5);
    std::array<Matrix, 4> left, right;
    for (int mu = 0; mu < 4; ++mu) {
        left[mu] = baryon_c * current[mu] * baryon_b;
        right[mu] = bar(current[mu]);
    }
    Complex sum = 0.;
    for (int mu = 0; mu < 4; ++mu) for (int nu = 0; nu < 4; ++nu) {
        auto hadronic = trace(left[mu] * right[nu]);
        auto leptonic = trace(lepton * gamma[mu] * neutrino * gamma[nu]) * metric[mu] * metric[nu]; // lower indices
        sum += hadronic * leptonic;
    }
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

BaryonResonance::BaryonResonance(Pythia8::Pythia& pythia, std::function<double (int id_heavy, int id_light)> const& neutrino_coupling_, int id_from) :
    neutrino_coupling(neutrino_coupling_) {
    set_physics_inputs(pythia);
    initBasic(id_from);
    particlePtr = pythia.particleData.particleDataEntryPtr(idRes);
    tau0_sm = particlePtr->tau0();
}

bool BaryonResonance::init(Pythia8::Info* infoPtrIn) {
    sum = 0.;
    if (!ResonanceWidths::init(infoPtrIn)) return false;
    // as MesonResonance: width SM plus HNL channels, the channels open for the particle add up to one
    double width = tau_to_Gamma(tau0_sm) + sum;
    particlePtr->rescaleBR(particlePtr->mWidth() / width);
    particlePtr->setMWidth(width, false);
    particlePtr->setTau0(Gamma_to_tau(width));
    return true;
}

bool BaryonResonance::initBSM() {
    particlePtr->setTau0(tau0_sm); // the previous init() has changed it
    particlePtr->setMWidth(tau_to_Gamma(tau0_sm));
    particlePtr->setIsResonance(false);
    particlePtr->setMayDecay(true);
    return true;
}

bool BaryonResonance::allowCalc() {
    if (channels_added) return true; // init() runs in the constructor of Pythia's resonance list and in pythia.init()
    using namespace pdg;
    // b baryons: Lambda_b -> Lambda_c, p (b -> c, u), Xi_b -> Xi_c with the Lambda_b -> Lambda_c form factors (flavour SU(3))
    int charmed = idRes == Lambda_b ? Lambda_c : idRes == Xi_b_minus ? Xi_c_0 : idRes == Xi_b_0 ? Xi_c_plus : 0;
    if (charmed) for (auto neutrino : heavy_neutral_leptons()) for (auto lepton : charge_leptons()) {
        particlePtr->addChannel(1, 0., 0, neutrino, lepton, charmed);
        if (idRes == Lambda_b) particlePtr->addChannel(1, 0., 0, neutrino, lepton, proton);
    }
    if (idRes == Lambda_c) for (auto neutrino : heavy_neutral_leptons()) for (auto lepton : {electron, muon})
        particlePtr->addChannel(1, 0., 0, neutrino, -lepton, Lambda);
    channels_added = true;
    return true;
}

void BaryonResonance::calcWidth(bool) {
    auto const& channel = particlePtr->channel(iChannel);
    if (!has_neutrino(channel)) { // SM channel, keeps its width
        widNow = GammaRes * channel.bRatio();
        return;
    }
    int neutrino = std::abs(channel.product(0)), lepton = std::abs(channel.product(1)), baryon = std::abs(channel.product(2));
    double coupling = neutrino_coupling(neutrino, neutrino_of(lepton));
    widNow = 0.;
    if (coupling <= 0.) return;
    double m_from = particleDataPtr->m0(idRes), m_to = particleDataPtr->m0(baryon), m_l = particleDataPtr->m0(lepton), m_N = particleDataPtr->m0(neutrino);
    using namespace pdg;
    widNow = sqr(coupSMPtr->GF()) * coupling * (idRes == Lambda_c ? coupSMPtr->V2CKMid(charm, strange) * lambda_c_width(m_from, m_to, m_l, m_N)
                                              : baryon == proton ? coupSMPtr->V2CKMid(up, bottom) * lambda_b_proton_width(m_from, m_to, m_l, m_N)
                                              : coupSMPtr->V2CKMid(charm, bottom) * lambda_b_width(m_from, m_to, m_l, m_N));
    sum += widNow;
}

}
