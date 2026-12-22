#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>

#include "Pythia8/ParticleData.h"

#include "MultiHadrons.hh"
#include "util/math.hh"

namespace hnl {

namespace {

double const m_tau = 1.77693;
double const perturbative = 1.1; // 1 + alpha_s / pi + ..., as qcd_factor() of NeutrinoResonance
double const perturbative_from = 2.; // GeV
std::size_t const groups = 5;

// Branching ratios of tau- -> nu_tau X- [%], PDG 2025
double const br_omega_pi = 1.95;
double const br_3pi_pi0 = 2.74; // pi- pi+ pi- pi0 without omega
double const br_pi_3pi0 = 1.04;
double const br_K_K = 0.1486;
double const br_K_K_pi = 0.1435 + 0.150 + 0.155; // K- K+ pi-, K- K0 pi0, pi- K0 K0bar
double const br_eta_pi_pi0 = 0.139;
double const br_omega_pi_pi0 = 0.41;
double const br_3pi_2pi0 = 0.10; // without omega and eta
double const br_5pi = 0.0775; // 3 pi- 2 pi+
double const br_pi_4pi0 = 0.11;

// 2 (1 - x)^2 (1 + 2 x) with x = s / m_tau^2: the tau width per dx over that of the quarks, 1 for a spectral function of 1
double tau_kinematics(double W) {
    double x = sqr(W / m_tau);
    return x < 1. ? 2. * sqr(1. - x) * (1. + 2. * x) : 0.;
}

// spectral function of tau- -> nu_tau X- with the branching ratio br [%], from its shape: the integral over tau_kinematics() is
// br / (3 S_EW |V_ud|^2 BR(tau -> e nu nu))
template<typename Shape> double normalisation(double br, Shape const& shape) {
    double sum = 0.;
    int const steps = 2000;
    for (int step = 0; step < steps; ++step) {
        double W = m_tau * (step + .5) / steps;
        sum += shape(W) * tau_kinematics(W) * 2. * W / sqr(m_tau) * m_tau / steps;
    }
    return br / 100. / (3. * 1.02 * sqr(0.9743) * 0.1782) / sum;
}

// spectral functions of 4 pi at W = 0.70, 0.75, ..., 2.50 GeV from the cross sections of e+ e- -> 2 pi+ 2 pi- (BaBar,
// arXiv:1201.5677) and pi+ pi- 2 pi0 (BaBar, arXiv:1709.01171), averaged over +-25 MeV, by isospin (CVC), with
// v = s / (4 pi alpha^2) sigma: pi- 3 pi0 has v(2 pi+ 2 pi-) / 2, pi- pi+ pi- pi0 v(2 pi+ 2 pi-) / 2 + v(pi+ pi- 2 pi0)
std::array<double, 37> const cvc_3pi_pi0{0.0000, 0.0000, 0.0001, 0.0006, 0.0013, 0.0096, 0.0235, 0.0433, 0.0660, 0.0935, 0.1256, 0.1653, 0.2116, 0.2618, 0.3152, 0.3728, 0.4065, 0.4035, 0.3873, 0.3732, 0.3427, 0.3079, 0.2573, 0.2118, 0.1875, 0.1781, 0.1800, 0.1804, 0.1675, 0.1586, 0.1528, 0.1319, 0.1222, 0.1142, 0.1019, 0.1020, 0.0959};
std::array<double, 37> const cvc_pi_3pi0{0.0000, 0.0000, 0.0001, 0.0002, 0.0004, 0.0011, 0.0020, 0.0038, 0.0086, 0.0163, 0.0261, 0.0393, 0.0555, 0.0752, 0.0969, 0.1176, 0.1315, 0.1298, 0.1219, 0.1099, 0.0962, 0.0811, 0.0653, 0.0522, 0.0482, 0.0473, 0.0452, 0.0440, 0.0418, 0.0401, 0.0358, 0.0338, 0.0314, 0.0307, 0.0269, 0.0252, 0.0238};

// above the table W^-4: within 20 % of the same data up to 4.4 GeV
double interpolate(std::array<double, 37> const& nodes, double W) {
    double position = (W - 0.70) / 0.05;
    if (position <= 0.) return 0.;
    if (position >= nodes.size() - 1) return nodes.back() * sqr(sqr(2.5 / W));
    auto low = std::size_t(position);
    return nodes[low] * (1. - position + low) + nodes[low + 1] * (position - low);
}

double rise(double W, double W_0, int twice_n) {
    return W > W_0 ? std::pow(1. - sqr(W_0 / W), twice_n / 2.) : 0.;
}

double pions(double W) {
    return interpolate(cvc_3pi_pi0, W);
}

double neutral_pions(double W) {
    return interpolate(cvc_pi_3pi0, W);
}

double kaons(double W) {
    return rise(W, 0.992, 3);
}

double kaons_pion(double W) {
    return rise(W, 1.14, 6);
}

double eta_pions(double W) {
    return rise(W, 0.83, 6);
}

double five_pions(double W) {
    return rise(W, 1.06, 8);
}

// spectral functions of the groups; above tau_data_limit only that of 4 pi is one
std::array<double, groups> exclusive(double W) {
    static std::array<double, groups + 1> const norm{normalisation(br_omega_pi + br_3pi_pi0, pions), normalisation(br_pi_3pi0, neutral_pions),
        normalisation(br_K_K, kaons), normalisation(br_K_K_pi, kaons_pion), normalisation(br_eta_pi_pi0, eta_pions),
        normalisation(br_omega_pi_pi0 + br_3pi_2pi0 + br_5pi + br_pi_4pi0, five_pions)};
    return {norm[0] * pions(W) + norm[1] * neutral_pions(W), norm[2] * kaons(W), norm[3] * kaons_pion(W), norm[4] * eta_pions(W), norm[5] * five_pions(W)};
}

// a state of a group for u dbar: its hadrons, those it has below their masses, and its weight
struct State {
    std::vector<int> resonances, direct;
    double weight;
};

std::vector<State> states(MultiHadrons group, double W) {
    int const pi = 211, pi0 = 111, rho = 213, rho0 = 113, omega = 223, eta = 221, K = 321, K0 = 311, K_star = 323, K_star0 = 313;
    std::vector<int> const four{pi, pi, -pi, pi0}, five{pi, pi, -pi, pi0, pi0};
    switch (group) {
        case MultiHadrons::four_pions : {
            // the two charge states with their own spectra
            static double const charged = normalisation(br_omega_pi + br_3pi_pi0, pions), neutral = normalisation(br_pi_3pi0, neutral_pions);
            double with_omega = br_omega_pi / (br_omega_pi + br_3pi_pi0), weight = charged * pions(W);
            return {{{omega, pi}, four, weight * with_omega}, {{rho0, pi, pi0}, four, weight * (1. - with_omega) / 3.},
                {{rho, pi, -pi}, four, weight * (1. - with_omega) / 3.}, {{-rho, pi, pi}, four, weight * (1. - with_omega) / 3.},
                {{rho, pi0, pi0}, {pi, pi0, pi0, pi0}, neutral * neutral_pions(W)}};
        }
        case MultiHadrons::two_kaons : return {{{K, -K0}, {K, -K0}, 1.}};
        case MultiHadrons::two_kaons_pion : // K+ K- pi+, K+ K0bar pi0 and K0 K0bar pi+ at a third each
            return {{{-K_star0, K}, {K, -K, pi}, 1.}, {{K_star, -K0}, {K0, -K0, pi}, 1.}};
        case MultiHadrons::eta_two_pions : return {{{eta, rho}, {eta, pi, pi0}, 1.}};
        case MultiHadrons::rest : return {{{omega, pi, pi0}, five, br_omega_pi_pi0}, {{rho, rho0, pi0}, five, br_3pi_2pi0},
            {{rho0, pi, pi, -pi}, {pi, pi, pi, -pi, -pi}, br_5pi}, {{rho, pi0, pi0, pi0}, {pi, pi0, pi0, pi0, pi0}, br_pi_4pi0}};
    }
    return {};
}

double momentum(double m, double m_a, double m_b) {
    return std::sqrt(std::max(0., kallen(sqr(m), sqr(m_a), sqr(m_b)))) / (2. * m);
}

// flat n-body phase space at rest (Raubold and Lynch): ordered random invariant masses of the first k + 1 particles, weighted
// with the product of the two-body momenta
std::vector<Pythia8::Vec4> phase_space(Pythia8::Rndm& rndm, double W, std::vector<double> const& masses) {
    std::size_t n = masses.size();
    double kinetic = W - std::accumulate(masses.begin(), masses.end(), 0.);
    double bound = 1., below = 0.;
    for (std::size_t k = 1; k < n; ++k) {
        below += masses[k - 1];
        bound *= momentum(below + masses[k] + kinetic, below, masses[k]);
    }
    std::vector<double> system(n);
    double weight;
    do {
        std::vector<double> random{0., 1.};
        for (std::size_t k = 2; k < n; ++k) random.push_back(rndm.flat());
        std::sort(random.begin(), random.end());
        double sum = 0.;
        for (std::size_t k = 0; k < n; ++k) {
            sum += masses[k];
            system[k] = sum + random[k] * kinetic;
        }
        weight = 1.;
        for (std::size_t k = 1; k < n; ++k) weight *= momentum(system[k], system[k - 1], masses[k]);
    } while (weight < bound * rndm.flat());
    std::vector<Pythia8::Vec4> result(n);
    Pythia8::Vec4 rest(0., 0., 0., W);
    for (std::size_t k = n - 1; k > 0; --k) {
        auto [others, last] = rndm.phaseSpace2(system[k], system[k - 1], masses[k]);
        if (k + 1 < n) {
            others.bst(rest, system[k]);
            last.bst(rest, system[k]);
        }
        result[k] = last;
        rest = others;
    }
    result[0] = rest;
    return result;
}

}

double multi_hadron_spectral_function(double W) {
    auto sum = [](double mass) {
        auto each = exclusive(mass);
        return std::accumulate(each.begin(), each.end(), 0.);
    };
    if (W <= multi_hadron_threshold) return 0.;
    if (W <= tau_data_limit) return sum(W);
    static double const at_limit = sum(tau_data_limit);
    return at_limit + (perturbative - at_limit) * std::min(1., (W - tau_data_limit) / (perturbative_from - tau_data_limit));
}

double multi_hadron_maximum(double W) {
    static std::vector<double> const running = [] {
        std::vector<double> result;
        double max = 0.;
        for (double mass = multi_hadron_threshold; mass < perturbative_from + .01; mass += .005) result.push_back(max = std::max(max, multi_hadron_spectral_function(mass)));
        return result;
    }();
    if (W <= multi_hadron_threshold) return 0.;
    return 1.02 * running[std::min<std::size_t>((W - multi_hadron_threshold) / .005 + 1, running.size() - 1)];
}

double multi_hadron_width(double m_N, double m_l) {
    double range = m_N - m_l - multi_hadron_threshold, x_l = sqr(m_l / m_N), sum = 0.;
    if (range <= 0.) return 0.;
    int const steps = 1000;
    for (int step = 0; step < steps; ++step) {
        double W = multi_hadron_threshold + range * (step + .5) / steps, x = sqr(W / m_N);
        double kinematics = 2. * std::sqrt(std::max(0., kallen(1., x, x_l))) * (sqr(1. - x_l) + x * (1. + x_l) - 2. * sqr(x));
        sum += kinematics * multi_hadron_spectral_function(W) * 2. * W / sqr(m_N);
    }
    return sum * range / steps;
}

std::vector<double> multi_hadron_probabilities(double W, double power) {
    double sum = multi_hadron_spectral_function(W);
    std::vector<double> result(groups);
    if (sum <= 0.) return result;
    auto each = exclusive(std::min(W, tau_data_limit));
    double scale = 1. / sum;
    if (W > tau_data_limit) scale = std::pow(tau_data_limit / W, power) / multi_hadron_spectral_function(tau_data_limit);
    for (std::size_t group = 1; group + 1 < groups; ++group) result[group] = each[group] * scale;
    result.front() = exclusive(W).front() / sum;
    result.back() = std::max(0., 1. - std::accumulate(result.begin(), result.end() - 1, 0.)); // max: rounding
    return result;
}

bool string_state_allowed(std::vector<int> const& hadrons) {
    int pi = 0, K = 0, eta = 0, eta_prime = 0, other = 0;
    for (int id : hadrons) switch (std::abs(id)) {
        case 22 : case 11 : case 13 : break; // from the shower
        case 111 : case 211 : ++pi; break;
        case 113 : case 213 : pi += 2; break;
        case 223 : pi += 3; break;
        case 311 : case 321 : case 130 : case 310 : ++K; break;
        case 313 : case 323 : ++K; ++pi; break;
        case 333 : K += 2; break;
        case 221 : ++eta; break;
        case 331 : ++eta_prime; break;
        default : ++other;
    }
    if (other > 0) return true;
    if (eta_prime > 0) return eta_prime + eta > 1 || K > 0 || pi > 1;
    if (K == 0 && eta == 0) return pi > 4;
    if (K == 0 && eta == 1) return pi > 2;
    if (K == 2 && eta == 0) return pi > 1;
    return true;
}

Hadrons multi_hadrons(Pythia8::ParticleData& particle_data, Pythia8::Rndm& rndm, MultiHadrons group, double W, int sign) {
    auto const all = states(group, W);
    double left = rndm.flat() * std::accumulate(all.begin(), all.end(), 0., [](double sum, State const& state) { return sum + state.weight; });
    std::size_t picked = 0;
    while (picked + 1 < all.size() && (left -= all[picked].weight) > 0.) ++picked;
    Hadrons result;
    auto fits = [&](std::vector<int> const& ids) {
        result = Hadrons();
        for (int id : ids) {
            result.ids.push_back(sign < 0 && particle_data.hasAnti(id) ? -id : id);
            result.masses.push_back(particle_data.mSel(id));
        }
        return std::accumulate(result.masses.begin(), result.masses.end(), 0.) < W;
    };
    bool success = false;
    for (int tries = 0; tries < 20 && !success; ++tries) success = fits(all[picked].resonances);
    if (!success && !fits(all[picked].direct)) return Hadrons();
    result.momenta = phase_space(rndm, W, result.masses);
    return result;
}

}
