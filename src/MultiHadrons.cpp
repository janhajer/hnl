#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>

#include "Pythia8/ParticleData.h"

#include "MultiHadrons.hh"
#include "id.hh"
#include "util/math.hh"

namespace hnl {

namespace {

double const m_tau = 1.77693;
double const perturbative = 1.1; // 1 + alpha_s / pi + ..., as qcd_factor() of NeutrinoResonance
double const perturbative_from = 2.; // GeV
std::size_t const groups = 6;
double const sin2 = 0.2312; // sin^2 theta_W, default of Pythia

// strength of the currents in the spectral function: the isovector current of the light quarks and the strange one
double const light_vector = sqr(1. - 2. * sin2) / 2., light_axial = .5;
double const strange_vector = sqr(1. - 4. / 3. * sin2) / 4., strange_axial = .25;

// axial part of tau -> K Kbar pi nu (ALEPH, arXiv:0803.0979: 0.833 +- 0.024; the isovector e+ e- -> K* Kbar of BaBar gives 0.8 - 0.9)
double const axial_kaons_pion = 0.83;

// f_1(1420), PDG 2025, with the decay constant f_a1 f_phi / f_rho = 0.2839 / 1.23 * 0.2295 / 0.209 of decay_constant()
double const m_f1 = 1.4284, width_f1 = 0.0567, f_f1 = 0.2535;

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

// vector spectral functions of s sbar (1/2 for free quarks, 4.5 R / 3) at W = 1.35, 1.40, ..., 2.50 GeV from the cross sections of BaBar,
// averaged over +-25 MeV: e+ e- -> K* Kbar + c.c. with isospin 0 and phi eta (arXiv:0710.4451), phi pi+ pi- times 3/2 for phi pi0 pi0
// (arXiv:1103.3001)
std::array<double, 24> const isoscalar_kaons_pion{0.0000, 0.0427, 0.0628, 0.0659, 0.1792, 0.3263, 0.3945, 0.4058, 0.2592, 0.1905, 0.0786, 0.0814, 0.0729, 0.0508, 0.0327, 0.0434, 0.0671, 0.0301, 0.0105, 0.0411, 0.0143, 0.0179, 0.0249, 0.0227};
std::array<double, 24> const phi_and_eta{0.0000, 0.0000, 0.0000, 0.0000, 0.0046, 0.0212, 0.1039, 0.1460, 0.1088, 0.0778, 0.0548, 0.0471, 0.0560, 0.0363, 0.0281, 0.0324, 0.0386, 0.0196, 0.0143, 0.0178, 0.0213, 0.0060, 0.0031, 0.0130};
std::array<double, 24> const phi_two_pions{0.0000, 0.0000, 0.0000, 0.0035, 0.0068, 0.0179, 0.0342, 0.0401, 0.0432, 0.0344, 0.0288, 0.0295, 0.0296, 0.0357, 0.0381, 0.0474, 0.0503, 0.0339, 0.0190, 0.0178, 0.0193, 0.0164, 0.0171, 0.0130};

// linear between the nodes, the last one at 2.50 GeV; above W^-4: for 4 pi within 20 % of the same data up to 4.4 GeV
template<std::size_t size> double interpolate(std::array<double, size> const& nodes, double W) {
    double position = (W - 2.5) / 0.05 + nodes.size() - 1;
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
    static std::array<double, groups> const norm{normalisation(br_omega_pi + br_3pi_pi0, pions), normalisation(br_pi_3pi0, neutral_pions),
        normalisation(br_K_K, kaons), normalisation(br_K_K_pi, kaons_pion), normalisation(br_eta_pi_pi0, eta_pions),
        normalisation(br_omega_pi_pi0 + br_3pi_2pi0 + br_5pi + br_pi_4pi0, five_pions)};
    return {norm[0] * pions(W) + norm[1] * neutral_pions(W), norm[2] * kaons(W), norm[3] * kaons_pion(W), norm[4] * eta_pions(W), 0., norm[5] * five_pions(W)};
}

// the vector and axial parts of the same for the light neutral current, with its couplings
std::array<double, groups> exclusive_vector(double W) {
    auto each = exclusive(W);
    each[2] *= 1. - axial_kaons_pion;
    each[5] = 0.;
    for (auto& value : each) value *= light_vector;
    return each;
}

std::array<double, groups> exclusive_axial(double W) {
    auto each = exclusive(W);
    return {0., 0., light_axial * axial_kaons_pion * each[2], 0., 0., light_axial * each[5]};
}

// The strange current. The axial spectral function of a narrow meson has the area 2 pi^2 f^2 (1/2 for free quarks), as the rho in
// tau decays
std::array<double, groups> exclusive_strange(double W) {
    if (W <= multi_hadron_threshold(Current::strange)) return {};
    double f1 = 2. * M_PI * sqr(f_f1) * m_f1 * width_f1 / (sqr(sqr(W) - sqr(m_f1)) + sqr(m_f1 * width_f1));
    double kaons_pion = interpolate(isoscalar_kaons_pion, W), eta = interpolate(phi_and_eta, W), pions = interpolate(phi_two_pions, W);
    auto rise = [&](double until) { return std::clamp((W - 1.6) / (until - 1.6), 0., 1.); };
    double others = pions + rise(1.85) * std::max(0., perturbative / 2. - kaons_pion - eta - pions);
    return {0., 0., strange_vector * kaons_pion + strange_axial * f1, 0., strange_vector * eta, strange_vector * others + strange_axial * rise(2.) * perturbative / 2.};
}

double total(std::array<double, groups> const& each) {
    return std::accumulate(each.begin(), each.end(), 0.);
}

// the sum of the exclusive ones up to tau_data_limit, from there linear to the perturbative value
template<typename Exclusive> double extrapolate(double W, double value, Exclusive const& each) {
    if (W <= tau_data_limit) return total(each(W));
    double at_limit = total(each(tau_data_limit));
    return at_limit + (value - at_limit) * std::min(1., (W - tau_data_limit) / (perturbative_from - tau_data_limit));
}

// a state of a group: its hadrons, those it has below their masses, and its weight
struct State {
    std::vector<int> resonances, direct;
    double weight;
};

// The neutral states: 4 pi from the vector current with the isospin relations of the tables, omega pi0 as omega pi- of tau decays; K* Kbar
// equally in its four charge states; K_S K_L as the charge conjugation of the photon requires
std::vector<State> neutral_states(MultiHadrons group, double W, Current current) {
    using namespace pdg;
    std::vector<int> const mixed{pi_plus, -pi_plus, pi_0, pi_0}, five{pi_plus, pi_plus, -pi_plus, -pi_plus, pi_0};
    switch (group) {
        case MultiHadrons::four_pions : {
            static double const charged = normalisation(br_omega_pi + br_3pi_pi0, pions), neutral = normalisation(br_pi_3pi0, neutral_pions);
            // v(2 pi+ 2 pi-) = 2 v(pi- 3 pi0), v(pi+ pi- 2 pi0) = v(pi- pi+ pi- pi0) - v(pi- 3 pi0)
            double with_omega = br_omega_pi / (br_omega_pi + br_3pi_pi0) * charged * pions(W);
            double others = std::max(0., charged * pions(W) - neutral * neutral_pions(W) - with_omega);
            return {{{omega, pi_0}, mixed, with_omega}, {{rho_plus, -pi_plus, pi_0}, mixed, others / 2.}, {{-rho_plus, pi_plus, pi_0}, mixed, others / 2.},
                {{rho_0, pi_plus, -pi_plus}, {pi_plus, pi_plus, -pi_plus, -pi_plus}, 2. * neutral * neutral_pions(W)}};
        }
        case MultiHadrons::two_kaons : return {{{K_plus, -K_plus}, {K_plus, -K_plus}, 1.}, {{K_S, K_L}, {K_S, K_L}, 1.}};
        case MultiHadrons::two_kaons_pion : // K+ K- pi0 and K0 K0bar pi0 at a sixth, K0 K- pi+ and its conjugate at a third each
            return {{{K_star_plus, -K_plus}, {-K_0, K_plus, -pi_plus}, 1.}, {{-K_star_plus, K_plus}, {K_0, -K_plus, pi_plus}, 1.}, {{K_star_0, -K_0}, {K_plus, -K_plus, pi_0}, 1.}, {{-K_star_0, K_0}, {K_0, -K_0, pi_0}, 1.}};
        case MultiHadrons::eta_two_pions : return {{{eta, rho_0}, {eta, pi_plus, -pi_plus}, 1.}};
        case MultiHadrons::phi_eta : return {{{phi, eta}, {phi, eta}, 1.}};
        case MultiHadrons::rest : break;
    }
    if (current == Current::strange) {
        if (W <= tau_data_limit) return {{{phi, pi_plus, -pi_plus}, {phi, pi_plus, -pi_plus}, 2.}, {{phi, pi_0, pi_0}, {phi, pi_0, pi_0}, 1.}};
        return {{{K_star_0, -K_plus, pi_plus}, {K_plus, -K_plus, pi_plus, -pi_plus}, 1.}, {{-K_star_0, K_plus, -pi_plus}, {K_plus, -K_plus, pi_plus, -pi_plus}, 1.}, {{K_star_plus, -K_0, -pi_plus}, {K_0, -K_0, pi_plus, -pi_plus}, 1.},
            {{-K_star_plus, K_0, pi_plus}, {K_0, -K_0, pi_plus, -pi_plus}, 1.}, {{K_star_plus, -K_plus, pi_0}, {K_plus, -K_plus, pi_0, pi_0}, .5}, {{-K_star_plus, K_plus, pi_0}, {K_plus, -K_plus, pi_0, pi_0}, .5},
            {{K_star_0, -K_0, pi_0}, {K_0, -K_0, pi_0, pi_0}, .5}, {{-K_star_0, K_0, pi_0}, {K_0, -K_0, pi_0, pi_0}, .5}};
    }
    double without_omega = (br_3pi_2pi0 + br_5pi + br_pi_4pi0) / 4.; // equal shares: not fixed by isospin
    std::vector<int> const neutral_five{pi_plus, -pi_plus, pi_0, pi_0, pi_0};
    return {{{omega, pi_plus, -pi_plus}, five, br_omega_pi_pi0}, {{rho_plus, -pi_plus, -pi_plus, pi_plus}, five, without_omega}, {{-rho_plus, pi_plus, pi_plus, -pi_plus}, five, without_omega},
        {{rho_plus, -pi_plus, pi_0, pi_0}, neutral_five, without_omega}, {{-rho_plus, pi_plus, pi_0, pi_0}, neutral_five, without_omega}};
}

std::vector<State> states(MultiHadrons group, double W, Current current) {
    if (current != Current::charged) return neutral_states(group, W, current);
    using namespace pdg;
    std::vector<int> const four{pi_plus, pi_plus, -pi_plus, pi_0}, five{pi_plus, pi_plus, -pi_plus, pi_0, pi_0};
    switch (group) {
        case MultiHadrons::four_pions : {
            // the two charge states with their own spectra
            static double const charged = normalisation(br_omega_pi + br_3pi_pi0, pions), neutral = normalisation(br_pi_3pi0, neutral_pions);
            double with_omega = br_omega_pi / (br_omega_pi + br_3pi_pi0), weight = charged * pions(W);
            return {{{omega, pi_plus}, four, weight * with_omega}, {{rho_0, pi_plus, pi_0}, four, weight * (1. - with_omega) / 3.},
                {{rho_plus, pi_plus, -pi_plus}, four, weight * (1. - with_omega) / 3.}, {{-rho_plus, pi_plus, pi_plus}, four, weight * (1. - with_omega) / 3.},
                {{rho_plus, pi_0, pi_0}, {pi_plus, pi_0, pi_0, pi_0}, neutral * neutral_pions(W)}};
        }
        case MultiHadrons::two_kaons : return {{{K_plus, -K_0}, {K_plus, -K_0}, 1.}};
        case MultiHadrons::two_kaons_pion : // K+ K- pi+, K+ K0bar pi0 and K0 K0bar pi+ at a third each
            return {{{-K_star_0, K_plus}, {K_plus, -K_plus, pi_plus}, 1.}, {{K_star_plus, -K_0}, {K_0, -K_0, pi_plus}, 1.}};
        case MultiHadrons::eta_two_pions : return {{{eta, rho_plus}, {eta, pi_plus, pi_0}, 1.}};
        case MultiHadrons::phi_eta : return {}; // neutral only
        case MultiHadrons::rest : return {{{omega, pi_plus, pi_0}, five, br_omega_pi_pi0}, {{rho_plus, rho_0, pi_0}, five, br_3pi_2pi0},
            {{rho_0, pi_plus, pi_plus, -pi_plus}, {pi_plus, pi_plus, pi_plus, -pi_plus, -pi_plus}, br_5pi}, {{rho_plus, pi_0, pi_0, pi_0}, {pi_plus, pi_0, pi_0, pi_0, pi_0}, br_pi_4pi0}};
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

double multi_hadron_threshold(Current current) {
    return current == Current::strange ? 1.14 : 0.70;
}

double multi_hadron_spectral_function(double W, Current current) {
    if (W <= multi_hadron_threshold(current)) return 0.;
    switch (current) {
        case Current::charged : return extrapolate(W, perturbative, exclusive);
        case Current::light : return extrapolate(W, light_vector * perturbative / 2., exclusive_vector) + extrapolate(W, light_axial * perturbative / 2., exclusive_axial);
        case Current::strange : return total(exclusive_strange(W));
    }
    return 0.;
}

double multi_hadron_maximum(double W, Current current) {
    double const threshold = multi_hadron_threshold(current);
    auto tabulate = [](Current which) {
        std::vector<double> result;
        double max = 0.;
        for (double mass = multi_hadron_threshold(which); mass < perturbative_from + .01; mass += .005) result.push_back(max = std::max(max, multi_hadron_spectral_function(mass, which)));
        return result;
    };
    static std::array<std::vector<double>, 3> const tables{tabulate(Current::charged), tabulate(Current::light), tabulate(Current::strange)};
    if (W <= threshold) return 0.;
    auto const& running = tables[std::size_t(current)];
    return 1.02 * running[std::min<std::size_t>((W - threshold) / .005 + 1, running.size() - 1)];
}

double multi_hadron_width(double m_N, double m_l, Current current) {
    double const threshold = multi_hadron_threshold(current);
    double range = m_N - m_l - threshold, x_l = sqr(m_l / m_N), sum = 0.;
    if (range <= 0.) return 0.;
    int const steps = 1000;
    for (int step = 0; step < steps; ++step) {
        double W = threshold + range * (step + .5) / steps, x = sqr(W / m_N);
        double kinematics = 2. * std::sqrt(std::max(0., kallen(1., x, x_l))) * (sqr(1. - x_l) + x * (1. + x_l) - 2. * sqr(x));
        sum += kinematics * multi_hadron_spectral_function(W, current) * 2. * W / sqr(m_N);
    }
    return sum * range / steps;
}

std::vector<double> multi_hadron_probabilities(double W, double power, Current current) {
    double sum = multi_hadron_spectral_function(W, current);
    std::vector<double> result(groups);
    if (sum <= 0.) return result;
    if (current == Current::strange) {
        auto each = exclusive_strange(W);
        for (std::size_t group = 0; group < groups; ++group) result[group] = each[group] / sum;
        return result;
    }
    auto exclusives = [current](double mass) {
        if (current == Current::charged) return exclusive(mass);
        auto each = exclusive_vector(mass), axial = exclusive_axial(mass);
        for (std::size_t group = 0; group < groups; ++group) each[group] += axial[group];
        return each;
    };
    auto each = exclusives(std::min(W, tau_data_limit));
    double scale = 1. / sum;
    if (W > tau_data_limit) scale = std::pow(tau_data_limit / W, power) / multi_hadron_spectral_function(tau_data_limit, current);
    for (std::size_t group = 1; group + 1 < groups; ++group) result[group] = each[group] * scale;
    result.front() = exclusives(W).front() / sum;
    result.back() = std::max(0., 1. - std::accumulate(result.begin(), result.end() - 1, 0.)); // max: rounding
    return result;
}

bool string_state_allowed(std::vector<int> const& hadrons, Current current) {
    int pi = 0, K = 0, eta = 0, eta_prime = 0, other = 0, isovectors = 0, kaons = 0;
    for (int id : hadrons) switch (std::abs(id)) {
        case pdg::photon : case pdg::electron : case pdg::muon : break; // from the shower
        case pdg::pi_0 : case pdg::pi_plus : ++pi; ++isovectors; break;
        case pdg::rho_0 : case pdg::rho_plus : pi += 2; ++isovectors; break;
        case pdg::omega : pi += 3; break;
        case pdg::K_0 : case pdg::K_plus : case pdg::K_L : case pdg::K_S : ++K; ++kaons; break;
        case pdg::K_star_0 : case pdg::K_star_plus : ++K; ++pi; ++kaons; break;
        case pdg::phi : K += 2; break;
        case pdg::eta : ++eta; break;
        case pdg::eta_prime : ++eta_prime; break;
        default : ++other;
    }
    if (other > 0) return true;
    if (current == Current::light && kaons == 0 && isovectors == 0) return false; // eta omega, omega omega: isospin 0
    if (current == Current::strange && kaons == 0 && isovectors == 1) return false; // phi rho0: isospin 1
    if (current != Current::charged) {
        if (K == 0 && pi + eta + eta_prime == 2) return false; // pi+ pi-, the rho, or forbidden
        if (K == 2 && pi == 0 && eta + eta_prime == 1) return false; // phi eta and little K Kbar eta
    }
    if (eta_prime > 0) return eta_prime + eta > 1 || K > 0 || pi > 1;
    if (K == 0 && eta == 0) return pi > 4;
    if (K == 0 && eta == 1) return pi > 2;
    if (K == 2 && eta == 0) return pi > 1;
    return true;
}

Hadrons multi_hadrons(Pythia8::ParticleData& particle_data, Pythia8::Rndm& rndm, MultiHadrons group, double W, int sign, Current current) {
    auto const all = states(group, W, current);
    if (all.empty()) return Hadrons();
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
