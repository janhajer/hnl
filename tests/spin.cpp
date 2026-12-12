// Spin correlation between the production and the decay of the HNL (NeutrinoDecays.hh, MesonDecays): the polarisation of
// the HNL from two-body decays against the helicity amplitudes, the muon of N -> mu pi in B0 -> D- mu+ N against the
// polarisation of the production (Dirac, Majorana per charge), the positron of N -> mu e nu and the neutrino of N -> nu pi0,
// the rho and K* of N -> l V and nu V0 with the vector current (also below m_l + m_V) and their widths against a Dalitz
// integral of the current and the tau decays, the polarisation of every production, the three-lepton decays (W + Z +
// interference) against their widths and an independent calculation, the HNL decays that keep their branching ratios,
// the quark channels (lepton angle against its analysing power, fragmentation, chiral couplings of the Z), the decays of
// the other spin-one mesons from HNLs against the polarisation sum of the chain, the helicity pol() of an HNL from a
// particle gun, and the tau of tau -> N X with the polarisation of its production (P -> tau nu, semileptonic b decays)
// in its decay and in that of the HNL.

#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <tuple>
#include <vector>

#include <boost/math/quadrature/gauss_kronrod.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "Pythia8/Pythia.h"

#include "MesonDecays.hh"
#include "MultiHadrons.hh"
#include "PhysicsInputs.hh"
#include "ResonanceWidths.hh"
#include "TauResonance.hh"
#include "id.hh"
#include "parents.hh"
#include "pythia.hh"

using Catch::Matchers::WithinAbs;

namespace {

using namespace hnl::pdg;

int const hnl_id = N_tau; // mixing with nu_mu and nu_tau, so that tau -> N pi and N -> mu pi both exist

std::multiset<int> products(Pythia8::DecayChannel const& channel) {
    std::multiset<int> result;
    for (int i = 0; i < channel.multiplicity(); ++i) result.insert(channel.product(i));
    return result;
}

// Pythia with the HNL (mass m_N, |U_mu|^2 = |U_tau|^2 = 1e-6) and one parent whose only open channel is `production`
// (products of the particle), and MesonDecays. The HNL decays into `decays` (all channels if empty), or not at all. With
// `tau_decay` (products of tau-) the parent decays into a tau, which decays only into that HNL channel; then only the tau
// has HNL channels and MesonDecays handles only the tau (as the plugin with HNL:flavour = tau). `spin`: hnl_spin.
struct Chain {
    Chain(int parent_, std::multiset<int> const& production, double m_N, bool majorana, std::vector<std::multiset<int>> const& decays_, bool hnl_decays = true, int seed = 1,
          std::multiset<int> const& tau_decay = {}, bool spin = true) :
        parent(parent_), pythia(hnl::xml_dir(), false) {
        hnl::set_pythia_quiet(pythia);
        pythia.readString("Print:quiet = on");
        pythia.readString("ProcessLevel:all = off");
        pythia.readString("ResonanceWidths:minWidth = 1E-30");
        pythia.readString("ParticleDecays:mixB = off");
        pythia.readString("Random:setSeed = on");
        pythia.readString("Random:seed = " + std::to_string(seed));
        for (int id : {pi_plus, pi_0, K_plus, D_plus, D_star_plus, Lambda_c, Lambda, muon, tau, rho_plus}) if (id != std::abs(parent)) pythia.particleData.mayDecay(id, false);
        auto coupling = hnl::mixing(hnl_id, 0., 1e-6, 1e-6);
        pythia.addResonancePtr(std::make_shared<hnl::NeutrinoResonance>(pythia, coupling, m_N, hnl_id, majorana));
        std::vector<int> handled{std::abs(parent)};
        if (!tau_decay.empty()) {
            handled = {tau};
            pythia.particleData.mayDecay(tau, true);
        }
        for (int id : handled) hnl::add_hnl_channels(pythia, coupling, id);
        decays = std::make_shared<hnl::MesonDecays>(pythia, handled);
        decays->hnl_spin = spin;
        pythia.setDecayPtr(decays);
        REQUIRE(pythia.init());
        if (!tau_decay.empty()) hnl::for_each(*pythia.particleData.particleDataEntryPtr(tau), [&](Pythia8::DecayChannel& channel) {
            channel.onMode(products(channel) == tau_decay ? 1 : 0);
        });
        int open = 0;
        hnl::for_each(*pythia.particleData.particleDataEntryPtr(std::abs(parent)), [&](Pythia8::DecayChannel& channel) {
            channel.onMode(products(channel) == production ? 1 : 0);
            if (channel.onMode() == 1 && channel.bRatio() > 0.) ++open;
        });
        REQUIRE(open >= 1); // Pythia lists some partonic channels twice (Xi_b, Omega_b -> nubar tau c qq)
        pythia.particleData.mayDecay(hnl_id, hnl_decays);
        if (!decays_.empty()) hnl::for_each(*pythia.particleData.particleDataEntryPtr(hnl_id), [&](Pythia8::DecayChannel& channel) {
            channel.onMode(0);
            for (auto const& wanted : decays_) if (products(channel) == wanted) channel.onMode(1);
        });
    }
    // one parent with momentum p along (1, 2, 2) / 3; the line of the HNL (0 if none)
    int next(double p = 0.) {
        double m = pythia.particleData.m0(parent);
        pythia.event.reset();
        pythia.event.append(parent, 1, 0, 0, p / 3., 2. * p / 3., 2. * p / 3., std::sqrt(p * p + m * m), m);
        if (!pythia.next()) return 0;
        for (int line = 0; line < pythia.event.size(); ++line) if (pythia.event[line].idAbs() == hnl_id) return line;
        return 0;
    }
    int parent;
    Pythia8::Pythia pythia;
    std::shared_ptr<hnl::MesonDecays> decays;
};

// v in the rest frame of the HNL reached from the rest frame of its mother, and the HNL direction in the latter (t = 0)
std::pair<Pythia8::Vec4, Pythia8::Vec4> in_hnl_frame(Pythia8::Event const& event, int line, Pythia8::Vec4 v) {
    auto const& mother = event[event[line].mother1()];
    auto k = event[line].p();
    for (auto* x : {&v, &k}) x->bstback(mother.p(), mother.m());
    v.bstback(k, event[line].m());
    return {v, Pythia8::Vec4(k.px(), k.py(), k.pz(), 0.) / k.pAbs()};
}

// helicity of the HNL in the rest frame of its mother: the polarisation along its direction there
double helicity(Pythia8::Event const& event, int line, Pythia8::Vec4 const& s) {
    auto [s_rest, z] = in_hnl_frame(event, line, s);
    return s_rest.px() * z.px() + s_rest.py() * z.py() + s_rest.pz() * z.pz();
}

double kallen(double a, double b, double c) {
    return a * a + b * b + c * c - 2. * (a * b + a * c + b * c);
}

// analysing power of N -> l- P+, dGamma / dcos = (1 + alpha P cos) / 2 with cos the angle of l- to the spin
double analysing_power(double m_N, double m_l, double m_P) {
    double l2 = m_l * m_l, N2 = m_N * m_N, P2 = m_P * m_P;
    return - (N2 - l2) * std::sqrt(kallen(N2, l2, P2)) / ((N2 - l2) * (N2 - l2) - P2 * (N2 + l2));
}

// analysing power of N -> l V for a V of mass m_V summed over its polarisations (or its decay angles): |M|^2 ~ k_l k +
// 2 (k_l q)(k q) / m_V^2 with k = k_N - m_N s and q = k_N - k_l, so dGamma / dcos = (1 + alpha P cos) / 2
double vector_analysing_power(double m_N, double m_l, double m_V) {
    double N2 = m_N * m_N, l2 = m_l * m_l, V2 = m_V * m_V, l_q = (N2 - l2 - V2) / 2.;
    double p = std::sqrt(kallen(N2, l2, V2)) / (2. * m_N), E_l = (N2 + l2 - V2) / (2. * m_N), E_V = (N2 - l2 + V2) / (2. * m_N);
    return p * (1. - 2. * l_q / V2) / (E_l + 2. * l_q * E_V / V2);
}

// analysing power of the lepton in N -> l- u dbar, or of the neutrino in nu q qbar, with the hadronic mass W of the data: vector_analysing_power() over
// dGamma / ds ~ p_l (s k_l k_N + 2 (k_l q)(k_N q)) rho(s), the transverse current of massless quarks times the spectral function
double multi_hadron_analysing_power(double m_N, double m_l, hnl::Current current = hnl::Current::charged) {
    double N2 = m_N * m_N, l2 = m_l * m_l, low = hnl::multi_hadron_threshold(current), high = m_N - m_l, sum = 0., weighted = 0.;
    int const steps = 20000;
    for (int step = 0; step < steps; ++step) {
        double W = low + (high - low) * (step + .5) / steps, s = W * W;
        double weight = W * std::sqrt(kallen(N2, l2, s)) * (s * (N2 + l2 - s) / 2. + (N2 - l2 - s) * (N2 - l2 + s) / 2.) * hnl::multi_hadron_spectral_function(W, current);
        sum += weight;
        weighted += weight * vector_analysing_power(m_N, m_l, W);
    }
    return weighted / sum;
}

// analysing power of the HNL direction in tau- -> N h at rest, dGamma / dcos = (1 + alpha P cos) / 2 (cos: HNL against the
// spin; the opposite for tau+). From the trace, |M|^2 = A + B cos: pseudoscalar A = m (2 E_h K - m_h^2 E_N), B = -m p (m^2 -
// m_N^2), K = (m^2 - m_N^2 - m_h^2) / 2; vector summed over its polarisations A = m E_N + 2 m E_h (m E_N - m_N^2) / m_h^2,
// B = m p (1 - 2 (m E_N - m_N^2) / m_h^2)
double tau_analysing_power(bool vector, double m, double m_N, double m_h) {
    double p = std::sqrt(kallen(m * m, m_N * m_N, m_h * m_h)) / (2. * m), E_N = std::sqrt(p * p + m_N * m_N), E_h = std::sqrt(p * p + m_h * m_h);
    if (vector) return m * p * (1. - 2. * (m * E_N - m_N * m_N) / (m_h * m_h)) / (m * E_N + 2. * m * E_h * (m * E_N - m_N * m_N) / (m_h * m_h));
    double K = (m * m - m_N * m_N - m_h * m_h) / 2.;
    return - m * p * (m * m - m_N * m_N) / (m * (2. * E_h * K - m_h * m_h * E_N));
}

// <cos^2> of the helicity angle of P_1 in N -> l (V -> P_1 P_2), summed over the spin of the HNL: in the V frame
// |M|^2 ~ k_l k_N + 2 k^2 cos^2 with k the momentum of the lepton there, 2 k^2 = lambda(m_N^2, m_l^2, m_V^2) / (2 m_V^2)
double helicity_cos2(double m_N, double m_l, double m_V) {
    double N2 = m_N * m_N, l2 = m_l * m_l, V2 = m_V * m_V, a = (N2 + l2 - V2) / 2., b = kallen(N2, l2, V2) / (2. * V2);
    return (a / 3. + b / 5.) / (a + b / 3.);
}

double scalar(Pythia8::Vec4 const& a, Pythia8::Vec4 const& b) {
    return a.px() * b.px() + a.py() * b.py() + a.pz() * b.pz();
}

double cosine(Pythia8::Vec4 const& a, Pythia8::Vec4 const& b) {
    return scalar(a, b) / (a.pAbs() * b.pAbs());
}

struct Mean {
    void add(double x) {
        ++n;
        sum += x;
        sum2 += x * x;
    }
    double mean() const { return sum / n; }
    double error() const { return std::sqrt((sum2 / n - mean() * mean()) / n); }
    int n = 0;
    double sum = 0., sum2 = 0.;
};

// Integral over the Dalitz plot of a function of the products of N at rest (momenta set, in the order of ids):
// int g dPhi_3 with dPhi_3 = ds_12 ds_01 / (128 pi^3 m_N^2), s_ij = (k_i + k_j)^2. Simpson in s_01 and in theta with
// m_12 = low + (high - low) (1 - cos theta) / 2 (no square-root end points).
double dalitz(std::vector<int> const& ids, std::vector<double> const& m, double m_N, std::function<double(hnl::Products const&)> const& g) {
    hnl::Products products;
    products.ids = ids;
    products.masses = m;
    Pythia8::Vec4 k_N(0., 0., 0., m_N);
    auto at = [&](double s_12, double s_01) { // product 0 along z, 2 in the x-z plane
        double s_02 = m_N * m_N + m[0] * m[0] + m[1] * m[1] + m[2] * m[2] - s_01 - s_12;
        double E_0 = (m_N * m_N + m[0] * m[0] - s_12) / (2. * m_N), E_2 = (m_N * m_N + m[2] * m[2] - s_01) / (2. * m_N);
        double p_0 = std::sqrt(std::max(0., E_0 * E_0 - m[0] * m[0])), p_2 = std::sqrt(std::max(0., E_2 * E_2 - m[2] * m[2]));
        double cos = p_0 * p_2 > 0. ? std::clamp((E_0 * E_2 - (s_02 - m[0] * m[0] - m[2] * m[2]) / 2.) / (p_0 * p_2), -1., 1.) : 1.;
        Pythia8::Vec4 k_0(0., 0., p_0, E_0), k_2(p_2 * std::sqrt(1. - cos * cos), 0., p_2 * cos, E_2);
        products.momenta = {k_0, k_N - k_0 - k_2, k_2};
        return g(products);
    };
    double low = m[1] + m[2], high = m_N - m[0];
    int const steps = 400;
    double integral = 0.;
    for (int step = 1; step < steps; ++step) { // the jacobian vanishes at the end points
        double theta = M_PI * step / steps, m_12 = low + (high - low) * (1. - std::cos(theta)) / 2., s_12 = m_12 * m_12;
        double E_1 = (s_12 - m[2] * m[2] + m[1] * m[1]) / (2. * m_12), E_0 = (m_N * m_N - s_12 - m[0] * m[0]) / (2. * m_12);
        double p_1 = std::sqrt(std::max(0., E_1 * E_1 - m[1] * m[1])), p_0 = std::sqrt(std::max(0., E_0 * E_0 - m[0] * m[0]));
        double lower = std::pow(E_1 + E_0, 2) - std::pow(p_1 + p_0, 2), upper = std::pow(E_1 + E_0, 2) - std::pow(p_1 - p_0, 2);
        double inner = (upper - lower) / 6. * (at(s_12, lower) + 4. * at(s_12, (lower + upper) / 2.) + at(s_12, upper));
        double jacobian = 2. * m_12 * (high - low) * std::sin(theta) / 2. * M_PI / steps;
        integral += (step % 2 == 1 ? 4. : 2.) / 3. * jacobian * inner;
    }
    return integral / (128. * std::pow(M_PI, 3) * m_N * m_N);
}

// Width of a three-lepton channel from NeutrinoDecays::matrix_element() of the unpolarised HNL (|M|^2 / (64 G_F^2 |U|^2)):
// Gamma = 1 / (2 m_N) int |M|^2 dPhi_3
double width(hnl::NeutrinoDecays const& decays, hnl::NeutrinoChannel channel, std::vector<int> const& ids, std::vector<double> const& m, double m_N, double G_F2_U2) {
    Pythia8::Vec4 k_N(0., 0., 0., m_N);
    return 64. * G_F2_U2 / (2. * m_N) * dalitz(ids, m, m_N, [&](hnl::Products const& products) { return decays.matrix_element(channel, products, k_N, Pythia8::Vec4()); });
}

// Analysing power of the product `index` of a three-body decay: an HNL with polarisation P sends it along its spin as
// <cos> = alpha P / 3, alpha = int (M(s = k_index / |k_index|) - M(0)) / int M(0), for the products as given (L = +1)
double analysing_power(hnl::NeutrinoDecays const& decays, hnl::NeutrinoChannel channel, std::vector<int> const& ids, std::vector<double> const& m, double m_N, int index) {
    Pythia8::Vec4 k_N(0., 0., 0., m_N);
    auto unpolarised = [&](hnl::Products const& products) { return decays.matrix_element(channel, products, k_N, Pythia8::Vec4()); };
    auto along = [&](hnl::Products const& products) {
        auto k = products.momenta[index];
        Pythia8::Vec4 s(k.px() / k.pAbs(), k.py() / k.pAbs(), k.pz() / k.pAbs(), 0.);
        return decays.matrix_element(channel, products, k_N, s) - unpolarised(products);
    };
    return dalitz(ids, m, m_N, along) / dalitz(ids, m, m_N, unpolarised);
}

// symmetric form of lepton_tensor(): T(a, b) with T(h, h) = lepton_tensor(h, k_l, k)
double lepton_form(Pythia8::Vec4 const& a, Pythia8::Vec4 const& b, Pythia8::Vec4 const& k_l, Pythia8::Vec4 const& k) {
    return (k_l * a) * (k * b) + (k_l * b) * (k * a) - (a * b) * (k_l * k);
}

// Gamma(N -> l (V -> P_1 P_2)) up to a constant: the Dalitz integral int ds dt |F(s)|^2 T / m_N^3 with T = 2 (k_l h)(k_N h) -
// h^2 (k_l k_N), h = p_1 - p_2 - q (m_1^2 - m_2^2) / s, from momenta in the N rest frame built from s = (p_1 + p_2)^2 and
// t = (k_l + p_1)^2; T is quadratic in t (Simpson exact), s with Gauss-Kronrod over the Breit-Wigner of the V
double dalitz(Pythia8::ParticleData& data, int V, double m_N, double m_l, double m_1, double m_2) {
    if (m_N <= m_l + m_1 + m_2) return 0.;
    Pythia8::Vec4 k_N(0., 0., 0., m_N);
    auto T = [&](double s, double t) {
        double u = m_N * m_N + m_l * m_l + m_1 * m_1 + m_2 * m_2 - s - t; // (k_l + p_2)^2
        double E_l = (m_N * m_N + m_l * m_l - s) / (2. * m_N), E_1 = (m_N * m_N + m_1 * m_1 - u) / (2. * m_N);
        double p_l = std::sqrt(std::max(0., E_l * E_l - m_l * m_l)), p_1 = std::sqrt(std::max(0., E_1 * E_1 - m_1 * m_1));
        double cos = std::clamp((E_l * E_1 - (t - m_l * m_l - m_1 * m_1) / 2.) / (p_l * p_1), -1., 1.);
        Pythia8::Vec4 k_l(0., 0., p_l, E_l), q_1(p_1 * std::sqrt(1. - cos * cos), 0., p_1 * cos, E_1), q_2 = k_N - k_l - q_1;
        auto h = q_1 - q_2 - (m_1 * m_1 - m_2 * m_2) / s * (q_1 + q_2);
        return 2. * (k_l * h) * (k_N * h) - (h * h) * (k_l * k_N);
    };
    auto slice = [&](double s) {
        double m = std::sqrt(s), E_1 = (s - m_2 * m_2 + m_1 * m_1) / (2. * m), E_l = (m_N * m_N - s - m_l * m_l) / (2. * m);
        double p_1 = std::sqrt(std::max(0., E_1 * E_1 - m_1 * m_1)), p_l = std::sqrt(std::max(0., E_l * E_l - m_l * m_l));
        double low = std::pow(E_1 + E_l, 2) - std::pow(p_1 + p_l, 2), high = std::pow(E_1 + E_l, 2) - std::pow(p_1 - p_l, 2);
        return std::norm(hnl::vector_form_factor(data, V, s, m_1, m_2)) * (high - low) / 6. * (T(s, low) + 4. * T(s, (low + high) / 2.) + T(s, high));
    };
    double m_V = data.m0(V), Gamma = data.mWidth(V);
    auto u = [&](double s) { return std::atan((s - m_V * m_V) / (m_V * Gamma)); };
    auto integrand = [&](double x) { return slice(m_V * m_V + m_V * Gamma * std::tan(x)) * m_V * Gamma / std::pow(std::cos(x), 2); };
    return boost::math::quadrature::gauss_kronrod<double, 61>::integrate(integrand, u(std::pow(m_1 + m_2, 2)), u(std::pow(m_N - m_l, 2)), 15, 1e-11) / std::pow(m_N, 3);
}

// widths [GeV] of the HNL channels by their products, Majorana, |U_e|^2 = |U_mu|^2 = |U_tau|^2 = 1
std::map<std::multiset<int>, double> hnl_widths(double m_N) {
    Pythia8::Pythia pythia(hnl::xml_dir(), false);
    hnl::set_pythia_quiet(pythia);
    pythia.readString("Print:quiet = on");
    pythia.readString("ProcessLevel:all = off");
    pythia.readString("ResonanceWidths:minWidth = 1E-30");
    pythia.addResonancePtr(std::make_shared<hnl::NeutrinoResonance>(pythia, hnl::mixing(hnl_id, 1., 1., 1.), m_N, hnl_id));
    REQUIRE(pythia.init());
    std::map<std::multiset<int>, double> result;
    auto const& entry = *pythia.particleData.particleDataEntryPtr(hnl_id);
    hnl::for_each(entry, [&](Pythia8::DecayChannel const& channel) { result[products(channel)] += channel.bRatio() * entry.mWidth(); });
    return result;
}

}

TEST_CASE("an HNL from a two-body decay has the helicity of the V-A current", "[spin]") {
    for (double m_N : {1., 1.5}) for (auto [parent, other] : std::vector<std::pair<int, int>>{{B_plus, -muon}, {-B_plus, -muon}, {D_s, -muon}, {tau, -pi_plus}, {-tau, -pi_plus}}) {
        INFO(parent << " at m_N = " << m_N);
        Chain chain(parent, {hnl_id, other}, m_N, true, {}, false);
        auto& data = chain.pythia.particleData;
        double M = data.m0(parent), m = data.m0(other);
        double p = std::sqrt(kallen(M * M, m_N * m_N, m * m)) / (2. * M), E_N = std::sqrt(p * p + m_N * m_N), E = M - E_N;
        double expected;
        if (std::abs(parent) == tau) { // [ubar_N p_pi (1 - gamma_5) u_tau] = ubar_N (m_tau P_R - m_N P_L) u_tau, chiral components of the spinors
            double plus = std::pow(M * std::sqrt(E_N - p) - m_N * std::sqrt(E_N + p), 2), minus = std::pow(M * std::sqrt(E_N + p) - m_N * std::sqrt(E_N - p), 2);
            expected = (plus - minus) / (plus + minus);
        } else expected = p * (E_N - E) / (E_N * E - p * p); // P+ -> l+ N, right-handed for m_l -> 0
        if (parent < 0) expected = - expected; // Nbar-like: the CP conjugate
        for (int event = 0; event < 20; ++event) {
            int line = chain.next(event * 7.);
            REQUIRE(line > 0);
            auto s = chain.decays->polarisation(chain.pythia.event, line);
            CHECK_THAT(s * chain.pythia.event[line].p(), WithinAbs(0., 1e-9 * chain.pythia.event[line].e()));
            CHECK_THAT(helicity(chain.pythia.event, line, s), WithinAbs(expected, 1e-7));
        }
    }
}

TEST_CASE("every production of the HNL gives it a polarisation, left-handed if it is created like a neutrino", "[spin]") {
    // L = +1: like a neutrino (B0 -> D- mu+ N, Lambda_c -> Lambda mu+ N, tau- -> N rho-, J/psi -> N nubar), -1 like an
    // antineutrino; for a light HNL (5 MeV) the helicity in the mother frame is -L up to O(m_N^2 / E_N^2). Not for P -> l N
    // (helicity suppressed: the HNL has the helicity of the lepton, -(m_l^2 - m_N^2) / (m_l^2 + m_N^2) for m_N << m_P;
    // tested above)
    struct Production {
        int parent;
        std::multiset<int> products;
        int L;
    };
    std::vector<Production> productions{{B_0, {hnl_id, -muon, -D_plus}, 1}, {B_0, {hnl_id, -muon, -D_star_plus}, 1}, {-B_0, {hnl_id, -muon, -D_plus}, -1},
        {B_plus, {hnl_id, -muon, -D_0}, 1}, {B_s, {hnl_id, -muon, -D_s}, 1}, {Lambda_b, {hnl_id, muon, Lambda_c}, -1}, {Lambda_b, {hnl_id, muon, proton}, -1},
        {Lambda_b, {hnl_id, muon, Lambda_c_2595}, -1}, {-Lambda_b, {hnl_id, muon, Lambda_c_2625}, 1},
        {Lambda_c, {hnl_id, -muon, Lambda}, 1}, {tau, {hnl_id, -rho_plus}, 1}, {tau, {nu_tau, muon, hnl_id}, -1},
        {tau, {hnl_id, muon, -nu_mu}, 1}, {D_plus, {hnl_id, -muon, -K_star_0}, 1}, {B_plus, {hnl_id, -muon, -D_2_star_0}, 1},
        {B_c, {hnl_id, -muon, J_psi}, 1}, {B_plus, {hnl_id, -muon, pi_0}, 1}, {K_plus, {hnl_id, -muon, pi_0}, 1}, {J_psi, {hnl_id, -nu_mu}, 1}, {J_psi, {hnl_id, nu_mu}, -1}};
    for (auto const& production : productions) {
        INFO(production.parent << " -> " << *production.products.rbegin());
        Chain chain(production.parent, production.products, 0.005, true, {}, false);
        Mean h;
        for (int event = 0; event < 200; ++event) {
            int line = chain.next(3.);
            REQUIRE(line > 0);
            auto s = chain.decays->polarisation(chain.pythia.event, line);
            CHECK(- s.m2Calc() <= 1. + 1e-9);
            h.add(helicity(chain.pythia.event, line, s));
        }
        CHECK_THAT(h.mean(), WithinAbs(- production.L, 0.01));
    }
}

TEST_CASE("the muon of N -> mu pi follows the spin of the HNL from B0 -> D- mu+ N", "[spin]") {
    // P_L = -0.738 (helicity of the HNL at 1 GeV with the BCL form factors of B -> D): independent calculation with explicit
    // Dirac traces; +0.738 for the CP conjugate anti-B0 -> D+ mu- N. Dirac: N -> mu- pi+ only, and Nbar -> mu+ pi- from
    // anti-B0 (the Dirac HNL of NeutrinoResonance has an antiparticle, Nbar, whose decays Pythia conjugates); Majorana: the lepton-number violating
    // decay has the opposite angle.
    double m_N = 1.;
    for (auto [parent, majorana] : std::vector<std::pair<int, bool>>{{B_0, false}, {-B_0, false}, {B_0, true}, {-B_0, true}}) {
        INFO("parent " << parent << ", majorana " << majorana);
        Chain chain(parent, {hnl_id, -muon, -D_plus}, m_N, majorana, {{muon, pi_plus}, {-muon, -pi_plus}}, true, 5);
        double alpha = analysing_power(m_N, chain.pythia.particleData.m0(muon), chain.pythia.particleData.m0(pi_plus));
        int L_N = parent > 0 ? 1 : -1; // B0 -> D- mu+ N: the HNL is created like a neutrino
        std::map<int, Mean> cos, closure;
        Mean h, all;
        for (int event = 0; event < 40000; ++event) {
            int line = chain.next(10.);
            REQUIRE(line > 0);
            auto const& hnl = chain.pythia.event[line];
            REQUIRE(hnl.daughter2() == hnl.daughter1() + 1);
            int mu = chain.pythia.event[hnl.daughter1()].idAbs() == muon ? hnl.daughter1() : hnl.daughter2();
            auto [k_mu, z] = in_hnl_frame(chain.pythia.event, line, chain.pythia.event[mu].p());
            double c = (k_mu.px() * z.px() + k_mu.py() * z.py() + k_mu.pz() * z.pz()) / k_mu.pAbs();
            int L = chain.pythia.event[mu].id() > 0 ? 1 : -1; // mu-: the HNL decays like a neutrino
            double helicity_now = helicity(chain.pythia.event, line, chain.decays->polarisation(chain.pythia.event, line));
            h.add(helicity_now);
            cos[L].add(c);
            closure[L].add(c - L * alpha * helicity_now / 3.);
            all.add(c);
        }
        CHECK_THAT(h.mean(), WithinAbs(-0.738 * L_N, 0.008));
        CHECK(cos[L_N].n > 0);
        for (auto const& [L, mean] : cos) {
            INFO("L = " << L << ": <cos> " << mean.mean() << " +- " << mean.error());
            CHECK_THAT(mean.mean(), WithinAbs(L * L_N * 0.2462, 5. * mean.error() + 0.002));
            CHECK_THAT(closure[L].mean(), WithinAbs(0., 5. * closure[L].error()));
        }
        if (majorana) { // summed over the charges no correlation, up to the difference of the numbers of mu- and mu+
            CHECK(cos[-L_N].n > 0);
            CHECK_THAT(all.mean(), WithinAbs(0.2462 * L_N * (cos[1].n - cos[-1].n) / double(all.n), 5. * all.error()));
        } else CHECK(cos.count(-L_N) == 0); // lepton number conserved
    }
}

TEST_CASE("the positron of N -> mu- e+ nu_e and the neutrino of N -> nu pi0 follow the spin of the HNL", "[spin]") {
    // B+ -> mu+ N at 1 GeV, helicity h = +0.976 (first test). |M|^2 of N -> mu- e+ nu_e is ((k_N - m_N s) k_e)(k_nu k_mu):
    // at fixed E_e the positron goes as 1 + beta_e P cos, so <cos> = h / 3 up to m_e^2 / E_e^2. N -> nu pi0 is N -> l P
    // with alpha = -1. The charge conjugates of the Majorana HNL (L = -1) have the opposite angles.
    Chain chain(B_plus, {hnl_id, -muon}, 1., true, {{-electron, nu_e, muon}, {electron, -nu_e, -muon}, {nu_mu, pi_0}, {-nu_mu, pi_0}}, true, 7);
    std::map<int, Mean> positron, neutrino;
    for (int event = 0; event < 40000; ++event) {
        int line = chain.next(5.);
        REQUIRE(line > 0);
        double h = helicity(chain.pythia.event, line, chain.decays->polarisation(chain.pythia.event, line));
        for (int daughter : chain.pythia.event[line].daughterList()) {
            auto const& particle = chain.pythia.event[daughter];
            auto [k, z] = in_hnl_frame(chain.pythia.event, line, particle.p());
            double c = (k.px() * z.px() + k.py() * z.py() + k.pz() * z.pz()) / k.pAbs();
            if (particle.idAbs() == electron) {
                int L = particle.id() < 0 ? 1 : -1; // e+: N -> mu- e+ nu_e, the HNL decays like a neutrino
                positron[L].add(c - L * h / 3.);
            }
            if (particle.idAbs() == nu_mu) {
                int L = particle.id() > 0 ? 1 : -1;
                neutrino[L].add(c + L * h / 3.);
            }
        }
    }
    for (int L : {1, -1}) {
        INFO("L = " << L << ": <cos e> - L h / 3 = " << positron[L].mean() << " +- " << positron[L].error() << ", <cos nu> + L h / 3 = " << neutrino[L].mean() << " +- " << neutrino[L].error());
        CHECK(positron[L].n > 5000);
        CHECK(neutrino[L].n > 5000);
        CHECK_THAT(positron[L].mean(), WithinAbs(0., 5. * positron[L].error()));
        CHECK_THAT(neutrino[L].mean(), WithinAbs(0., 5. * neutrino[L].error()));
    }
}

TEST_CASE("the rho and K* of N -> l V and nu V0 decay into two mesons with the vector current and the spin of the HNL", "[spin]") {
    // B0 -> D- mu+ N, Majorana. The V stays in the event record, decayed at the vertex of the HNL, with the mass of its
    // products and the branching ratios of its table. Per event the angle of the lepton to the spin closes with the
    // analysing power at m_V = m(P P), and the helicity angle of P_1 in the V frame with its spin-summed <cos^2> there.
    // <m(P P)>, <cos^2> and <E*_l> of the rho against an independent integration with explicit Dirac traces and the form
    // factor of Pythia's tau decays (rho, rho(1450), rho(1700)); with the rho alone <m> would be 0.699 and 0.780 GeV. At 0.8
    // GeV, below m_mu + m_rho, the pair comes from the tail of the rho. K0 pi+ and K+ pi0 of the K* with their shares of the
    // width, which depend on m_N near threshold.
    struct Case {
        double m_N;
        std::vector<std::multiset<int>> decays;
        int V;
        double m, cos2, E; // expected means, none if 0
    };
    std::vector<Case> cases{{2., {{muon, rho_plus}, {-muon, -rho_plus}}, rho_plus, 0.79459, 0.50329, 0.83951},
        {1., {{muon, rho_plus}, {-muon, -rho_plus}}, rho_plus, 0.70416, 0.39410, 0.25299},
        {0.8, {{muon, rho_plus}, {-muon, -rho_plus}}, rho_plus, 0.56102, 0.39030, 0.20541}, // below m_mu + m_rho
        {2., {{nu_mu, rho_0}, {-nu_mu, rho_0}, {nu_tau, rho_0}, {-nu_tau, rho_0}}, rho_0, 0.79532, 0.50395, 0.83640},
        {2., {{muon, K_star_plus}, {-muon, -K_star_plus}}, K_star_plus, 0., 0., 0.},
        {0.8, {{muon, K_star_plus}, {-muon, -K_star_plus}}, K_star_plus, 0., 0., 0.}}; // K0 pi+ 0.57 of K pi, K+ pi0 0.43
    for (auto const& [m_N, decays, V_id, m_expected, cos2_expected, E_expected] : cases) {
        INFO("V " << V_id << " at m_N = " << m_N);
        Chain chain(B_0, {hnl_id, -muon, -D_plus}, m_N, true, decays, true, 11);
        auto& data = chain.pythia.particleData;
        data.mayDecay(rho_plus, true);
        auto& event = chain.pythia.event;
        std::map<int, Mean> lepton_closure, cos2_closure;
        Mean m, cos2, E;
        std::map<std::multiset<int>, int> found;
        int const events = 20000;
        for (int iev = 0; iev < events; ++iev) {
            int line = chain.next(10.);
            REQUIRE(line > 0);
            auto const& hnl = event[line];
            REQUIRE(hnl.daughter2() == hnl.daughter1() + 1);
            auto const& lepton = event[hnl.daughter1()];
            auto const& V = event[hnl.daughter2()];
            REQUIRE(V.idAbs() == V_id);
            REQUIRE(V.status() < 0);
            auto daughters = V.daughterList(); // two pseudoscalars here, the rare others (rho0 -> pi+ pi- gamma) in Pythia
            REQUIRE(daughters.size() >= 2);
            Pythia8::Vec4 sum;
            std::multiset<int> products_V;
            bool pseudoscalars = daughters.size() == 2;
            for (int daughter : daughters) {
                auto const& particle = event[daughter];
                CHECK(particle.mother1() == hnl.daughter2());
                CHECK((particle.vProd() - hnl.vDec()).pAbs() <= 1e-9 * (1. + hnl.vDec().pAbs()));
                sum += particle.p();
                products_V.insert(particle.idAbs());
                pseudoscalars = pseudoscalars && data.spinType(particle.id()) == 1;
            }
            CHECK((sum - V.p()).pAbs() <= 1e-9 * V.e());
            CHECK_THAT(sum.mCalc(), WithinAbs(V.m(), 1e-9 * V.e()));
            ++found[products_V];
            int L = lepton.id() > 0 ? 1 : -1; // l-, nu: the HNL decays like a neutrino
            double h = helicity(event, line, chain.decays->polarisation(event, line));
            auto [k_l, z] = in_hnl_frame(event, line, lepton.p());
            lepton_closure[L].add(cosine(k_l, z) - L * vector_analysing_power(m_N, lepton.m(), V.m()) * h / 3.);
            if (!pseudoscalars) continue;
            auto q = in_hnl_frame(event, line, V.p()).first;
            auto p_1 = in_hnl_frame(event, line, event[V.daughter1()].p()).first;
            p_1.bstback(q, V.m());
            double c2 = std::pow(cosine(p_1, q), 2);
            cos2_closure[L].add(c2 - helicity_cos2(m_N, lepton.m(), V.m()));
            m.add(V.m());
            cos2.add(c2);
            E.add(k_l.e());
        }
        for (int L : {1, -1}) {
            INFO("L = " << L << ": lepton " << lepton_closure[L].mean() << " +- " << lepton_closure[L].error() << ", cos^2 " << cos2_closure[L].mean() << " +- " << cos2_closure[L].error());
            CHECK(lepton_closure[L].n > events / 4);
            CHECK_THAT(lepton_closure[L].mean(), WithinAbs(0., 5. * lepton_closure[L].error()));
            CHECK_THAT(cos2_closure[L].mean(), WithinAbs(0., 5. * cos2_closure[L].error()));
        }
        if (m_expected > 0.) {
            INFO("<m> " << m.mean() << " +- " << m.error() << ", <cos^2> " << cos2.mean() << " +- " << cos2.error() << ", <E_l> " << E.mean() << " +- " << E.error());
            CHECK_THAT(m.mean(), WithinAbs(m_expected, 5. * m.error()));
            CHECK_THAT(cos2.mean(), WithinAbs(cos2_expected, 5. * cos2.error()));
            CHECK_THAT(E.mean(), WithinAbs(E_expected, 5. * E.error()));
        }
        // the V decays of the table; the two-pseudoscalar ones share their branching ratio as BR_i Gamma_i(N -> l P_1 P_2)
        std::map<std::multiset<int>, double> expected, pairs;
        double pair_ratio = 0., pair_sum = 0., mass = m_N, m_l = hnl::is_light_neutrino(*decays.front().begin()) ? 0. : data.m0(muon);
        int V = V_id;
        hnl::for_each(*data.particleDataEntryPtr(V_id), [&](Pythia8::DecayChannel const& channel) {
            std::multiset<int> products_V;
            for (int pos = 0; pos < channel.multiplicity(); ++pos) products_V.insert(std::abs(channel.product(pos)));
            if (channel.multiplicity() == 2 && data.spinType(channel.product(0)) == 1 && data.spinType(channel.product(1)) == 1) {
                pairs[products_V] = channel.bRatio() * dalitz(data, V, mass, m_l, data.m0(channel.product(0)), data.m0(channel.product(1)));
                pair_ratio += channel.bRatio();
                pair_sum += pairs[products_V];
            } else expected[products_V] += channel.bRatio();
        });
        for (auto const& [products_V, weight] : pairs) expected[products_V] = pair_ratio * weight / pair_sum;
        for (auto const& [products_V, count] : found) {
            INFO(V_id << " -> " << *products_V.begin() << " " << *products_V.rbegin() << ": " << count << " of " << events);
            double ratio = expected[products_V];
            CHECK_THAT(double(count) / events, WithinAbs(ratio, 5. * std::sqrt(ratio * (1. - ratio) / events) + 1e-3));
        }
    }
}

TEST_CASE("the widths of N -> l rho, nu rho0 and l K* integrate the vector current and reproduce tau decays at m_tau", "[spin]") {
    // Against the Dalitz integral of the current, normalised at m_N = m_tau (where the code normalises with m_l = 0), from the
    // two-meson threshold: below m_l + m_V (0.88 GeV for mu rho) N -> l P P goes through the tail of the V
    Pythia8::Pythia pythia(hnl::xml_dir(), false);
    hnl::set_physics_inputs(pythia);
    hnl::set_pythia_quiet(pythia);
    pythia.readString("Print:quiet = on");
    pythia.readString("ProcessLevel:all = off");
    REQUIRE(pythia.init());
    auto& data = pythia.particleData;
    double m_tau = data.m0(tau);
    struct Case {
        int l, V; // lepton (or neutrino) and V of the channel l- V+ or nu V0
        std::vector<std::array<int, 2>> pairs; // V -> P_1 P_2 (with the branching ratios of the table)
    };
    std::vector<Case> cases{{muon, rho_plus, {{pi_plus, pi_0}}}, {electron, rho_plus, {{pi_plus, pi_0}}}, {tau, rho_plus, {{pi_plus, pi_0}}},
        {nu_mu, rho_0, {{pi_plus, -pi_plus}}}, {muon, K_star_plus, {{K_0, pi_plus}, {K_plus, pi_0}}}, {tau, K_star_plus, {{K_0, pi_plus}, {K_plus, pi_0}}}};
    auto integral = [&](Case const& c, double m_N, double m_l) {
        double result = 0.;
        for (auto [a, b] : c.pairs) {
            double ratio = 0.;
            hnl::for_each(*data.particleDataEntryPtr(c.V), [&](Pythia8::DecayChannel const& channel) {
                if (products(channel) == std::multiset<int>{a, b}) ratio = channel.bRatio();
            });
            REQUIRE(ratio > 0.);
            result += ratio * dalitz(data, c.V, m_N, m_l, data.m0(a), data.m0(b));
        }
        return result;
    };
    auto at_tau = hnl_widths(m_tau);
    // tau limit: the charged-current channel with m_l -> 0 is the narrow width of 1805.08567 with g_V from tau -> nu V, and
    // with an electron also Gamma(tau -> nu pi pi0) / Gamma(tau -> nu pi) of PDG 2025 (25.49 / 10.82 %) and of Pythia's tau
    // table (25.37 / 10.77 %); for the K* 1.20 / 10.82 %
    auto narrow = [&](int V, int down_type) {
        double x = std::pow(data.m0(V) / m_tau, 2);
        return std::pow(pythia.coupSM.GF() * hnl::decay_constant(V) / data.m0(V), 2) * pythia.coupSM.V2CKMid(up, down_type) * std::pow(m_tau, 3) / (16. * M_PI) * std::pow(1. - x, 2) * (1. + 2. * x);
    };
    double e_rho = at_tau[{electron, rho_plus}], e_pi = at_tau[{electron, pi_plus}], e_K_star = at_tau[{electron, K_star_plus}];
    CHECK_THAT(e_rho / narrow(rho_plus, down), WithinAbs(1., 1e-6));
    CHECK_THAT(e_K_star / narrow(K_star_plus, strange), WithinAbs(1., 1e-6));
    CHECK_THAT(e_rho / e_pi / (0.2549 / 0.1082), WithinAbs(1., 0.005));
    CHECK_THAT(e_rho / e_pi / (0.2537447 / 0.1076825), WithinAbs(1., 0.005));
    CHECK_THAT(e_K_star / e_pi / (0.0120 / 0.1082), WithinAbs(1., 0.001));
    for (double m_N : {0.3, 0.4, 0.5, 0.7, 0.8, 0.85, 0.9, 1., 1.5, 2., 3., 5.}) {
        auto widths = hnl_widths(m_N);
        for (auto const& c : cases) {
            std::multiset<int> channel{c.l, c.V}, reference{hnl::is_light_neutrino(c.l) ? c.l : electron, c.V};
            double m_l = hnl::is_light_neutrino(c.l) ? 0. : data.m0(c.l), expected = integral(c, m_N, m_l);
            INFO("m_N = " << m_N << ", HNL -> " << c.l << " " << c.V << ": " << widths[channel] << " GeV, Dalitz " << expected);
            if (expected == 0.) {
                CHECK(widths[channel] == 0.);
                continue;
            }
            double ratio = widths[channel] / at_tau[reference] / (expected / integral(c, m_tau, hnl::is_light_neutrino(c.l) ? 0. : data.m0(electron)));
            CHECK_THAT(ratio, WithinAbs(1., 1e-6));
        }
        double mu_rho = widths[{muon, rho_plus}];
        if (m_N < data.m0(muon) + data.m0(rho_plus)) CHECK((mu_rho > 0.) == (m_N > data.m0(muon) + data.m0(pi_plus) + data.m0(pi_0)));
    }
    // Gamma(N -> mu pi pi0) / Gamma(N -> mu pi) through the tail of the rho (independent integral with explicit traces)
    auto widths = hnl_widths(0.8);
    double mu_rho = widths[{muon, rho_plus}], mu_pi = widths[{muon, pi_plus}];
    CHECK_THAT(mu_rho / mu_pi, WithinAbs(0.1370, 0.0005));
}

TEST_CASE("an HNL without a known production decays isotropically", "[spin]") {
    Chain chain(B_0, {hnl_id, -muon, -D_plus}, 1., true, {{muon, pi_plus}, {-muon, -pi_plus}});
    auto& pythia = chain.pythia;
    Mean cos;
    for (int event = 0; event < 20000; ++event) { // HNL gun along z
        pythia.event.reset();
        pythia.event.append(hnl_id, 1, 0, 0, 0., 0., 3., std::sqrt(10.), 1.);
        REQUIRE(pythia.next());
        CHECK(chain.decays->polarisation(pythia.event, 1).pAbs2() == 0.);
        for (int line : pythia.event[1].daughterList()) if (pythia.event[line].idAbs() == muon) {
            auto k = pythia.event[line].p();
            k.bstback(pythia.event[1].p(), 1.);
            cos.add(k.pz() / k.pAbs());
        }
    }
    CHECK(cos.n == 20000);
    CHECK_THAT(cos.mean(), WithinAbs(0., 5. * cos.error()));
}

TEST_CASE("a tau from P -> tau nu has the helicity of the V-A current, and tau -> N pi and the HNL follow its spin", "[spin]") {
    // Pythia decays the parent (SM), MesonDecays reads the tau polarisation from the event: spin 0 -> tau nu with a
    // left-handed nu gives the helicity -1 to tau+, +1 to tau-. tau -> N pi in the tau frame goes as 1 + alpha P.n with alpha
    // = h0, the helicity of the HNL from an unpolarised tau, so <t.n> = h0(tau-) / 3 along the tau direction t for both
    // charges, and <E_N> in the parent frame follows. With the two helicity amplitudes a_+-, the HNL in its frame reached from
    // the tau frame has the polarisation [(h0 + c) n + r P_perp] / (1 + h0 c), c = P.n, r = 2 a_+ a_- / (a_+^2 + a_-^2)
    // (checked against explicit spinors); the muon of N -> mu pi follows it. At 1.5 GeV h0(tau-) = -0.989, r = 0.145.
    double m_N = 1.5;
    for (int parent : std::vector<int>{D_s, -D_s, B_plus}) {
        INFO("parent " << parent);
        Chain chain(parent, {-tau, nu_tau}, m_N, true, {{muon, pi_plus}, {-muon, -pi_plus}}, true, 13, {hnl_id, -pi_plus});
        auto& data = chain.pythia.particleData;
        auto& event = chain.pythia.event;
        double M = data.m0(parent), m_tau = data.m0(tau), m_pi = data.m0(pi_plus);
        double p = std::sqrt(kallen(m_tau * m_tau, m_N * m_N, m_pi * m_pi)) / (2. * m_tau), E = std::sqrt(p * p + m_N * m_N);
        double a_plus = m_tau * std::sqrt(E - p) - m_N * std::sqrt(E + p), a_minus = m_tau * std::sqrt(E + p) - m_N * std::sqrt(E - p);
        double h0 = (a_plus * a_plus - a_minus * a_minus) / (a_plus * a_plus + a_minus * a_minus), r = 2. * a_plus * a_minus / (a_plus * a_plus + a_minus * a_minus);
        double p_tau = (M * M - m_tau * m_tau) / (2. * M), E_tau = std::sqrt(p_tau * p_tau + m_tau * m_tau);
        double alpha = analysing_power(m_N, data.m0(muon), m_pi);
        Mean t_n, E_N, closure;
        for (int iev = 0; iev < 20000; ++iev) {
            int line = chain.next();
            REQUIRE(line > 0);
            int tau_line = event[line].mother1();
            REQUIRE(event[tau_line].idAbs() == tau);
            int L_tau = hnl::lepton_number(event[tau_line].id());
            auto s_tau = chain.decays->polarisation(event, tau_line);
            CHECK_THAT(s_tau * event[tau_line].p(), WithinAbs(0., 1e-9 * event[tau_line].e()));
            CHECK_THAT(helicity(event, tau_line, s_tau), WithinAbs(L_tau, 1e-9));
            auto t = in_hnl_frame(event, tau_line, s_tau).second;
            auto [s_N, n] = in_hnl_frame(event, line, chain.decays->polarisation(event, line));
            auto P = double(L_tau) * t; // the tau spin in its frame
            double c = scalar(P, n), h = L_tau * h0;
            auto expected = ((h + c) * n + r * (P - c * n)) / (1. + h * c);
            for (int i = 1; i < 4; ++i) CHECK_THAT(s_N[i], WithinAbs(expected[i], 1e-7));
            t_n.add(cosine(t, n));
            E_N.add(event[line].e());
            for (int daughter : event[line].daughterList()) if (event[daughter].idAbs() == muon) {
                auto k_mu = in_hnl_frame(event, line, event[daughter].p()).first;
                int L = event[daughter].id() > 0 ? 1 : -1;
                closure.add(cosine(k_mu, expected) - L * alpha / 3.);
            }
        }
        double E_expected = (E_tau * E + p_tau * p * h0 / 3.) / m_tau;
        INFO("<t.n> " << t_n.mean() << " +- " << t_n.error() << " expected " << h0 / 3.);
        INFO("<E_N> " << E_N.mean() << " +- " << E_N.error() << " expected " << E_expected << " (unpolarised " << E_tau * E / m_tau << ")");
        CHECK_THAT(t_n.mean(), WithinAbs(h0 / 3., 5. * t_n.error()));
        CHECK_THAT(E_N.mean(), WithinAbs(E_expected, 5. * E_N.error()));
        CHECK(closure.n == 20000);
        CHECK_THAT(closure.mean(), WithinAbs(0., 5. * closure.error()));
    }
}

TEST_CASE("a tau from semileptonic b-hadron decays has the polarisation of the form factors", "[spin]") {
    // Pythia's kinematics (meMode 22: (p_B p_nu)(p_tau p_h) on phase space), the polarisation from matrix_element() with the
    // tau in place of the charged lepton; the b hadron has no HNL channels here, the form factors come from the library. <h_tau> in the parent frame from explicit spinors with the form factors of the
    // code on the same kinematics (code/compare/tau_spin/tau_expect.py of the validation): -0.4170 for anti-B0 -> D+ tau-
    // nubar, -0.7858 for D*+, -0.7469 for Lambda_b -> Lambda_c tau- nubar; the CP conjugates the opposite. (On the SM
    // distribution, in the tau nubar frame: +0.325 for D, -0.506 for D*.) Lambda_b -> Lambda_c(2595), Lambda_c(2625) tau-
    // nubar: -0.7944, -0.7082 with Rarita-Schwinger spinors and the HQET form factors (code/compare/tau_pol_all/tau_lcstar.py),
    // 3000 events each (the free quark gives -0.661).
    struct Case {
        int parent;
        std::multiset<int> production;
        double h;
        int events = 10000;
    };
    std::vector<Case> cases{{B_0, {nu_tau, -tau, -D_plus}, 0.4170}, {-B_0, {nu_tau, -tau, -D_plus}, -0.4170}, {B_0, {nu_tau, -tau, -D_star_plus}, 0.7858},
        {-B_0, {nu_tau, -tau, -D_star_plus}, -0.7858}, {Lambda_b, {-nu_tau, tau, Lambda_c}, -0.7469}, {Lambda_b, {-nu_tau, tau, Lambda_c_2595}, -0.7944, 3000},
        {-Lambda_b, {-nu_tau, tau, Lambda_c_2625}, 0.7082, 3000}};
    for (auto const& [parent, production, h_expected, events] : cases) {
        INFO("parent " << parent << " -> " << *production.rbegin());
        Chain chain(parent, production, 1., true, {}, false, 17, {hnl_id, -pi_plus});
        auto& event = chain.pythia.event;
        Mean h;
        for (int iev = 0; iev < events; ++iev) {
            int line = chain.next();
            REQUIRE(line > 0);
            int tau_line = event[line].mother1();
            auto s = chain.decays->polarisation(event, tau_line);
            CHECK_THAT(s * event[tau_line].p(), WithinAbs(0., 1e-9 * event[tau_line].e()));
            CHECK(- s.m2Calc() <= 1. + 1e-9);
            h.add(helicity(event, tau_line, s));
        }
        INFO("<h_tau> " << h.mean() << " +- " << h.error());
        CHECK_THAT(h.mean(), WithinAbs(h_expected, 5. * h.error() + 5e-4));
    }
}

TEST_CASE("a tau from b-hadron decays without form factors has the polarisation of Pythia's free-quark matrix element", "[spin]") {
    // B+ -> f_2 tau+ nu, anti-B0 -> a_1+ tau- nubar, B_c -> psi(2S) tau+ nu and the partonic Omega_b -> nubar tau- c (ss)_1,
    // which Pythia turns into an Omega_c(*): Pythia generates them with meMode 22, the weight W = (p k_1)(k_2 k_3) of the
    // products in the order of the channel (the neutrino first). Per event, the polarisation P of the tau is that of W with
    // k_tau -> k_tau - L m_tau s: W(s) / W(0) = 1 - P.s for s along the axes of the tau frame; the HNL of tau -> N pi
    // follows it (<n.P - L alpha |P|^2 / 3> = 0), and the tau of b -> c tau- nubar is left-handed in the parent frame.
    struct Case {
        int parent;
        std::multiset<int> production;
    };
    std::vector<Case> cases{{B_plus, {nu_tau, -tau, f_2}}, {-B_0, {nu_tau, -tau, -a_1_plus}}, {B_c, {nu_tau, -tau, psi_2S}}, {Omega_b, {-nu_tau, tau, charm, ss_1}}};
    double m_N = 1.;
    for (auto const& [parent, production] : cases) {
        INFO("parent " << parent);
        Chain chain(parent, production, m_N, true, {}, false, 29, {hnl_id, -pi_plus});
        auto& event = chain.pythia.event;
        double alpha = tau_analysing_power(false, chain.pythia.particleData.m0(tau), m_N, chain.pythia.particleData.m0(pi_plus));
        Mean closure, h;
        int L = 0;
        for (int iev = 0; iev < 4000; ++iev) {
            int line = chain.next();
            REQUIRE(line > 0);
            int tau_line = event[line].mother1();
            auto const& tau_particle = event[tau_line];
            auto const& mother = event[tau_particle.mother1()];
            auto daughters = mother.daughterList();
            REQUIRE(daughters.size() == 3);
            L = hnl::lepton_number(tau_particle.id());
            auto s = chain.decays->polarisation(event, tau_line);
            REQUIRE(s.pAbs2() > 0.);
            CHECK_THAT(s * tau_particle.p(), WithinAbs(0., 1e-9 * tau_particle.e()));
            auto weight = [&](Pythia8::Vec4 const& k_tau) { // Pythia's meMode-22 weight with the tau momentum k_tau
                std::array<Pythia8::Vec4, 3> k;
                for (int i = 0; i < 3; ++i) k[i] = daughters[i] == tau_line ? k_tau : event[daughters[i]].p();
                return (mother.p() * k[0]) * (k[1] * k[2]);
            };
            for (auto e : {Pythia8::Vec4(1., 0., 0., 0.), Pythia8::Vec4(0., 1., 0., 0.), Pythia8::Vec4(0., 0., 1., 0.)}) {
                e.bst(tau_particle.p(), tau_particle.m());
                double m_tau = tau_particle.m(), plus = weight(tau_particle.p() - L * m_tau * e), minus = weight(tau_particle.p() + L * m_tau * e);
                CHECK_THAT((plus - minus) / (plus + minus), WithinAbs(- (s * e), 1e-9));
            }
            h.add(helicity(event, tau_line, s));
            auto P = in_hnl_frame(event, tau_line, s).first;
            auto n = in_hnl_frame(event, line, event[line].p()).second;
            closure.add(scalar(n, P) - L * alpha * scalar(P, P) / 3.);
        }
        INFO("<h_tau> " << h.mean() << " +- " << h.error() << ", <n.P - L alpha P^2 / 3> " << closure.mean() << " +- " << closure.error());
        CHECK(L * h.mean() < 0.);
        CHECK_THAT(closure.mean(), WithinAbs(0., 5. * closure.error()));
    }
}

TEST_CASE("taus of Upsilon -> tau tau and of B -> tau nu gamma stay unpolarised", "[spin]") {
    // (B -> K(*) tau tau, meMode 11, Pythia 8.318 cannot generate: no workable decay channel)
    Chain chain(Upsilon, {tau, -tau}, 1., true, {}, false, 31, {hnl_id, -pi_plus});
    auto& event = chain.pythia.event;
    for (int iev = 0; iev < 200; ++iev) {
        REQUIRE(chain.next() > 0);
        for (int line = 0; line < event.size(); ++line) if (event[line].idAbs() == tau) CHECK(chain.decays->polarisation(event, line).pAbs2() == 0.);
    }
    // a photon next to the tau and its neutrino (QED radiation of an external decayer) is not the hadron of b -> c tau nu
    double m_B = chain.pythia.particleData.m0(B_plus), m_tau = chain.pythia.particleData.m0(tau);
    Pythia8::Vec4 k_tau(0., 0., 1.5, std::sqrt(2.25 + m_tau * m_tau)), k_gamma(0.4, 0., -0.3, 0.5), k_nu = Pythia8::Vec4(0., 0., 0., m_B) - k_tau - k_gamma;
    event.reset();
    event.append(B_plus, -91, 0, 0, 2, 4, 0, 0, Pythia8::Vec4(0., 0., 0., m_B), m_B);
    event.append(-tau, 1, 1, 0, 0, 0, 0, 0, k_tau, m_tau);
    event.append(nu_tau, 1, 1, 0, 0, 0, 0, 0, k_nu, 0.);
    event.append(photon, 1, 1, 0, 0, 0, 0, 0, k_gamma, 0.);
    CHECK(chain.decays->polarisation(event, 2).pAbs2() == 0.);
}

TEST_CASE("tau -> N K, N rho, N K*, N mu nubar and nu_tau mu N follow the spin of the tau", "[spin]") {
    // D_s+ -> tau+ nu (helicity -1), m_N = 0.5 GeV: the HNL direction n in the tau frame against the tau polarisation P,
    // <n.P - L_tau alpha |P|^2 / 3> = 0 with alpha of tau- -> N X: closed forms for N h (at the mass of the K* or rho of the
    // event), alpha(N mu nubar) = -0.41141 and alpha(nu_tau mu N) = +0.67618 from explicit spinors (tau_expect.py)
    double m_N = 0.5;
    std::vector<std::pair<std::multiset<int>, double>> channels{{{hnl_id, -K_plus}, 0.}, {{hnl_id, -rho_plus}, 0.}, {{hnl_id, -K_star_plus}, 0.},
        {{hnl_id, muon, -nu_mu}, -0.41141}, {{nu_tau, muon, hnl_id}, 0.67618}};
    for (auto const& [channel, alpha_three] : channels) {
        INFO("tau- -> " << *channel.begin() << " " << *channel.rbegin());
        Chain chain(D_s, {-tau, nu_tau}, m_N, true, {}, false, 19, channel);
        auto& event = chain.pythia.event;
        Mean closure;
        for (int iev = 0; iev < 20000; ++iev) {
            int line = chain.next();
            REQUIRE(line > 0);
            int tau_line = event[line].mother1();
            auto const& tau_particle = event[tau_line];
            double alpha = alpha_three;
            if (tau_particle.daughterList().size() == 2) for (int daughter : tau_particle.daughterList()) if (daughter != line)
                alpha = tau_analysing_power(hnl::is_vector_meson(event[daughter].idAbs()), tau_particle.m(), m_N, event[daughter].m());
            auto P = in_hnl_frame(event, tau_line, chain.decays->polarisation(event, tau_line)).first;
            auto n = in_hnl_frame(event, line, event[line].p()).second;
            int L_tau = hnl::lepton_number(tau_particle.id());
            closure.add(scalar(n, P) - L_tau * alpha * scalar(P, P) / 3.);
        }
        INFO("<n.P - L alpha P^2 / 3> " << closure.mean() << " +- " << closure.error());
        CHECK_THAT(closure.mean(), WithinAbs(0., 5. * closure.error()));
    }
}

TEST_CASE("without hnl_spin the tau decays into the HNL unpolarised, as before", "[spin]") {
    // D_s+ -> tau+ nu, tau -> N pi at 1 GeV with hnl_spin = false: no polarisation, the HNL isotropic in the tau frame and
    // <E_N> in the D_s frame gamma E* (1.1704 GeV; with the spin 1.1501 GeV)
    double m_N = 1.;
    Chain chain(D_s, {-tau, nu_tau}, m_N, true, {}, false, 23, {hnl_id, -pi_plus}, false);
    auto& data = chain.pythia.particleData;
    auto& event = chain.pythia.event;
    double M = data.m0(D_s), m_tau = data.m0(tau), m_pi = data.m0(pi_plus);
    double p = std::sqrt(kallen(m_tau * m_tau, m_N * m_N, m_pi * m_pi)) / (2. * m_tau), p_tau = (M * M - m_tau * m_tau) / (2. * M);
    double E_expected = std::sqrt(p_tau * p_tau + m_tau * m_tau) * std::sqrt(p * p + m_N * m_N) / m_tau;
    Mean t_n, E_N;
    for (int iev = 0; iev < 20000; ++iev) {
        int line = chain.next();
        REQUIRE(line > 0);
        int tau_line = event[line].mother1();
        CHECK(chain.decays->polarisation(event, tau_line).pAbs2() == 0.);
        auto t = in_hnl_frame(event, tau_line, event[tau_line].p()).second;
        auto n = in_hnl_frame(event, line, event[line].p()).second;
        t_n.add(scalar(t, n));
        E_N.add(event[line].e());
    }
    INFO("<t.n> " << t_n.mean() << " +- " << t_n.error() << ", <E_N> " << E_N.mean() << " +- " << E_N.error() << " expected " << E_expected);
    CHECK_THAT(t_n.mean(), WithinAbs(0., 5. * t_n.error()));
    CHECK_THAT(E_N.mean(), WithinAbs(E_expected, 5. * E_N.error()));
}

TEST_CASE("a tau without a known production decays isotropically into the HNL", "[spin]") {
    // tau gun (as a tau from a W, a Z or a hadron without matrix element here): unpolarised, the HNL of tau -> N pi isotropic
    Chain chain(tau, {hnl_id, -pi_plus}, 1., true, {}, false);
    Mean cos;
    for (int iev = 0; iev < 20000; ++iev) {
        int line = chain.next(5.);
        REQUIRE(line > 0);
        CHECK(chain.decays->polarisation(chain.pythia.event, 1).pAbs2() == 0.);
        auto k = chain.pythia.event[line].p();
        k.bstback(chain.pythia.event[1].p(), chain.pythia.event[1].m());
        cos.add(cosine(k, chain.pythia.event[1].p()));
    }
    CHECK_THAT(cos.mean(), WithinAbs(0., 5. * cos.error()));
}

TEST_CASE("the widths of tau -> N rho and N K* integrate the vector current from the two-meson threshold", "[spin]") {
    // Against the Dalitz integral of the current (dalitz() with the tau decaying and the HNL in the place of the lepton: the
    // spin-summed trace is symmetric in the two fermions), normalised at m_N = 0, where the width is the narrow one of
    // 1805.08567 with g_V from tau -> nu V; open from m_N + m_1 + m_2 (1.50 GeV for pi pi0, 1.148 / 1.140 GeV for K+ pi0 / K0
    // pi+), beyond m_tau - m_V (1.00 / 0.89 GeV) where the narrow width closes
    Pythia8::Pythia pythia(hnl::xml_dir(), false);
    hnl::set_physics_inputs(pythia);
    hnl::set_pythia_quiet(pythia);
    pythia.readString("Print:quiet = on");
    pythia.readString("ProcessLevel:all = off");
    REQUIRE(pythia.init());
    auto& data = pythia.particleData;
    double m_tau = data.m0(tau);
    struct Case {
        int V;
        std::vector<std::array<int, 2>> pairs;
    };
    for (auto const& c : std::vector<Case>{{rho_plus, {{pi_plus, pi_0}}}, {K_star_plus, {{K_0, pi_plus}, {K_plus, pi_0}}}}) {
        double low = 10.;
        auto integral = [&](double m_N) {
            double result = 0.;
            for (auto [a, b] : c.pairs) {
                double ratio = 0.;
                hnl::for_each(*data.particleDataEntryPtr(c.V), [&](Pythia8::DecayChannel const& channel) {
                    if (products(channel) == std::multiset<int>{a, b}) ratio = channel.bRatio();
                });
                REQUIRE(ratio > 0.);
                low = std::min(low, data.m0(a) + data.m0(b));
                result += ratio * dalitz(data, c.V, m_tau, m_N, data.m0(a), data.m0(b));
            }
            return result;
        };
        double x = std::pow(data.m0(c.V) / m_tau, 2), at_zero = hnl::tau_meson_width(data, 0., c.V), integral_zero = integral(0.);
        double narrow = std::pow(hnl::decay_constant(c.V) / data.m0(c.V), 2) * std::pow(m_tau, 3) / (16. * M_PI) * std::pow(1. - x, 2) * (1. + 2. * x);
        CHECK_THAT(at_zero / narrow, WithinAbs(1., 1e-12));
        for (double m_N : {0.1, 0.3, 0.5, 0.7, 0.85, 0.9, 1., 1.1, 1.145, 1.2, 1.3, 1.4, 1.5, 1.6}) {
            double width = hnl::tau_meson_width(data, m_N, c.V), expected = integral(m_N);
            INFO("tau -> N " << c.V << " at m_N = " << m_N << ": " << width << ", Dalitz " << expected);
            CHECK((width > 0.) == (m_N < m_tau - low));
            if (expected == 0.) {
                CHECK(width == 0.);
                continue;
            }
            CHECK_THAT(width / at_zero / (expected / integral_zero), WithinAbs(1., 1e-6));
        }
    }
    // a massless HNL: Gamma(tau -> nu pi pi0) / Gamma(tau -> nu pi) of PDG 2025, 25.49 / 10.82 %
    double ratio = hnl::tau_meson_width(data, 0., rho_plus) / hnl::tau_meson_width(data, 0., pi_plus);
    CHECK_THAT(ratio / (0.2549 / 0.1082), WithinAbs(1., 0.005));
}

TEST_CASE("tau -> N rho and N K* decay into the pair of the vector current with the spin of the tau, and the HNL has its polarisation", "[spin]") {
    // D_s+ -> tau+ nu and D_s- -> tau- nubar (tau polarisation P = L_tau t, t the tau direction), tau -> N (V -> P_1 P_2) with the
    // rho+ or K*+ decaying. In the tau frame |M|^2 = |F(s)|^2 T(h, k_tau - L m_tau s, k_N), h = (p_1 - p_2)_T, T(h, a, b) = 2 (a h)
    // (b h) - h^2 (a b). Checked: every tau decays here (status 93, also beyond m_tau - m_V where the narrow width is closed),
    // m(V) = m(P_1 P_2) <= m_tau - m_N, four-momentum; <m(P P)> and <cos^2 theta*> (P_1 in the V frame against the V
    // direction) over the density of s, sum BR |F|^2 p*^3 / sqrt(s) p_N (a + b / 3), a = k_tau k_N, b = lambda(m_tau^2, m_N^2, s)
    // / 2 s, with cos^2 distributed as a + b cos^2 at each s; per event, with M(P) = A + P.W (A = T(h, k_tau, k_N), W = L m_tau
    // [2 (k_N h) h - h^2 k_N]), the directions x of (k_N h) h, of the HNL and of P_1 against the spin, <x.P - (x.W) |P|^2 / 3 A> =
    // 0 (<x.P> itself is up to 0.27, 0.13 and 0.015);
    // the polarisation of the HNL, P_N = L (m_N J / J.k_N - k_N / m_N) with J = 2 (k' h) h - h^2 k', k' = k_tau - L m_tau s,
    // and the muon of N -> mu pi along it
    struct Case {
        int parent, V;
        double m_N;
        int events;
        bool mu_pi;
    };
    for (auto const& c : std::vector<Case>{{D_s, rho_plus, 0.5, 20000, false}, {-D_s, rho_plus, 1., 20000, true}, {D_s, K_star_plus, 1., 20000, false},
                                           {-D_s, K_star_plus, 0.5, 20000, false}, {D_s, rho_plus, 1.45, 2000, false}}) {
        INFO("parent " << c.parent << ", tau -> N " << c.V << ", m_N = " << c.m_N);
        std::vector<std::multiset<int>> hnl_decays;
        if (c.mu_pi) hnl_decays = {{muon, pi_plus}, {-muon, -pi_plus}};
        Chain chain(c.parent, {-tau, nu_tau}, c.m_N, true, hnl_decays, c.mu_pi, 29, {hnl_id, -c.V});
        auto& data = chain.pythia.particleData;
        data.mayDecay(rho_plus, true);
        auto& event = chain.pythia.event;
        double m_tau = data.m0(tau), m_N = c.m_N;
        // expectations over s
        std::vector<std::array<double, 3>> pairs; // m_1, m_2, BR
        hnl::for_each(*data.particleDataEntryPtr(c.V), [&](Pythia8::DecayChannel const& channel) {
            if (channel.multiplicity() == 2 && data.spinType(channel.product(0)) == 1 && data.spinType(channel.product(1)) == 1)
                pairs.push_back({data.m0(channel.product(0)), data.m0(channel.product(1)), channel.bRatio()});
        });
        auto momentum = [](double m, double m_a, double m_b) { return std::sqrt(std::max(0., kallen(m * m, m_a * m_a, m_b * m_b))) / (2. * m); };
        auto expectation = [&](std::function<double(double, double, double)> const& f) { // int ds rho(s) f(s, a, b)
            double m_V = data.m0(c.V), Gamma = data.mWidth(c.V), low = 10.;
            for (auto const& pair : pairs) low = std::min(low, pair[0] + pair[1]);
            auto integrand = [&](double u) {
                double s = m_V * m_V + m_V * Gamma * std::tan(u), rho = 0.;
                for (auto const& pair : pairs)
                    rho += pair[2] * std::norm(hnl::vector_form_factor(data, c.V, s, pair[0], pair[1])) * std::pow(momentum(std::sqrt(s), pair[0], pair[1]), 3) / std::sqrt(s);
                double a = (m_tau * m_tau + m_N * m_N - s) / 2., b = kallen(m_tau * m_tau, m_N * m_N, s) / (2. * s);
                return rho * momentum(m_tau, m_N, std::sqrt(s)) * f(s, a, b) * m_V * Gamma / std::pow(std::cos(u), 2);
            };
            auto u = [&](double s) { return std::atan((s - m_V * m_V) / (m_V * Gamma)); };
            return boost::math::quadrature::gauss_kronrod<double, 61>::integrate(integrand, u(low * low), u(std::pow(m_tau - m_N, 2)), 15, 1e-11);
        };
        double norm = expectation([](double, double a, double b) { return a + b / 3.; });
        double m_expected = expectation([](double s, double a, double b) { return std::sqrt(s) * (a + b / 3.); }) / norm;
        double cos2_expected = expectation([](double, double a, double b) { return a / 3. + b / 5.; }) / norm;
        Mean m_PP, cos2, close_h, close_N, close_1, mu_closure;
        double alpha_mu = analysing_power(m_N, data.m0(muon), data.m0(pi_plus)), deviation = 0.;
        for (int iev = 0; iev < c.events; ++iev) {
            int line = chain.next();
            REQUIRE(line > 0);
            int tau_line = event[line].mother1();
            auto const& tau_particle = event[tau_line];
            REQUIRE(tau_particle.idAbs() == tau);
            int L = hnl::lepton_number(tau_particle.id()), V_line = 0;
            Pythia8::Vec4 sum;
            for (int daughter : tau_particle.daughterList()) {
                CHECK(event[daughter].statusAbs() == 93);
                sum += event[daughter].p();
                if (daughter != line) V_line = daughter;
            }
            CHECK_THAT((sum - tau_particle.p()).pAbs() + std::abs(sum.e() - tau_particle.e()), WithinAbs(0., 1e-9 * tau_particle.e()));
            auto pair = event[V_line].daughterList();
            REQUIRE(pair.size() == 2);
            if (event[pair[0]].idAbs() == photon || event[pair[1]].idAbs() == photon) continue; // V -> P gamma, 1e-3
            CHECK(event[pair[0]].statusAbs() == 93);
            auto in_tau = [&](Pythia8::Vec4 v) {
                v.bstback(tau_particle.p(), tau_particle.m());
                return v;
            };
            auto p_1 = in_tau(event[pair[0]].p()), p_2 = in_tau(event[pair[1]].p()), k_N = in_tau(event[line].p()), q = p_1 + p_2;
            double s = q.m2Calc();
            CHECK_THAT(std::sqrt(s), WithinAbs(event[V_line].m(), 1e-9));
            CHECK(std::sqrt(s) < m_tau - m_N);
            m_PP.add(std::sqrt(s));
            auto p_1_V = p_1;
            p_1_V.bstback(q, std::sqrt(s));
            cos2.add(std::pow(cosine(p_1_V, q), 2));
            auto t = tau_particle.p() / tau_particle.pAbs(); // D_s at rest
            Pythia8::Vec4 P(L * t.px(), L * t.py(), L * t.pz(), 0.), k_tau(0., 0., 0., m_tau);
            auto h = p_1 - p_2 - (p_1.m2Calc() - p_2.m2Calc()) / s * q;
            double A = 2. * (k_tau * h) * (k_N * h) - (h * h) * (k_tau * k_N);
            auto W = L * m_tau * (2. * (k_N * h) * h - (h * h) * k_N);
            auto closure = [&](Pythia8::Vec4 const& x) { return cosine(x, P) - scalar(x, W) / x.pAbs() / (3. * A); };
            close_h.add(closure((k_N * h) * h));
            close_N.add(closure(k_N));
            close_1.add(closure(p_1));
            auto k_prime = k_tau - L * m_tau * P;
            auto J = 2. * (k_prime * h) * h - (h * h) * k_prime;
            auto s_N = L * (m_N / (J * k_N) * J - k_N / m_N);
            auto s_N_code = in_tau(chain.decays->polarisation(event, line));
            for (int i = 0; i < 4; ++i) deviation = std::max(deviation, std::abs(s_N[i] - s_N_code[i]));
            if (c.mu_pi) for (int daughter : event[line].daughterList()) if (event[daughter].idAbs() == muon) {
                auto k_mu = in_tau(event[daughter].p()), s_rest = s_N;
                k_mu.bstback(k_N, m_N);
                s_rest.bstback(k_N, m_N);
                int L_D = event[daughter].id() > 0 ? 1 : -1;
                mu_closure.add(cosine(k_mu, s_rest) * s_rest.pAbs() - L_D * alpha_mu * scalar(s_rest, s_rest) / 3.);
            }
        }
        INFO("<m(P P)> " << m_PP.mean() << " +- " << m_PP.error() << " expected " << m_expected << ", <cos^2> " << cos2.mean() << " +- " << cos2.error() << " expected " << cos2_expected);
        INFO("closures h " << close_h.mean() << " +- " << close_h.error() << ", N " << close_N.mean() << " +- " << close_N.error() << ", P_1 " << close_1.mean() << " +- " << close_1.error());
        CHECK(m_PP.n > 0.99 * c.events);
        CHECK_THAT(m_PP.mean(), WithinAbs(m_expected, 5. * m_PP.error()));
        CHECK_THAT(cos2.mean(), WithinAbs(cos2_expected, 5. * cos2.error()));
        for (auto const* mean : {&close_h, &close_N, &close_1}) CHECK_THAT(mean->mean(), WithinAbs(0., 5. * mean->error()));
        CHECK(deviation < 1e-9);
        if (c.mu_pi) {
            INFO("muon closure " << mu_closure.mean() << " +- " << mu_closure.error());
            CHECK(mu_closure.n == m_PP.n);
            CHECK_THAT(mu_closure.mean(), WithinAbs(0., 5. * mu_closure.error()));
        }
    }
}

TEST_CASE("the matrix element of N -> l l' nu, nu l l and 3 nu integrates to the widths of NeutrinoResonance", "[spin]") {
    // nu_mu mu- mu+ and nu_tau tau- tau+ through W, Z and their interference, nu_tau mu- mu+, nu_mu e- e+, ... through the Z
    // alone, mu- e+ nu_e through the W alone; nu nu nubar with two identical neutrinos for alpha = beta (phase space halved)
    for (double m_N : {0.5, 1., 2., 4.}) {
        Chain chain(B_plus, {hnl_id, -muon}, m_N, true, {}, false);
        auto& data = chain.pythia.particleData;
        hnl::NeutrinoDecays decays(&data, &chain.pythia.rndm, &chain.pythia.coupSM);
        auto const& entry = *data.particleDataEntryPtr(hnl_id);
        double G_F2_U2 = std::pow(chain.pythia.coupSM.GF(), 2) * 1e-6;
        int tested = 0;
        hnl::for_each(entry, [&](Pythia8::DecayChannel const& channel) {
            auto kind = hnl::neutrino_channel(channel);
            if (channel.bRatio() <= 0. || (kind != hnl::NeutrinoChannel::leptons && kind != hnl::NeutrinoChannel::neutrino_leptons && kind != hnl::NeutrinoChannel::neutrinos)) return;
            std::vector<int> ids;
            std::vector<double> masses;
            for (int pos = 0; pos < channel.multiplicity(); ++pos) {
                ids.push_back(channel.product(pos));
                masses.push_back(data.m0(channel.product(pos)));
            }
            double symmetry = ids[0] == ids[1] ? 0.5 : 1.; // nu_alpha nu_alpha nubar_alpha
            INFO("m_N = " << m_N << ", HNL -> " << ids[0] << ' ' << ids[1] << ' ' << ids[2]);
            CHECK_THAT(symmetry * width(decays, kind, ids, masses, m_N, G_F2_U2) / (channel.bRatio() * entry.mWidth()), WithinAbs(1., 1e-6));
            ++tested;
        });
        CHECK(tested >= (m_N > 3.6 ? 28 : 20));
    }
}

TEST_CASE("N -> nu mu mu and N -> 3 nu have the energies and angles of the W and Z exchange", "[spin]") {
    // B+ -> mu+ N at 1 GeV, helicity h = +0.976 (first test). Products in the order of the channel, (nu, l-, l+) for L = +1
    // and (nubar, l+, l-) for L = -1; at fixed polarisation P the product i goes as 1 + L alpha_i P cos. <E*> and alpha of
    // nu, l, lbar from a Dalitz integral of the |M|^2 of the W and Z diagrams with explicit spinors (3 nu: muon decay);
    // phase space would give <E*> 0.307, 0.347, 0.347 GeV and no angle.
    std::map<std::string, std::array<double, 6>> expected{
        {"W + Z", {0.33101, 0.35183, 0.31716, -0.27818, -0.23201, 0.77223}}, // nu_mu mu- mu+
        {"Z", {0.32998, 0.33838, 0.33164, -0.36002, 0.22097, 0.41628}}, // nu_tau mu- mu+
        {"3 nu", {0.35, 0.35, 0.30, -1. / 3., -1. / 3., 1.}}}; // nu_alpha nu_beta nubar_beta
    Chain chain(B_plus, {hnl_id, -muon}, 1., true, {{nu_mu, muon, -muon}, {-nu_mu, -muon, muon}, {nu_tau, muon, -muon}, {-nu_tau, -muon, muon},
        {nu_mu, nu_mu, -nu_mu}, {-nu_mu, -nu_mu, nu_mu}, {nu_tau, nu_e, -nu_e}, {-nu_tau, -nu_e, nu_e}}, true, 11);
    std::map<std::pair<std::string, int>, std::array<Mean, 6>> found; // <E*> and closure <cos - L alpha h / 3> of the three
    for (int event = 0; event < 60000; ++event) {
        int line = chain.next(5.);
        REQUIRE(line > 0);
        auto const& event_record = chain.pythia.event;
        double h = helicity(event_record, line, chain.decays->polarisation(event_record, line));
        std::vector<int> daughters;
        int L = 0, charged = 0;
        for (int daughter : event_record[line].daughterList()) {
            daughters.push_back(daughter);
            L += hnl::lepton_number(event_record[daughter].id());
            if (event_record[daughter].isCharged()) ++charged;
        }
        REQUIRE(daughters.size() == 3);
        int nu = -1, same = -1, other = -1; // a neutrino with the lepton number L of the decay, the other product with L, the one with -L
        for (int daughter : daughters) {
            auto const& particle = event_record[daughter];
            if (hnl::lepton_number(particle.id()) != L) other = daughter;
            else if (hnl::is_light_neutrino(particle.idAbs()) && nu < 0) nu = daughter;
            else same = daughter;
        }
        REQUIRE((nu >= 0 && same >= 0 && other >= 0));
        std::string kind = charged == 0 ? "3 nu" : event_record[nu].idAbs() == nu_mu ? "W + Z" : "Z";
        auto& means = found[{kind, L}];
        auto const& alpha = expected[kind];
        int index = 0;
        for (int daughter : {nu, same, other}) {
            auto [k, z] = in_hnl_frame(event_record, line, event_record[daughter].p());
            means[index].add(k.e());
            means[index + 3].add((k.px() * z.px() + k.py() * z.py() + k.pz() * z.pz()) / k.pAbs() - L * alpha[index + 3] * h / 3.);
            ++index;
        }
    }
    for (auto const& [key, means] : found) {
        for (int index = 0; index < 3; ++index) {
            INFO(key.first << ", L = " << key.second << ", product " << index << ": <E*> " << means[index].mean() << " +- " << means[index].error() << " expected " << expected[key.first][index]
                << ", <cos - L alpha h / 3> " << means[index + 3].mean() << " +- " << means[index + 3].error());
            CHECK(means[index].n > 1000);
            CHECK_THAT(means[index].mean(), WithinAbs(expected[key.first][index], 5. * means[index].error()));
            CHECK_THAT(means[index + 3].mean(), WithinAbs(0., 5. * means[index + 3].error()));
        }
    }
    CHECK(found.size() == 6);
}

TEST_CASE("HNL decays keep their branching ratios when the channels without spin go back to Pythia", "[spin]") {
    // B- -> mu- N at 2 GeV (Majorana) and B+ -> mu+ N (Dirac). The quark channels have the lepton and the hadrons of the
    // fragmentation as products: counted together per lepton ({lepton, 0}). At 0.8 and 0.5 GeV (Majorana) with N -> mu rho, nu rho0 below m_l + m_rho, the rho+
    // stable (as in Chain: it keeps the mass of the vector current) or decaying. <m(rho+)> of N -> mu rho from the current.
    struct Case {
        int parent;
        bool majorana;
        double m_N;
        bool rho_decays;
        double m_rho;
    };
    for (auto [parent, majorana, m_N, rho_decays, m_rho] : std::vector<Case>{{-B_plus, true, 2., false, 0.79459}, {B_plus, false, 2., false, 0.79459},
             {-B_plus, true, 0.8, false, 0.56102}, {-B_plus, true, 0.8, true, 0.56102}, {-B_plus, true, 0.5, false, 0.34696}}) {
        INFO("parent " << parent << ", majorana " << majorana << ", m_N " << m_N << ", rho decays " << rho_decays);
        Chain chain(parent, {hnl_id, -muon}, m_N, majorana, {}, true, 3);
        auto& data = chain.pythia.particleData;
        data.mayDecay(rho_plus, rho_decays);
        auto const& entry = *data.particleDataEntryPtr(hnl_id);
        std::map<std::multiset<int>, double> expected;
        int handled = 0;
        hnl::NeutrinoDecays probe(&data, &chain.pythia.rndm, &chain.pythia.coupSM);
        auto quark_key = [](std::multiset<int> const& final_state) { // the lepton of a quark channel, and 0
            for (int id : final_state) if (hnl::is_lepton(std::abs(id))) return std::multiset<int>{id, 0};
            return std::multiset<int>{0};
        };
        hnl::for_each(entry, [&](Pythia8::DecayChannel const& channel) {
            if (channel.bRatio() <= 0.) return;
            auto kind = hnl::neutrino_channel(channel);
            bool quarks = kind == hnl::NeutrinoChannel::charged_quarks || kind == hnl::NeutrinoChannel::neutral_quarks;
            expected[quarks ? quark_key(products(channel)) : products(channel)] += channel.bRatio();
            if (probe.handles(kind)) ++handled;
        });
        REQUIRE(handled > 0);
        double mu_rho = expected[{muon, rho_plus}];
        CHECK(mu_rho > 0.);
        std::map<std::multiset<int>, int> found;
        Mean m_V;
        int const events = 40000;
        for (int event = 0; event < events; ++event) {
            int line = chain.next(5.);
            REQUIRE(line > 0);
            auto const& hnl = chain.pythia.event[line];
            REQUIRE(hnl.daughter1() > 0); // the HNL decays
            std::multiset<int> final_state;
            Pythia8::Vec4 sum;
            double charge = 0.;
            for (int daughter : hnl.daughterList()) {
                auto const& particle = chain.pythia.event[daughter];
                final_state.insert(particle.id());
                if (particle.idAbs() == rho_plus) m_V.add(particle.m());
                sum += particle.p();
                charge += particle.charge();
                CHECK((particle.vProd() - hnl.vDec()).pAbs() <= 1e-9 * (1. + hnl.vDec().pAbs()));
            }
            CHECK_THAT(charge, WithinAbs(0., 1e-9));
            CHECK((sum - hnl.p()).pAbs() <= 1e-9 * hnl.e());
            CHECK_THAT(sum.e(), WithinAbs(hnl.e(), 1e-9 * hnl.e()));
            int hadrons = 0;
            for (int id : final_state) if (!hnl::is_lepton(std::abs(id))) ++hadrons;
            ++found[final_state.size() >= 3 && hadrons >= 2 ? quark_key(final_state) : final_state];
        }
        for (auto const& [final_state, ratio] : expected) {
            INFO("HNL -> " << *final_state.begin() << " ... (" << final_state.size() << " products), BR " << ratio);
            double sigma = std::sqrt(ratio * (1. - ratio) / events);
            CHECK_THAT(double(found[final_state]) / events, WithinAbs(ratio, 5. * sigma + 1e-4));
        }
        for (auto const& [final_state, count] : found) {
            INFO("HNL -> " << *final_state.begin() << ", " << *final_state.rbegin() << " (" << final_state.size() << " products), " << count << " times");
            CHECK(expected.count(final_state) == 1);
        }
        INFO("<m(rho+)> " << m_V.mean() << " +- " << m_V.error() << " of " << m_V.n);
        CHECK_THAT(m_V.mean(), WithinAbs(m_rho, 5. * m_V.error()));
    }
}

TEST_CASE("the quarks of N -> l U Dbar and nu q qbar follow the spin of the HNL and fragment into hadrons", "[spin]") {
    // B+ -> mu+ N at 2.5 GeV (Majorana). The charged lepton of N -> mu- u dbar and the neutrino of N -> nu u ubar go along
    // the spin with the analysing power of their matrix element (both
    // with the hadronic mass of tau decays, MultiHadrons.hh); the
    // charge conjugates (L = -1) the opposite way. The products of the HNL are the lepton and the hadrons of the
    // fragmentation of the quarks.
    double m_N = 2.5;
    Chain chain(B_plus, {hnl_id, -muon}, m_N, true, {{-down, up, muon}, {down, -up, -muon}, {nu_mu, up, -up}, {-nu_mu, -up, up}}, true, 13);
    auto& data = chain.pythia.particleData;
    hnl::NeutrinoDecays decays(&data, &chain.pythia.rndm, &chain.pythia.coupSM);
    // the positron of N -> mu- e+ nu_e has alpha = 1 up to m_e^2 / E_e^2 (as in the test above): checks the integral
    CHECK_THAT(analysing_power(decays, hnl::NeutrinoChannel::leptons, {-electron, nu_e, muon}, {data.m0(electron), 0., data.m0(muon)}, m_N, 0), WithinAbs(1., 1e-3));
    double alpha_charged = multi_hadron_analysing_power(m_N, data.m0(muon));
    double alpha_neutral = multi_hadron_analysing_power(m_N, 0., hnl::Current::light);
    INFO("alpha of mu in mu- u dbar " << alpha_charged << ", of nu in nu u ubar " << alpha_neutral);
    std::map<std::pair<bool, int>, Mean> closure; // (charged, L)
    for (int event = 0; event < 40000; ++event) {
        int line = chain.next(5.);
        REQUIRE(line > 0);
        auto const& event_record = chain.pythia.event;
        auto const& hnl = event_record[line];
        auto daughters = hnl.daughterList();
        REQUIRE(daughters.size() >= 3);
        int lepton = -1, hadrons = 0;
        Pythia8::Vec4 sum;
        double charge = 0.;
        for (int daughter : daughters) {
            auto const& particle = event_record[daughter];
            CHECK(particle.statusAbs() == 93);
            CHECK(particle.colType() == 0);
            sum += particle.p();
            charge += particle.charge();
            if (hnl::is_lepton(particle.idAbs())) {
                CHECK(lepton < 0);
                lepton = daughter;
            } else ++hadrons;
        }
        REQUIRE(lepton >= 0);
        CHECK(hadrons >= 2);
        CHECK((sum - hnl.p()).pAbs() <= 1e-6 * hnl.e());
        CHECK_THAT(sum.e(), WithinAbs(hnl.e(), 1e-6 * hnl.e()));
        CHECK_THAT(charge, WithinAbs(0., 1e-9));
        bool charged = event_record[lepton].isCharged();
        int L = event_record[lepton].id() > 0 ? 1 : -1;
        double h = helicity(event_record, line, chain.decays->polarisation(event_record, line));
        auto [k, z] = in_hnl_frame(event_record, line, event_record[lepton].p());
        closure[{charged, L}].add(cosine(k, z) - L * (charged ? alpha_charged : alpha_neutral) * h / 3.);
    }
    CHECK(closure.size() == 4);
    for (auto const& [key, mean] : closure) {
        INFO((key.first ? "mu- u dbar" : "nu u ubar") << ", L = " << key.second << ": <cos - L alpha h / 3> " << mean.mean() << " +- " << mean.error());
        CHECK(mean.n > 1000);
        CHECK_THAT(mean.mean(), WithinAbs(0., 5. * mean.error()));
    }
}

TEST_CASE("N -> nu q qbar has the chiral couplings of the Z", "[spin]") {
    // the matrix element integrated with the running quark masses of the widths: nu u ubar : nu d dbar as in the decay table
    for (double m_N : {2.5, 4.}) {
        Chain chain(B_plus, {hnl_id, -muon}, m_N, true, {}, false);
        auto& data = chain.pythia.particleData;
        auto& settings = chain.pythia.settings;
        hnl::NeutrinoDecays decays(&data, &chain.pythia.rndm, &chain.pythia.coupSM);
        std::map<int, double> ratio;
        hnl::for_each(*data.particleDataEntryPtr(hnl_id), [&](Pythia8::DecayChannel const& channel) {
            if (products(channel) == std::multiset<int>{nu_mu, hnl::pdg::up, -hnl::pdg::up}) ratio[hnl::pdg::up] = channel.bRatio();
            if (products(channel) == std::multiset<int>{nu_mu, hnl::pdg::down, -hnl::pdg::down}) ratio[hnl::pdg::down] = channel.bRatio();
        });
        REQUIRE(ratio[hnl::pdg::down] > 0.);
        double m_u = settings.parm("ParticleData:muRun"), m_d = settings.parm("ParticleData:mdRun");
        double up = width(decays, hnl::NeutrinoChannel::neutral_quarks, {nu_mu, hnl::pdg::up, -hnl::pdg::up}, {0., m_u, m_u}, m_N, 1.);
        double down = width(decays, hnl::NeutrinoChannel::neutral_quarks, {nu_mu, hnl::pdg::down, -hnl::pdg::down}, {0., m_d, m_d}, m_N, 1.);
        INFO("m_N = " << m_N);
        CHECK_THAT(up / down, WithinAbs(ratio[hnl::pdg::up] / ratio[hnl::pdg::down], 1e-6 * ratio[hnl::pdg::up] / ratio[hnl::pdg::down]));
    }
}

TEST_CASE("spin-one mesons from HNL decays decay with the correlation to the lepton and the spin of the HNL", "[spin]") {
    // B+ -> mu+ N (Majorana). The V of N -> l V or nu V0 decays when Pythia reaches it, here if its decay is known. Per
    // event, the angle of the lepton to the spin closes with the analysing power of the V summed over its decays. With
    // A_ij = T(e_i, e_j) (lepton_form, e_i the unit vectors of the V frame) the chain has |M|^2 = sum_j T(J_j, J_j), so the
    // direction n of the decay in the V frame goes as n A n (two or three pseudoscalars: the pseudoscalar, the normal of the
    // plane) or as tr A - n A n (photon), and (n u)^2 with u the lepton direction there has the mean
    // (2 u A u + tr A) / (5 tr A) or (2 tr A - u A u) / (5 tr A); a lepton pair of mass m_l each and energy E: E^2 (tr A -
    // n A n) + m_l^2 n A n. The V decays keep the branching ratios of the table (not those of the a_1, picked with
    // Pythia's mass-dependent widths).
    struct Case {
        double m_N;
        std::vector<std::multiset<int>> decays;
        int V;
        bool ratios;
    };
    std::vector<Case> cases{{3., {{muon, D_star_plus}, {-muon, -D_star_plus}}, D_star_plus, true},
        {3., {{muon, D_s_star}, {-muon, -D_s_star}}, D_s_star, true},
        {2., {{nu_mu, omega}, {-nu_mu, omega}, {nu_tau, omega}, {-nu_tau, omega}}, omega, true},
        {2., {{nu_mu, phi}, {-nu_mu, phi}, {nu_tau, phi}, {-nu_tau, phi}}, phi, true},
        {4., {{nu_mu, J_psi}, {-nu_mu, J_psi}, {nu_tau, J_psi}, {-nu_tau, J_psi}}, J_psi, false},
        {2., {{muon, a_1_plus}, {-muon, -a_1_plus}}, a_1_plus, false}};
    for (auto const& [m_N, decays, V_id, ratios] : cases) {
        INFO("V " << V_id << " at m_N = " << m_N);
        Chain chain(B_plus, {hnl_id, -muon}, m_N, true, decays, true, 17);
        auto& data = chain.pythia.particleData;
        for (int id : std::vector<int>{V_id, rho_plus, rho_0}) data.mayDecay(id, true);
        auto& event = chain.pythia.event;
        std::map<int, Mean> lepton_closure;
        std::map<std::string, Mean> decay_closure;
        std::map<std::multiset<int>, int> found;
        int const events = 20000;
        for (int iev = 0; iev < events; ++iev) {
            int line = chain.next(5.);
            REQUIRE(line > 0);
            auto const& hnl = event[line];
            REQUIRE(hnl.daughter2() == hnl.daughter1() + 1);
            auto const& lepton = event[hnl.daughter1()];
            int V_line = hnl.daughter2();
            auto const& V = event[V_line];
            REQUIRE(V.idAbs() == V_id);
            REQUIRE(V.status() < 0);
            auto children = V.daughterList();
            std::multiset<int> products_V;
            Pythia8::Vec4 sum;
            for (int child : children) {
                products_V.insert(event[child].idAbs());
                sum += event[child].p();
            }
            CHECK((sum - V.p()).pAbs() <= 1e-6 * V.e());
            ++found[products_V];
            int L = lepton.id() > 0 ? 1 : -1;
            auto s = chain.decays->polarisation(event, line);
            double h = helicity(event, line, s);
            auto [k_l, z] = in_hnl_frame(event, line, lepton.p());
            lepton_closure[L].add(cosine(k_l, z) - L * vector_analysing_power(m_N, lepton.m(), V.m()) * h / 3.);
            std::vector<int> ids;
            for (int child : children) ids.push_back(event[child].id());
            auto kind = hnl::vector_decay(data, ids);
            // decayed here (93), unless Pythia has decayed a channel without known correlation (omega -> pi0 e+ e-, J/psi ->
            // q qbar -> hadrons)
            if (event[children[0]].statusAbs() != 93) {
                INFO("Pythia: V -> " << ids[0] << " " << ids[1] << (ids.size() > 2 ? " " + std::to_string(ids[2]) : std::string()));
                CHECK((kind == hnl::VectorDecay::unknown || V_id == J_psi));
                continue;
            }
            if (kind == hnl::VectorDecay::unknown || kind == hnl::VectorDecay::vector_pseudoscalar) continue;
            // everything in the HNL rest frame
            auto rest = [&](Pythia8::Vec4 v) {
                v.bstback(hnl.p(), hnl.m());
                return v;
            };
            Pythia8::Vec4 k_N(0., 0., 0., hnl.m()), q = rest(V.p());
            auto s_rest = rest(s);
            auto k = k_N - double(L) * hnl.m() * s_rest;
            auto k_lepton = rest(lepton.p());
            std::array<Pythia8::Vec4, 3> e{Pythia8::Vec4(1., 0., 0., 0.), Pythia8::Vec4(0., 1., 0., 0.), Pythia8::Vec4(0., 0., 1., 0.)};
            for (auto& v : e) v.bst(q, V.m());
            double A[3][3], trace = 0.;
            for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) A[i][j] = lepton_form(e[i], e[j], k_lepton, k);
            for (int i = 0; i < 3; ++i) trace += A[i][i];
            auto in_V = [&](Pythia8::Vec4 v) {
                v.bstback(q, V.m());
                return v;
            };
            auto u = in_V(k_lepton);
            u /= u.pAbs();
            Pythia8::Vec4 n;
            std::string name;
            int pick = 0;
            if (kind == hnl::VectorDecay::three_pseudoscalars) {
                n = Pythia8::cross3(in_V(rest(event[children[0]].p())), in_V(rest(event[children[1]].p())));
                name = "three pseudoscalars";
            } else {
                if (kind == hnl::VectorDecay::pseudoscalar_photon && event[children[0]].id() != 22) pick = 1;
                if (kind == hnl::VectorDecay::leptons && event[children[0]].id() < 0) pick = 1;
                n = in_V(rest(event[children[pick]].p()));
                name = kind == hnl::VectorDecay::two_pseudoscalars ? "two pseudoscalars" : kind == hnl::VectorDecay::pseudoscalar_photon ? "photon" : "leptons";
            }
            n /= n.pAbs();
            double nu = n.px() * u.px() + n.py() * u.py() + n.pz() * u.pz();
            double uAu = 0.;
            double uv[3] = {u.px(), u.py(), u.pz()};
            for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) uAu += uv[i] * A[i][j] * uv[j];
            double expected;
            if (kind == hnl::VectorDecay::two_pseudoscalars || kind == hnl::VectorDecay::three_pseudoscalars) expected = (2. * uAu + trace) / (5. * trace);
            else if (kind == hnl::VectorDecay::pseudoscalar_photon) expected = (2. * trace - uAu) / (5. * trace);
            else {
                double E2 = std::pow(V.m() / 2., 2), m2 = std::pow(event[children[0]].m(), 2);
                expected = (E2 * (4. * trace - 2. * uAu) + m2 * (2. * uAu + trace)) / 15. / ((2. * E2 + m2) * trace / 3.);
            }
            decay_closure[name].add(nu * nu - expected);
        }
        for (int L : {1, -1}) {
            INFO("L = " << L << ": lepton " << lepton_closure[L].mean() << " +- " << lepton_closure[L].error());
            CHECK(lepton_closure[L].n > events / 4);
            CHECK_THAT(lepton_closure[L].mean(), WithinAbs(0., 5. * lepton_closure[L].error()));
        }
        CHECK(!decay_closure.empty());
        for (auto const& [name, mean] : decay_closure) {
            if (mean.n < 100) continue; // rare decays (omega -> e+ e-)
            INFO(name << ": <(n u)^2 - expected> " << mean.mean() << " +- " << mean.error() << " (" << mean.n << " decays)");
            CHECK_THAT(mean.mean(), WithinAbs(0., 5. * mean.error()));
        }
        if (!ratios) continue;
        std::map<std::multiset<int>, double> expected;
        hnl::for_each(*data.particleDataEntryPtr(V_id), [&](Pythia8::DecayChannel const& channel) {
            std::multiset<int> products_V;
            for (int pos = 0; pos < channel.multiplicity(); ++pos) products_V.insert(std::abs(channel.product(pos)));
            expected[products_V] += channel.bRatio();
        });
        for (auto const& [products_V, ratio] : expected) {
            INFO(V_id << " -> " << *products_V.begin() << " ... " << *products_V.rbegin() << ": " << found[products_V] << " of " << events << ", BR " << ratio);
            CHECK_THAT(double(found[products_V]) / events, WithinAbs(ratio, 5. * std::sqrt(ratio * (1. - ratio) / events) + 1e-3));
        }
    }
}

TEST_CASE("an HNL from a particle gun decays with the helicity pol() it is given", "[spin]") {
    // N -> mu- pi+ (L = +1) of an HNL with helicity h: <cos> of the muon to the HNL direction is alpha h / 3 in its rest frame
    Chain chain(B_0, {hnl_id, -muon, -D_plus}, 1., true, {{muon, pi_plus}, {-muon, -pi_plus}}, true, 19);
    auto& pythia = chain.pythia;
    double alpha = analysing_power(1., pythia.particleData.m0(muon), pythia.particleData.m0(pi_plus));
    for (double h : {1., -1., 0.5}) {
        std::map<int, Mean> closure;
        for (int event = 0; event < 20000; ++event) {
            pythia.event.reset();
            pythia.event.append(hnl_id, 1, 0, 0, 0., 0., 3., std::sqrt(10.), 1.);
            pythia.event[1].pol(h);
            REQUIRE(pythia.next());
            auto s = chain.decays->polarisation(pythia.event, 1); // the gun has no mother: helicity in the frame of the event
            s.bstback(pythia.event[1].p(), 1.);
            CHECK_THAT(s.pz(), WithinAbs(h, 1e-9));
            for (int line : pythia.event[1].daughterList()) if (pythia.event[line].idAbs() == muon) {
                auto k = pythia.event[line].p();
                k.bstback(pythia.event[1].p(), 1.);
                int L = pythia.event[line].id() > 0 ? 1 : -1;
                closure[L].add(k.pz() / k.pAbs() - L * alpha * h / 3.);
            }
        }
        for (auto const& [L, mean] : closure) {
            INFO("h = " << h << ", L = " << L << ": " << mean.mean() << " +- " << mean.error());
            CHECK(mean.n > 5000);
            CHECK_THAT(mean.mean(), WithinAbs(0., 5. * mean.error()));
        }
    }
}

TEST_CASE("a Dirac HNL from tau+ is an Nbar and decays only into mu+ pi-, a Majorana one into both with opposite angles", "[spin]") {
    // D_s+ -> tau+ nu, tau+ -> Nbar pi+ (the tau polarised by its production), N -> mu pi at 1 GeV, and the CP conjugate:
    // the muon in the HNL frame follows the polarisation of the HNL from the polarised tau, with the analysing power of
    // N -> l P and the sign of the lepton number of the decay; Dirac: only the HNL of the production lepton number and
    // only its lepton-number conserving decay
    double m_N = 1.;
    for (auto [parent, majorana] : std::vector<std::pair<int, bool>>{{D_s, false}, {-D_s, false}, {D_s, true}, {-D_s, true}}) {
        INFO("parent " << parent << ", majorana " << majorana);
        Chain chain(parent, {-tau, nu_tau}, m_N, majorana, {{muon, pi_plus}, {-muon, -pi_plus}}, true, 31, {hnl_id, -pi_plus});
        double alpha = analysing_power(m_N, chain.pythia.particleData.m0(muon), chain.pythia.particleData.m0(pi_plus));
        int L_N = parent > 0 ? -1 : 1; // tau+ -> Nbar pi+: the HNL is created like an antineutrino
        std::map<int, Mean> cos, closure;
        std::set<int> hnl_ids;
        Mean helicities;
        for (int event = 0; event < 20000; ++event) {
            int line = chain.next(10.);
            REQUIRE(line > 0);
            auto const& hnl = chain.pythia.event[line];
            hnl_ids.insert(hnl.id());
            REQUIRE(hnl.daughter2() == hnl.daughter1() + 1);
            int mu = chain.pythia.event[hnl.daughter1()].idAbs() == muon ? hnl.daughter1() : hnl.daughter2();
            auto [k_mu, z] = in_hnl_frame(chain.pythia.event, line, chain.pythia.event[mu].p());
            double c = (k_mu.px() * z.px() + k_mu.py() * z.py() + k_mu.pz() * z.pz()) / k_mu.pAbs();
            int L = chain.pythia.event[mu].id() > 0 ? 1 : -1;
            double h = helicity(chain.pythia.event, line, chain.decays->polarisation(chain.pythia.event, line));
            helicities.add(h);
            cos[L].add(c);
            closure[L].add(c - L * alpha * h / 3.);
        }
        CHECK_THAT(helicities.mean(), WithinAbs(-L_N, 0.002)); // m_pi << m_tau: nearly a pure helicity state
        for (auto const& [L, mean] : closure) {
            INFO("L = " << L << ": <cos> " << cos[L].mean() << ", closure " << mean.mean() << " +- " << mean.error());
            CHECK(cos[L].n > 5000);
            CHECK_THAT(mean.mean(), WithinAbs(0., 5. * mean.error()));
        }
        if (majorana) {
            CHECK(cos.size() == 2);
            CHECK(hnl_ids == std::set<int>{hnl_id});
        } else {
            CHECK(cos.size() == 1);
            CHECK(cos.count(L_N) == 1);
            CHECK(hnl_ids == std::set<int>{L_N * hnl_id});
        }
    }
}

TEST_CASE("a tau from W -> tau nu has helicity -1 for tau- and +1 for tau+, also as a copy of itself", "[spin]") {
    // W at 30 GeV along (1, 2, 2) / 3, tau of random direction in the W frame, tau- -> N pi- at 1 GeV: the HNL direction
    // against the polarisation of the tau as in the D_s test, <n.P - L alpha |P|^2 / 3> = 0
    double m_N = 1.;
    Chain chain(tau, {hnl_id, -pi_plus}, m_N, true, {}, false, 37);
    auto& event = chain.pythia.event;
    auto& data = chain.pythia.particleData;
    double m_W = data.m0(W_plus), m_tau = data.m0(tau), p_W = 30.;
    double alpha = tau_analysing_power(false, m_tau, m_N, data.m0(pi_plus));
    Pythia8::Vec4 W(p_W / 3., 2. * p_W / 3., 2. * p_W / 3., std::sqrt(p_W * p_W + m_W * m_W));
    for (int L_tau : {1, -1}) for (bool copy : {false, true}) {
        INFO("tau lepton number " << L_tau << (copy ? ", copy of the tau" : ""));
        Mean h, closure;
        for (int iev = 0; iev < 20000; ++iev) {
            event.reset();
            auto [k_tau, k_nu] = chain.pythia.rndm.phaseSpace2(m_W, m_tau, 0.);
            k_tau.bst(W, m_W);
            k_nu.bst(W, m_W);
            event.append(-L_tau * W_plus, -22, 0, 0, 2, 3, 0, 0, W, m_W);
            int tau_line = event.append(L_tau * tau, copy ? -23 : 23, 1, 0, 0, 0, 0, 0, k_tau, m_tau);
            event.append(-L_tau * nu_tau, 23, 1, 0, 0, 0, 0, 0, k_nu, 0.);
            if (copy) { // a recoil copy, as after the shower
                int last = event.append(L_tau * tau, 52, tau_line, tau_line, 0, 0, 0, 0, k_tau, m_tau);
                event[tau_line].daughters(last, last);
                tau_line = last;
            }
            REQUIRE(chain.pythia.next());
            auto const& tau_particle = event[tau_line];
            REQUIRE(tau_particle.daughter1() > 0);
            int line = 0;
            for (int daughter : tau_particle.daughterList()) if (event[daughter].idAbs() == hnl_id) line = daughter;
            REQUIRE(line > 0);
            auto s = chain.decays->polarisation(event, tau_line);
            CHECK_THAT(s * tau_particle.p(), WithinAbs(0., 1e-9 * tau_particle.e()));
            auto s_W = s, k = tau_particle.p();
            s_W.bstback(W, m_W);
            k.bstback(W, m_W);
            h.add((s_W.px() * k.px() + s_W.py() * k.py() + s_W.pz() * k.pz()) / k.pAbs() * m_tau / k.e()); // helicity in the W frame
            auto P = s, n = event[line].p(); // both in the tau frame by the same boost (a detour through the W frame rotates)
            P.bstback(tau_particle.p(), tau_particle.m());
            n.bstback(tau_particle.p(), tau_particle.m());
            closure.add(scalar(n, P) / n.pAbs() - L_tau * alpha * scalar(P, P) / 3.);
        }
        INFO("<h_tau> " << h.mean() << ", closure " << closure.mean() << " +- " << closure.error());
        CHECK_THAT(h.mean(), WithinAbs(-L_tau, 1e-9));
        CHECK_THAT(closure.mean(), WithinAbs(0., 5. * closure.error()));
    }
}
