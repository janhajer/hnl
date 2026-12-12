// Widths of MesonResonance and BaryonResonance for an HNL of negligible mass with |U|^2 = 1, which are the SM widths with a
// massless neutrino, against measured branching ratios (PDG 2025) and published lattice QCD rates; and the B -> D(*) l N
// widths of a heavy HNL against their zero-recoil limit.

#include <cmath>
#include <map>
#include <memory>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "BaryonDecays.hh"
#include "ExcitedCharm.hh"
#include "FormFactors.hh"
#include "MesonDecays.hh"
#include "ResonanceWidths.hh"
#include "id.hh"
#include "pythia.hh"

using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;
using hnl::cube;
using hnl::sqr;

namespace {

double const hbar = 6.582119569e-25; // GeV s

struct Result {
    double width;    // GeV
    double V2;       // |V_CKM|^2 of Pythia, as set by hnl::set_physics_inputs
    double tau0;     // c tau of the parent [mm] before the HNL channels, as set by hnl::set_physics_inputs
    double GF;       // GeV^-2
    double m_parent; // masses [GeV] of Pythia's particle data, used by the code
    double m_daughter;
    double m_lepton;
};

// Gamma(parent -> [daughter] lepton N) for an HNL of mass m_N [GeV]; daughter 0: two-body decay; up and down: the quarks
// of the CKM element
Result hnl_width(int parent, int daughter, int lepton, int up, int down, double m_N = 1e-4) {
    Pythia8::Pythia pythia(hnl::xml_dir(), false);
    hnl::set_pythia_branching_ratios(pythia);
    for (auto hnl : hnl::heavy_neutral_leptons()) hnl::set_pythia_stable(pythia, hnl, m_N);
    auto resonance = std::make_shared<hnl::MesonResonance>(pythia, hnl::neutrino_coupling(1.), parent);
    auto tau0 = pythia.particleData.tau0(parent);
    pythia.addResonancePtr(resonance);
    pythia.init();
    auto& particle = *pythia.particleData.particleDataEntryPtr(parent);
    auto hnl = lepton - hnl::pdg::electron + hnl::pdg::N_e; // the HNL of the lepton flavour
    double width = 0.;
    bool found = false;
    for (auto i = 0; i < particle.sizeChannels(); ++i) {
        auto const& channel = particle.channel(i);
        if (channel.multiplicity() != (daughter == 0 ? 2 : 3)) continue;
        if (std::abs(channel.product(0)) != hnl || std::abs(channel.product(1)) != lepton) continue;
        if (daughter != 0 && std::abs(channel.product(2)) != daughter) continue;
        width += channel.bRatio() * particle.mWidth();
        found = true;
    }
    if (found) return {width, pythia.coupSM.V2CKMid(up, down), tau0, pythia.coupSM.GF(),
                       particle.m0(), daughter == 0 ? 0. : pythia.particleData.m0(daughter), pythia.particleData.m0(lepton)};
    FAIL("channel not found");
    return {};
}

// branching ratio with the lifetime of hnl::set_physics_inputs
double branching_ratio(Result const& result) {
    return result.width / hnl::tau_to_Gamma(result.tau0);
}

// Gamma / |V|^2 [1/s]
double reduced_width(Result const& result) {
    return result.width / result.V2 / hbar;
}

double kallen(double a, double b, double c) {
    return sqr(a) + sqr(b) + sqr(c) - 2 * (a * b + a * c + b * c);
}

// Zero-recoil limit of Gamma(B -> H l N) for the SM current with |U|^2 = 1 (unpublished calculation by S. Biondini and
// J. Hajer): with w = v.v', for a single HNL mass eigenstate (Dirac or Majorana)
//   dGamma / dw = m_H^3 / (2 pi^2) sqrt(w^2 - 1) rho(q^2),
//   rho_F  = lambda^1/2 / (4 pi q^4) [(q^2 - m_+^2) |m_- a_V|^2 + (q^2 - m_-^2) |m_+ b_V|^2],
//   rho_GT = lambda^1/2 / (4 pi q^4) [(q^2 - m_-^2) (2 q^2 + m_+^2) |a_A|^2 + (q^2 - m_+^2) (2 q^2 + m_-^2) |b_A|^2],
// m_+- = m_l +- m_N, lambda = lambda(q^2, m_l^2, m_N^2). The Fermi (vector) source produces only H = D, the Gamow-Teller
// (axial-vector) source only H = D*. For the SM current J_V = -J_A = G_F V U / sqrt2 l gamma (1 - gamma_5) N, so
// a_V = -b_V = -a_A = b_A = eta G_F V U / sqrt2, with the zero-recoil normalisations taken from the form factors of the
// code at q^2_max = (m_B - m_H)^2: eta_V = (m_B + m_D) f_0 / (2 sqrt(m_B m_D)) and eta_A = (m_B + m_D*) A_1 / (2 sqrt(m_B
// m_D*)). The limit holds up to relative corrections of order w_max - 1.
double zero_recoil_width(Result const& r, int parent, int daughter, double m_N) {
    auto m_B = r.m_parent;
    auto m_H = r.m_daughter;
    auto m_l = r.m_lepton;
    auto q2_max = sqr(m_B - m_H);
    auto vector = hnl::is_vector_meson(daughter);
    auto eta = (m_B + m_H) / 2 / std::sqrt(m_B * m_H) * (vector
        ? hnl::vector_form_factors(parent, daughter, q2_max, m_B, m_H)[2]
        : hnl::pseudoscalar_form_factors(parent, daughter, q2_max, m_B, m_H)[1]);
    auto coupling2 = sqr(eta * r.GF) * r.V2 / 2;
    auto m_p2 = sqr(m_l + m_N);
    auto m_m2 = sqr(m_l - m_N);
    auto rho = [&](double q2) {
        auto bracket = vector
            ? (q2 - m_m2) * (2 * q2 + m_p2) + (q2 - m_p2) * (2 * q2 + m_m2)
            : (q2 - m_p2) * m_m2 + (q2 - m_m2) * m_p2;
        return std::sqrt(std::max(kallen(q2, sqr(m_l), sqr(m_N)), 0.)) / (4 * M_PI * sqr(q2)) * coupling2 * bracket;
    };
    auto w_max = (sqr(m_B) + sqr(m_H) - m_p2) / (2 * m_B * m_H);
    // w = 1 + (w_max - 1) (1 - cos theta) / 2 removes the square-root end points
    auto n = 2000;
    auto sum = 0.;
    for (auto i = 0; i < n; ++i) {
        auto theta = M_PI * (i + .5) / n;
        auto w = 1 + (w_max - 1) * (1 - std::cos(theta)) / 2;
        auto q2 = sqr(m_B) + sqr(m_H) - 2 * m_B * m_H * w;
        sum += (w_max - 1) / 2 * std::sin(theta) * std::sqrt(sqr(w) - 1) * rho(q2);
    }
    return cube(m_H) / (2 * sqr(M_PI)) * sum * M_PI / n;
}

// HNL mass for which w_max = 1 + delta
double endpoint_mass(Result const& r, double delta) {
    auto q2_min = sqr(r.m_parent) + sqr(r.m_daughter) - 2 * r.m_parent * r.m_daughter * (1 + delta);
    return std::sqrt(q2_min) - r.m_lepton;
}

// Gamma / Gamma_zero-recoil - 1 at w_max = 1 + delta
double endpoint_deviation(int parent, int daughter, int lepton, double delta) {
    auto masses = hnl_width(parent, daughter, lepton, hnl::pdg::charm, hnl::pdg::bottom);
    auto m_N = endpoint_mass(masses, delta);
    auto result = hnl_width(parent, daughter, lepton, hnl::pdg::charm, hnl::pdg::bottom, m_N);
    return result.width / zero_recoil_width(result, parent, daughter, m_N) - 1;
}

}

TEST_CASE("Pythia inputs are replaced", "[inputs]") {
    using namespace hnl::pdg;
    auto result = hnl_width(B_c, J_psi, muon, charm, bottom);
    CHECK_THAT(result.V2, WithinRel(sqr(0.04183), 1e-6));
    CHECK_THAT(result.tau0, WithinRel(0.15289, 1e-6));
}

// Measured branching ratios include radiative and short-distance electroweak corrections that the code does not have
// (about 1-3 %); the tolerances allow for these and for the uncertainties of the form factors.

TEST_CASE("two-body decays reproduce the measured branching ratios", "[widths]") {
    using namespace hnl::pdg;
    CHECK_THAT(branching_ratio(hnl_width(pi_plus, 0, muon, up, down)), WithinRel(0.99988, 3e-2));
    CHECK_THAT(branching_ratio(hnl_width(K_plus, 0, muon, up, strange)), WithinRel(0.6356, 3e-2));
    CHECK_THAT(branching_ratio(hnl_width(D_s, 0, muon, charm, strange)), WithinRel(5.35e-3, 5e-2));
}

TEST_CASE("J/psi and Upsilon -> N nubar, N nu through the neutral current, 1805.08567 app. D per flavour", "[widths]") {
    using namespace hnl::pdg;
    for (int onium : {J_psi, Upsilon}) for (double m_N : {1e-4, 1.5}) {
        INFO(onium << " at m_N = " << m_N);
        Pythia8::Pythia pythia(hnl::xml_dir(), false);
        hnl::set_pythia_branching_ratios(pythia);
        pythia.readString("Print:quiet = on");
        for (auto hnl : hnl::heavy_neutral_leptons()) hnl::set_pythia_stable(pythia, hnl, m_N);
        pythia.addResonancePtr(std::make_shared<hnl::MesonResonance>(pythia, hnl::neutrino_coupling(1.), onium));
        pythia.init();
        auto const& particle = *pythia.particleData.particleDataEntryPtr(onium);
        double ee = 0., N_nubar = 0., N_nu = 0.;
        for (int i = 0; i < particle.sizeChannels(); ++i) {
            auto const& channel = particle.channel(i);
            if (channel.multiplicity() == 2 && channel.product(0) == electron && channel.product(1) == -electron) ee = channel.bRatio();
            if (!hnl::has_neutrino(channel)) continue;
            double charge = 0.;
            for (int j = 0; j < channel.multiplicity(); ++j) charge += pythia.particleData.charge(channel.product(j));
            CHECK(charge == 0.);
            if (channel.product(0) == N_e && channel.product(1) == -nu_e) N_nubar = channel.bRatio();
            if (channel.product(0) == N_e && channel.product(1) == nu_e) N_nu = channel.bRatio();
        }
        // Gamma(V -> nu_e nubar_e) / Gamma(V -> e+ e-) = 9/256 ... for a single neutrino flavour, times (1 - x)^2 (1 + x/2)
        double M = particle.m0(), x = sqr(m_N / M), s2 = pythia.coupSM.sin2thetaW(), alpha = pythia.coupSM.alphaEM(sqr(M)), G_F = pythia.coupSM.GF();
        double ratio = 9. * sqr(G_F) * sqr(sqr(M)) / (256. * sqr(M_PI) * sqr(alpha)) * (onium == J_psi ? sqr(1. - 8. / 3. * s2) : 4. * sqr(1. - 4. / 3. * s2));
        REQUIRE(ee > 0.);
        CHECK_THAT(N_nubar / ee, WithinRel(ratio * sqr(1. - x) * (1. + x / 2.), 1e-6));
        CHECK_THAT(N_nu / ee, WithinRel(ratio * sqr(1. - x) * (1. + x / 2.), 1e-6));
    }
}

TEST_CASE("K and D semileptonic decays reproduce the measured branching ratios", "[widths]") {
    using namespace hnl::pdg;
    CHECK_THAT(branching_ratio(hnl_width(K_L, pi_plus, electron, up, strange)), WithinRel(0.4055, 3e-2));
    CHECK_THAT(branching_ratio(hnl_width(K_plus, pi_0, electron, up, strange)), WithinRel(0.0507, 3e-2));
    CHECK_THAT(branching_ratio(hnl_width(D_0, K_plus, electron, charm, strange)), WithinRel(0.03538, 2e-2));
    CHECK_THAT(branching_ratio(hnl_width(D_0, pi_plus, electron, charm, down)), WithinRel(2.91e-3, 3e-2));
    // normalised to these
    CHECK_THAT(branching_ratio(hnl_width(D_plus, K_star_0, electron, charm, strange)), WithinRel(0.0540, 1e-2));
    CHECK_THAT(branching_ratio(hnl_width(D_s, eta, electron, charm, strange)), WithinRel(0.0227, 1e-2));
    CHECK_THAT(branching_ratio(hnl_width(D_s, eta_prime, electron, charm, strange)), WithinRel(8.1e-3, 1e-2));
    CHECK_THAT(branching_ratio(hnl_width(D_s, phi, electron, charm, strange)), WithinRel(0.0234, 1e-2));
    CHECK_THAT(branching_ratio(hnl_width(D_s, K_0, electron, charm, down)), WithinRel(2.88e-3, 1e-2));
    CHECK_THAT(branching_ratio(hnl_width(D_s, K_star_0, electron, charm, down)), WithinRel(2.05e-3, 1e-2));
    CHECK_THAT(branching_ratio(hnl_width(D_plus, rho_0, electron, charm, down)), WithinRel(1.87e-3, 1e-2));
    CHECK_THAT(branching_ratio(hnl_width(D_plus, omega, electron, charm, down)), WithinRel(1.69e-3, 1e-2));
    // D0 -> rho- by isospin from D+ -> rho0 (PDG 2025: 1.46(8) e-3); D+ -> eta, eta' from D -> pi and the d dbar content
    // (code / PDG 2025 = 0.84 and 0.70, measured 1.11(7) e-3 and 2.0(4) e-4)
    CHECK_THAT(branching_ratio(hnl_width(D_0, rho_plus, electron, charm, down)), WithinRel(1.46e-3, 3e-2));
    CHECK_THAT(branching_ratio(hnl_width(D_plus, eta, electron, charm, down)), WithinRel(1.11e-3, 0.2));
    CHECK_THAT(branching_ratio(hnl_width(D_plus, eta_prime, electron, charm, down)), WithinRel(2.0e-4, 0.35));
}

TEST_CASE("K_L and K_S decay equally into pi- l+ N and pi+ l- N", "[widths]") {
    struct Kaon { int id; double expected, tol; };
    for (auto [kaon, expected, tol] : {Kaon{hnl::pdg::K_L, 0.4055 / 2., 3e-2}, Kaon{hnl::pdg::K_S, 7.04e-4 / 2., 5e-2}}) {
        INFO("kaon " << kaon);
        Pythia8::Pythia pythia(hnl::xml_dir(), false);
        hnl::set_pythia_branching_ratios(pythia);
        pythia.readString("Print:quiet = on");
        for (auto hnl : hnl::heavy_neutral_leptons()) hnl::set_pythia_stable(pythia, hnl, 1e-4);
        pythia.addResonancePtr(std::make_shared<hnl::MesonResonance>(pythia, hnl::neutrino_coupling(1.), kaon));
        auto tau0 = pythia.particleData.tau0(kaon);
        pythia.init();
        auto const& particle = *pythia.particleData.particleDataEntryPtr(kaon);
        double br_plus = 0., br_minus = 0.;
        for (int i = 0; i < particle.sizeChannels(); ++i) {
            auto const& channel = particle.channel(i);
            if (channel.multiplicity() != 3 || channel.product(0) != hnl::pdg::N_e) continue;
            if (channel.product(1) == -hnl::pdg::electron && channel.product(2) == -hnl::pdg::pi_plus) br_plus = channel.bRatio() * particle.mWidth() / hnl::tau_to_Gamma(tau0);
            if (channel.product(1) == hnl::pdg::electron && channel.product(2) == hnl::pdg::pi_plus) br_minus = channel.bRatio() * particle.mWidth() / hnl::tau_to_Gamma(tau0);
        }
        CHECK(br_plus > 0.);
        CHECK_THAT(br_plus, WithinRel(br_minus, 1e-12));
        CHECK_THAT(br_plus, WithinRel(expected, tol));
    }
}

TEST_CASE("B semileptonic decays reproduce the measured branching ratios with the |V| of their fits", "[widths]") {
    using namespace hnl::pdg;
    auto tau_B0 = 1.517e-12;
    // FLAG 2024, tables 50, 52 and 53: |V_ub| = 3.61e-3, |V_cb| = 40.0e-3 and 39.23e-3; PDG 2025 for l = e, mu
    CHECK_THAT(reduced_width(hnl_width(B_0, pi_plus, electron, up, bottom)) * sqr(3.61e-3) * tau_B0, WithinRel(1.50e-4, 8e-2));
    CHECK_THAT(reduced_width(hnl_width(B_0, D_plus, electron, charm, bottom)) * sqr(40.0e-3) * tau_B0, WithinRel(0.0210, 8e-2));
    CHECK_THAT(reduced_width(hnl_width(B_0, D_star_plus, electron, charm, bottom)) * sqr(39.23e-3) * tau_B0, WithinRel(0.0487, 4e-2));
}

TEST_CASE("B+ -> eta, eta' reproduce the measured branching ratios", "[widths]") {
    using namespace hnl::pdg;
    // B -> pi and the u ubar content; PDG 2025: 3.5(4)e-5 and 2.4(7)e-5
    CHECK_THAT(branching_ratio(hnl_width(B_plus, eta, electron, up, bottom)), WithinRel(3.5e-5, 11e-2));
    CHECK_THAT(branching_ratio(hnl_width(B_plus, eta_prime, electron, up, bottom)), WithinRel(2.4e-5, 29e-2));
}

TEST_CASE("B_s -> D_s* and B_c -> J/psi reproduce HPQCD", "[widths]") {
    using namespace hnl::pdg;
    // Gamma / |eta_EW V_cb|^2: HPQCD 21B (arXiv:2105.11433) for l = e, HPQCD 20 (arXiv:2007.06957) for l = mu
    CHECK_THAT(reduced_width(hnl_width(B_s, D_s_star, electron, charm, bottom)), WithinRel(2.07e13, 3e-2));
    CHECK_THAT(reduced_width(hnl_width(B_c, J_psi, muon, charm, bottom)), WithinRel(1.73e13, 3e-2));
}

TEST_CASE("B_c -> B_s, B0 l nu of the quark model agree with lattice QCD", "[widths]") {
    using namespace hnl::pdg;
    // HPQCD, arXiv:2003.00914: Gamma(B_c+ -> B_s0 l+ nu) = 26.2(1.2) and Gamma(B_c+ -> B0 l+ nu) = 1.65(10) in 1e9 / s
    CHECK_THAT(hnl_width(B_c, B_s, electron, charm, strange).width / hbar, WithinRel(26.2e9, 0.15));
    CHECK_THAT(hnl_width(B_c, B_0, electron, charm, down).width / hbar, WithinRel(1.65e9, 0.15));
}

TEST_CASE("Lambda_b -> Lambda_c l nu reproduces Detmold, Lehner, Meinel", "[widths]") {
    // Gamma / |V_cb|^2 = 21.5 (e, mu) and 7.15 (tau) ps^-1, arXiv:1503.01421
    auto width = [](double m_l) {
        return sqr(1.1663788e-5) * hnl::lambda_b_width(5.6196, 2.28646, m_l, 0.) / hbar * 1e-12;
    };
    CHECK_THAT(width(0.000511), WithinRel(21.5, 1e-2));
    CHECK_THAT(width(1.77686), WithinRel(7.15, 1e-2));
}

TEST_CASE("Lambda_b -> p l nu reproduces Detmold, Lehner, Meinel", "[widths]") {
    // Gamma / |V_ub|^2 = 25.7 (e, mu) and 17.7 (tau) ps^-1, arXiv:1503.01421 eq. (95)
    auto width = [](double m_l) {
        return sqr(1.1663788e-5) * hnl::lambda_b_proton_width(5.6196, 0.938272, m_l, 0.) / hbar * 1e-12;
    };
    CHECK_THAT(width(0.000511), WithinRel(25.7, 2e-2));
    CHECK_THAT(width(0.105658), WithinRel(25.7, 2e-2));
    CHECK_THAT(width(1.77686), WithinRel(17.7, 2e-2));
}

TEST_CASE("Xi_b decay into Xi_c l N like Lambda_b into Lambda_c l N", "[widths]") {
    using namespace hnl::pdg;
    Pythia8::Pythia pythia(hnl::xml_dir(), false);
    hnl::set_pythia_branching_ratios(pythia);
    for (auto hnl : hnl::heavy_neutral_leptons()) hnl::set_pythia_stable(pythia, hnl, 1.);
    for (int id : {Xi_b_minus, Xi_b_0}) pythia.addResonancePtr(std::make_shared<hnl::BaryonResonance>(pythia, hnl::neutrino_coupling(1e-4), id));
    pythia.init();
    for (auto [from, to] : {std::pair{Xi_b_minus, Xi_c_0}, std::pair{Xi_b_0, Xi_c_plus}}) {
        auto const& entry = *pythia.particleData.particleDataEntryPtr(from);
        double width = 0.;
        for (int i = 0; i < entry.sizeChannels(); ++i) {
            auto const& c = entry.channel(i);
            if (c.multiplicity() == 3 && c.product(0) == N_mu && c.product(1) == muon && c.product(2) == to) width += c.bRatio() * entry.mWidth();
        }
        double expected = 1e-4 * sqr(pythia.coupSM.GF()) * pythia.coupSM.V2CKMid(charm, bottom)
            * hnl::lambda_b_width(entry.m0(), pythia.particleData.m0(to), pythia.particleData.m0(muon), 1.);
        INFO(from << " -> " << to);
        CHECK_THAT(width, WithinRel(expected, 1e-6));
        CHECK(width > 0.);
    }
}

TEST_CASE("Lambda_c -> Lambda l nu reproduces Meinel and the measured branching ratios", "[widths]") {
    using namespace hnl::pdg;
    // Gamma / |V_cs|^2 = 0.2007 (e) and 0.1945 (mu) ps^-1, arXiv:1611.09696
    auto width = [](double m_l) {
        return sqr(1.1663788e-5) * hnl::lambda_c_width(2.28646, 1.115683, m_l, 0.) / hbar * 1e-12;
    };
    CHECK_THAT(width(0.000511), WithinRel(0.2007, 1e-2));
    CHECK_THAT(width(0.105658), WithinRel(0.1945, 1e-2));
    // BaryonResonance against PDG 2025, 3.56(13) % (e) and 3.48(17) % (mu); the lattice rates are 7 % (e) and 6 % (mu) above
    Pythia8::Pythia pythia(hnl::xml_dir(), false);
    hnl::set_pythia_branching_ratios(pythia);
    pythia.readString("Print:quiet = on");
    for (auto hnl : hnl::heavy_neutral_leptons()) hnl::set_pythia_stable(pythia, hnl, 1e-4);
    auto tau0 = pythia.particleData.tau0(Lambda_c);
    pythia.addResonancePtr(std::make_shared<hnl::BaryonResonance>(pythia, hnl::neutrino_coupling(1.), Lambda_c));
    pythia.init();
    auto const& particle = *pythia.particleData.particleDataEntryPtr(Lambda_c);
    double e = 0., mu = 0.;
    for (int i = 0; i < particle.sizeChannels(); ++i) {
        auto const& channel = particle.channel(i);
        if (!hnl::has_neutrino(channel)) continue;
        CHECK(pythia.particleData.charge(channel.product(1)) + pythia.particleData.charge(channel.product(2)) == 1.);
        if (channel.product(0) == N_e && channel.product(1) == -electron) e = channel.bRatio() * particle.mWidth();
        if (channel.product(0) == N_mu && channel.product(1) == -muon) mu = channel.bRatio() * particle.mWidth();
    }
    CHECK_THAT(e / hnl::tau_to_Gamma(tau0), WithinRel(0.0356, 0.12));
    CHECK_THAT(mu / hnl::tau_to_Gamma(tau0), WithinRel(0.0348, 0.12));
}

TEST_CASE("V - A in baryon decays: the lepton is harder than a light HNL in Lambda_b, softer in Lambda_c decays", "[decays]") {
    using namespace hnl::pdg;
    Pythia8::Pythia pythia(hnl::xml_dir(), false);
    hnl::set_pythia_init_quiet(pythia);
    pythia.readString("ProcessLevel:all = off");
    pythia.readString("Print:quiet = on");
    pythia.init();
    // (Lambda_c(2595), Lambda_c(2625): <E_l> 1.364, 1.303 GeV, <E_N> 1.175, 1.171 GeV from explicit spinors, lcstar.py; 2000
    // decays resolve the difference to about 0.013 GeV)
    for (auto [from, to] : {std::pair{Lambda_b, Lambda_c}, std::pair{Lambda_c, Lambda}, std::pair{Lambda_b, Lambda_c_2595}, std::pair{Lambda_b, Lambda_c_2625}}) {
        hnl::MesonDecays decays(pythia, {from});
        double m = pythia.particleData.m0(from), m_to = pythia.particleData.m0(to), E_l = 0., E_N = 0.;
        Pythia8::Vec4 p_to, k_l, k_N;
        int decays_count = hnl::is_excited_lambda_c(to) ? 2000 : 20000;
        for (int i = 0; i < decays_count; ++i) {
            decays.three_body(from, to, m, m_to, 0.000511, 0.001, p_to, k_l, k_N);
            E_l += k_l.e();
            E_N += k_N.e();
        }
        INFO(from << " -> " << to << ": <E_l> " << E_l / decays_count << ", <E_N> " << E_N / decays_count);
        CHECK((E_l > E_N) == (from == Lambda_b));
    }
}

TEST_CASE("B -> D(*) l N approaches its zero-recoil limit at the kinematic end point", "[widths]") {
    using namespace hnl::pdg;
    // The deviation vanishes linearly in w_max - 1, with slopes of about 1.4 (D) and 0.6 (D*). Its Richardson extrapolation
    // 2 d(delta / 2) - d(delta) to w_max = 1, which removes the linear term, tests the normalisation.
    for (auto [daughter, lepton] : {std::pair{D_plus, muon}, {D_plus, tau}, {D_star_plus, muon}, {D_star_plus, tau}}) {
        INFO("B0 -> " << daughter << " " << lepton << " N");
        auto coarse = endpoint_deviation(B_0, daughter, lepton, 0.01);
        auto fine = endpoint_deviation(B_0, daughter, lepton, 0.005);
        CHECK(std::abs(coarse) < 2 * 0.01);
        CHECK(std::abs(fine) < 2 * 0.005);
        CHECK_THAT(2 * fine - coarse, WithinAbs(0., 1e-3));
    }
}

TEST_CASE("V - A in P -> V l N: the lepton is harder than a light HNL in b decays, softer in c decays", "[decays]") {
    using namespace hnl::pdg;
    Pythia8::Pythia pythia(hnl::xml_dir(), false);
    hnl::set_pythia_init_quiet(pythia);
    pythia.readString("ProcessLevel:all = off");
    pythia.readString("Print:quiet = on");
    pythia.init();
    struct Case {
        int from, to;
        bool lepton_harder;
    };
    for (auto c : {Case{D_plus, -K_star_0, false}, Case{D_0, -K_star_plus, false}, Case{D_s, phi, false}, Case{D_s, K_star_0, false}, Case{D_plus, rho_0, false},
                   Case{D_plus, omega, false}, Case{D_0, -rho_plus, false}, Case{B_plus, -D_star_0, true}, Case{B_0, -D_star_plus, true},
                   Case{B_plus, -D_1_0, true}, Case{B_plus, -D_1_prime_0, true}}) { // not D_2*: with tau_2 of 1606.09300, k_V k_A1 < 0
        hnl::MesonDecays decays(pythia, {c.from});
        double m = pythia.particleData.m0(c.from), m_V = pythia.particleData.m0(std::abs(c.to)), E_l = 0., E_N = 0.;
        Pythia8::Vec4 p_to, k_l, k_N;
        for (int i = 0; i < 20000; ++i) {
            decays.three_body(c.from, c.to, m, m_V, 0.000511, 0.001, p_to, k_l, k_N);
            E_l += k_l.e();
            E_N += k_N.e();
        }
        INFO(c.from << " -> " << c.to << ": <E_l> " << E_l / 20000 << ", <E_N> " << E_N / 20000);
        CHECK((E_l > E_N) == c.lepton_harder);
    }
}

TEST_CASE("no HNL channels into mesons that the parent cannot decay into", "[widths]") {
    using namespace hnl::pdg;
    struct Forbidden { int from, to; };
    for (auto [from, to] : {Forbidden{pi_plus, pi_0}, Forbidden{K_L, K_plus}, Forbidden{K_S, K_plus}, Forbidden{D_plus, D_0}, Forbidden{Upsilon, B_plus}}) {
        INFO(from << " -> " << to);
        Pythia8::Pythia pythia(hnl::xml_dir(), false);
        hnl::set_pythia_branching_ratios(pythia);
        pythia.readString("Print:quiet = on");
        for (auto hnl : hnl::heavy_neutral_leptons()) hnl::set_pythia_stable(pythia, hnl, 1e-4);
        pythia.addResonancePtr(std::make_shared<hnl::MesonResonance>(pythia, hnl::neutrino_coupling(1.), from));
        pythia.init();
        auto const& particle = *pythia.particleData.particleDataEntryPtr(from);
        for (int i = 0; i < particle.sizeChannels(); ++i) {
            auto const& channel = particle.channel(i);
            if (!hnl::has_neutrino(channel)) continue;
            for (int j = 0; j < channel.multiplicity(); ++j) CHECK(std::abs(channel.product(j)) != to);
        }
    }
}

TEST_CASE("B -> D** l nu reproduces the measured branching ratios with |V_cb| = 0.0387", "[widths]") {
    using namespace hnl::pdg;
    // 1606.09300 table V (B+, l = e, mu); its fit gives these with |V_cb| = 0.0387, the global |V_cb| gives 1.17 times them
    auto tau_B = 1.638e-12, V2 = sqr(0.0387);
    CHECK_THAT(reduced_width(hnl_width(B_plus, D_2_star_0, electron, charm, bottom)) * V2 * tau_B, WithinRel(0.30e-2, 0.15));
    CHECK_THAT(reduced_width(hnl_width(B_plus, D_1_0, electron, charm, bottom)) * V2 * tau_B, WithinRel(0.67e-2, 0.08));
    CHECK_THAT(reduced_width(hnl_width(B_plus, D_1_prime_0, electron, charm, bottom)) * V2 * tau_B, WithinRel(0.20e-2, 0.25));
    CHECK_THAT(reduced_width(hnl_width(B_plus, D_0_star_0, electron, charm, bottom)) * V2 * tau_B, WithinRel(0.44e-2, 0.18));
}

TEST_CASE("B -> D** tau nu / mu nu reproduces R(D**) of Bernlochner, Ligeti", "[widths]") {
    using namespace hnl::pdg;
    auto ratio = [](int meson) { return hnl_width(B_plus, meson, tau, charm, bottom).width / hnl_width(B_plus, meson, muon, charm, bottom).width; };
    // 1606.09300 eq. (16), approximation C
    CHECK_THAT(ratio(D_2_star_0), WithinAbs(0.07, 0.01));
    CHECK_THAT(ratio(D_1_0), WithinAbs(0.10, 0.01));
    CHECK_THAT(ratio(D_1_prime_0), WithinAbs(0.06, 0.02));
    CHECK_THAT(ratio(D_0_star_0), WithinAbs(0.08, 0.03));
}

TEST_CASE("B -> D_1 l nu: the matrix element reproduces dGamma / dw dcos(theta) of Bernlochner, Ligeti", "[decays]") {
    using namespace hnl::pdg;
    // eq. (8) of 1606.09300 for a massless neutrino, theta between the lepton and the D_1 in the l nu frame; with the
    // replacements of its eq. (9) also D_1*. Numerically: |M|^2 / (4 G_F^2 |V|^2) times the phase space of MesonDecays
    double m = 5.27934, m_to = 2.4213;
    for (int meson : {D_1_0, D_1_prime_0}) for (double m_l : {0.105658, 1.77686}) for (double w : {1.05, 1.15}) for (double c : {-0.7, 0., 0.7}) { // w_max(tau) = 1.196
        double r = m_to / m, rho = sqr(m_l / m), q2 = sqr(m) + sqr(m_to) - 2. * m * m_to * w;
        auto f = hnl::excited_charm_form_factors(meson, w);
        double A = f[0], V1 = f[1], V2 = f[2], V3 = f[3], d = 1. + sqr(r) - 2. * r * w, sw = std::sqrt(sqr(w) - 1.);
        double X = V1 * (w - r) + (V3 + r * V2) * (sqr(w) - 1.);
        double closed = 3. * cube(r) * sw * sqr(1. + sqr(r) - rho - 2. * r * w) * ((1. - sqr(c)) * (sqr(X) / sqr(d) + rho * (sqr(V1) + (2. * sqr(A) + sqr(V2) + sqr(V3) + 2. * V1 * V2 + 2. * w * V2 * V3) * (sqr(w) - 1.)) / (2. * sqr(d)))
            + (1. + sqr(c)) * ((sqr(V1) + sqr(A) * (sqr(w) - 1.)) / d + rho * (sqr(V1) + (sqr(w) - 1.) * sqr(V3)) * (2. * sqr(w) - 1. + sqr(r) - 2. * r * w) / (2. * cube(d))
                + rho * (sqr(w) - 1.) * (2. * V1 * V2 * (1. - sqr(r)) + 4. * V1 * V3 * (w - r) + sqr(V2) * (1. - 2. * r * w - sqr(r) + 2. * sqr(r * w)) + 2. * V2 * V3 * (w - 2. * r + sqr(r) * w)) / (2. * cube(d)))
            - 2. * c * sw * (2. * A * V1 / d - rho * X * (V1 + V2 * (1. - r * w) + V3 * (w - r)) / cube(d))) * std::pow(m, 5) / (192. * cube(M_PI));
        double l_q = kallen(sqr(m), q2, sqr(m_to)), l_l = kallen(q2, sqr(m_l), 0.), p_l = std::sqrt(l_l / q2) / 2., p_q = std::sqrt(l_q) / 2. / m;
        Pythia8::Vec4 k_l(-p_l * std::sqrt(1. - sqr(c)), 0., -p_l * c, std::sqrt(sqr(p_l) + sqr(m_l))), k_N(-k_l.px(), 0., -k_l.pz(), p_l);
        k_l.bst(0., 0., p_q / std::sqrt(sqr(p_q) + q2));
        k_N.bst(0., 0., p_q / std::sqrt(sqr(p_q) + q2));
        Pythia8::Vec4 p_to(0., 0., -p_q, std::sqrt(sqr(p_q) + sqr(m_to)));
        double numeric = hnl::excited_charm_matrix_element(meson, Pythia8::Vec4(0., 0., 0., m), p_to, k_l, k_N) * std::sqrt(l_q * l_l) / q2 / (128. * cube(M_PI) * cube(m)) * 2. * m * m_to;
        INFO(meson << " m_l " << m_l << " w " << w << " cos " << c);
        CHECK_THAT(numeric, WithinRel(closed, 1e-6));
    }
}

namespace {

// Sum over all spins of |A|^2 of the SM helicity amplitudes of Lambda_b -> Lambda_c* l nu, app. A of arXiv:2105.09330 (their
// eq. (A3): d^2 Gamma / dw dcos = G_F^2 m^5 r^3 / (32 pi^3) sqrt(w^2 - 1) (q^2 - r_l^2)^2 / q^2 sum |A|^2, q^2 and r_l in
// units of m_Lambda_b), theta the angle of the lepton to the W in the l nu frame: s_b = - as printed (alpha = beta = 0),
// s_b = + by their conjugation relation (theta -> pi - theta, sqrt(w^2 - 1) -> -sqrt(w^2 - 1))
double helicity_sum(bool half, std::array<double, 8> const& f, double r, double r_l, double w, double c) {
    double q2 = 1. - 2. * r * w + sqr(r), sq = std::sqrt(q2), r6 = std::sqrt(6.), r23 = std::sqrt(2. / 3.), r2 = std::sqrt(2.);
    auto amplitudes = [&](double c, double root) {
        double w_p = w + root, w_m = w - root, S_p = std::sqrt(w_p) + std::sqrt(w_m), S_m = std::sqrt(w_p) - std::sqrt(w_m);
        double s = std::sqrt(1. - sqr(c)), c2 = (1. + c) / 2., s2 = (1. - c) / 2.;
        double R_p = (r + 1.) * S_m + (r - 1.) * S_p * c, R_m = (r - 1.) * S_p + (r + 1.) * S_m * c;
        double O_p = r - w + root * c, O_t = r * w - 1. + r * root * c, O_0 = root + (r - w) * c;
        if (half) {
            double V1 = f[0], V2 = f[1], V3 = f[2], A1 = f[3], A2 = f[4], A3 = f[5];
            double a_11 = R_p * V1 * r_l / (2. * q2) + r_l * S_m * (V3 * O_p + V2 * O_t) / (2. * q2) + R_m * A1 * r_l / (2. * q2) + r_l * S_p * (A3 * O_p + A2 * O_t) / (2. * q2);
            double a_12 = s * (- (r - 1.) * V1 * S_p - (r * V2 + V3) * root * S_m - (1. + r) * A1 * S_m - (r * A2 + A3) * root * S_p) / (2. * sq);
            double a_21 = s * (- V1 * r_l * S_p - A1 * r_l * S_m) / (2. * sq);
            double a_22 = c2 * (- V1 * S_p - A1 * S_m);
            return sqr(a_11) + sqr(a_12) + sqr(a_21) + sqr(a_22);
        }
        double V1 = f[0], V2 = f[1], V3 = f[2], V4 = f[3], A1 = f[4], A2 = f[5], A3 = f[6], A4 = f[7];
        double a_m1 = s * (- V1 * r_l * root * S_m + V4 * r_l * S_p / 2. - A1 * r_l * root * S_p + A4 * r_l * S_m / 2.) / (r6 * sq);
        double a_m2 = c2 * (- r23 * V1 * root * S_m + V4 * S_p / r6 - r23 * A1 * root * S_p + A4 * S_m / r6);
        double a_p1 = (R_m * V1 * r_l * root - r_l * S_p * (- root * (V3 * O_p + V2 * O_t) + V4 * O_0) + R_p * A1 * r_l * root - r_l * S_m * (- root * (A3 * O_p + A2 * O_t) + A4 * O_0)) / (r6 * q2);
        double a_p2 = s * (- (1. + r) * V1 * root * S_m + (V3 + V4 * (r - w) - V3 * sqr(w) + V2 * (r - r * sqr(w))) * S_p - (r - 1.) * A1 * root * S_p
                           + (A3 + A4 * (r - w) - A3 * sqr(w) + A2 * (r - r * sqr(w))) * S_m) / (r6 * sq);
        double a_t1 = s * (- V4 * r_l * S_p - A4 * r_l * S_m) / (2. * r2 * sq);
        double a_t2 = s2 * (V4 * S_p + A4 * S_m) / r2;
        return sqr(a_m1) + sqr(a_m2) + sqr(a_p1) + sqr(a_p2) + sqr(a_t1) + sqr(a_t2);
    };
    double root = std::sqrt(sqr(w) - 1.);
    return amplitudes(c, root) + amplitudes(-c, -root);
}

}

TEST_CASE("Lambda_b -> Lambda_c(2595), Lambda_c(2625) l nu: the matrix element reproduces the helicity amplitudes of Papucci, Robinson", "[decays]") {
    // |M|^2 / (G_F^2 |V_cb|^2) averaged over the Lambda_b spin = 4 m^4 r (q^2 - r_l^2) sum |A|^2 (their amplitudes carry
    // 2 sqrt2 G_F m^2 sqrt(r (q^2 - r_l^2))); the Dirac traces with the Rarita-Schwinger spin sum against the closed forms
    using namespace hnl::pdg;
    double m = 5.6194;
    for (int baryon : {Lambda_c_2595, Lambda_c_2625}) for (double m_l : {0.000511, 0.105658, 1.77686}) for (double w : {1.01, 1.1, 1.19, 1.3}) for (double c : {-0.8, -0.1, 0.5, 0.95}) {
        double m_to = baryon == Lambda_c_2595 ? 2.59225 : 2.6281, r = m_to / m, q2 = sqr(m) + sqr(m_to) - 2. * m * m_to * w;
        if (q2 <= sqr(m_l)) continue;
        double p_l = (q2 - sqr(m_l)) / (2. * std::sqrt(q2)), p_q = std::sqrt(kallen(sqr(m), q2, sqr(m_to))) / (2. * m);
        Pythia8::Vec4 k_l(p_l * std::sqrt(1. - sqr(c)), 0., p_l * c, std::sqrt(sqr(p_l) + sqr(m_l))), k_N(-k_l.px(), 0., -k_l.pz(), p_l);
        k_l.bst(0., 0., p_q / std::sqrt(sqr(p_q) + q2));
        k_N.bst(0., 0., p_q / std::sqrt(sqr(p_q) + q2));
        Pythia8::Vec4 p_to(0., 0., -p_q, std::sqrt(sqr(p_q) + sqr(m_to)));
        double r_l = m_l / m, closed = 4. * std::pow(m, 4) * r * (q2 / sqr(m) - sqr(r_l)) * helicity_sum(baryon == Lambda_c_2595, hnl::lambda_c_star_form_factors(baryon, w), r, r_l, w, c);
        INFO(baryon << " m_l " << m_l << " w " << w << " cos " << c);
        CHECK_THAT(hnl::lambda_c_star_matrix_element(baryon, Pythia8::Vec4(0., 0., 0., m), p_to, k_l, k_N), WithinRel(closed, 1e-9));
    }
}

TEST_CASE("Lambda_b -> Lambda_c* l nu: the O(alpha_s) matching at zero recoil, f(Lambda_c*) and R(Lambda_c*) of Papucci, Robinson", "[widths]") {
    using namespace hnl::pdg;
    // C_Gamma(1) of arXiv:1703.05330, eq. (A4), against its general expressions (with the dilogarithms) at w -> 1
    double z = 0.29, L = std::log(z);
    auto C = hnl::heavy_quark_alpha_s_corrections(1. + 1e-7, z);
    std::array<double, 8> one{- 2. / 3., 2. / 3., - 4. / 3. - (1. + z) / (1. - z) * L, - 2. * (1. - z + z * L) / (3. * sqr(1. - z)), 2. * z * (1. - z + L) / (3. * sqr(1. - z)),
                              - 8. / 3. - (1. + z) / (1. - z) * L, - 2. * (3. - 2. * z - sqr(z) + (5. - z) * z * L) / (3. * cube(1. - z)), 2. * z * (1. + 2. * z - 3. * sqr(z) + (5. * z - 1.) * L) / (3. * cube(1. - z))};
    for (int i = 0; i < 8; ++i) CHECK_THAT(C[i], WithinAbs(one[i], 1e-6));
    // f = Gamma(Lambda_c* mu nu) / Gamma(Lambda_c mu nu) = 0.130(3), 0.259(4) (their sec. IV A; here with the lattice Lambda_c
    // rate) and R(tau / mu) = 0.15(1), 0.11(1) (their eq. (24)): the parameters fitted to their quark-model points give f =
    // 0.136, 0.270 and R = 0.158, 0.107 (their printed eq. (20) values: f = 0.153, 0.297, R = 0.168, 0.108)
    double m = 5.6194, m_2595 = 2.59225, m_2625 = 2.6281, m_mu = 0.105658, m_tau = 1.77686;
    double mu_2595 = hnl::lambda_c_star_width(Lambda_c_2595, m, m_2595, m_mu, 0.), mu_2625 = hnl::lambda_c_star_width(Lambda_c_2625, m, m_2625, m_mu, 0.);
    double lambda_c = hnl::lambda_b_width(m, 2.28646, m_mu, 0.);
    double R_2595 = hnl::lambda_c_star_width(Lambda_c_2595, m, m_2595, m_tau, 0.) / mu_2595, R_2625 = hnl::lambda_c_star_width(Lambda_c_2625, m, m_2625, m_tau, 0.) / mu_2625;
    INFO("f " << mu_2595 / lambda_c << " " << mu_2625 / lambda_c << ", R " << R_2595 << " " << R_2625);
    CHECK_THAT(mu_2595 / lambda_c, WithinRel(0.130, 0.06));
    CHECK_THAT(mu_2625 / lambda_c, WithinRel(0.259, 0.06));
    CHECK_THAT(R_2595, WithinAbs(0.15, 0.01));
    CHECK_THAT(R_2625, WithinAbs(0.11, 0.01));
}

TEST_CASE("Lambda_b -> Lambda_c(2595), Lambda_c(2625) l N in the SM limit against the measured branching ratios", "[widths]") {
    using namespace hnl::pdg;
    // BaryonResonance with an HNL of negligible mass and |U|^2 = 1 against PDG 2026: B(Lambda_b -> Lambda_c(2595) l nu) =
    // (7.9 +4.0 -3.5) 1e-3, B(Lambda_c(2625) l nu) = (1.3 +0.6 -0.5) % (CDF's ratios to Lambda_c mu nu times its 6.2 %)
    Pythia8::Pythia pythia(hnl::xml_dir(), false);
    hnl::set_pythia_branching_ratios(pythia);
    pythia.readString("Print:quiet = on");
    for (auto hnl : hnl::heavy_neutral_leptons()) hnl::set_pythia_stable(pythia, hnl, 1e-4);
    auto tau0 = pythia.particleData.tau0(Lambda_b);
    pythia.addResonancePtr(std::make_shared<hnl::BaryonResonance>(pythia, hnl::neutrino_coupling(1.), Lambda_b));
    pythia.init();
    auto const& particle = *pythia.particleData.particleDataEntryPtr(Lambda_b);
    std::map<int, double> mu, e;
    for (int i = 0; i < particle.sizeChannels(); ++i) {
        auto const& channel = particle.channel(i);
        if (!hnl::has_neutrino(channel)) continue;
        if (channel.product(0) == N_mu && channel.product(1) == muon) mu[channel.product(2)] += channel.bRatio() * particle.mWidth() / hnl::tau_to_Gamma(tau0);
        if (channel.product(0) == N_e && channel.product(1) == electron) e[channel.product(2)] += channel.bRatio() * particle.mWidth() / hnl::tau_to_Gamma(tau0);
    }
    INFO("B(mu) " << mu[Lambda_c_2595] << " " << mu[Lambda_c_2625] << ", B(e) " << e[Lambda_c_2595] << " " << e[Lambda_c_2625]);
    for (auto* br : {&mu, &e}) {
        CHECK((*br)[Lambda_c_2595] > 0.0079 - 0.0035);
        CHECK((*br)[Lambda_c_2595] < 0.0079 + 0.0040);
        CHECK((*br)[Lambda_c_2625] > 0.013 - 0.005);
        CHECK((*br)[Lambda_c_2625] < 0.013 + 0.006);
    }
}
