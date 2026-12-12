#include "TauResonance.hh"

#include <algorithm>
#include <cmath>
#include <utility>
#include <vector>

#include <boost/math/quadrature/gauss_kronrod.hpp>

#include "Pythia8/Pythia.h"

#include "ResonanceWidths.hh"
#include "id.hh"
#include "util/math.hh"
#include "pythia.hh"

namespace hnl {

// Gamma(tau -> N h_P) and Gamma(tau -> N h_V) of 1805.08567 without G_F^2 |V_UD|^2 |U_tau|^2; for the rho and K* the narrow
// V replaced by the vector current
double tau_meson_width(Pythia8::ParticleData& particle_data, double m_N, int meson) {
    double m_tau = particle_data.m0(pdg::tau), m_meson = particle_data.m0(meson);
    double constant = decay_constant(meson);
    if (is_rho(meson) || is_K_star(meson))
        return sqr(constant) * Pythia8::pow3(m_tau) / (16. * M_PI) * vector_current_kinematics(particle_data, meson, m_tau, m_N);
    if (m_tau <= m_N + m_meson) return 0.;
    double y_N2 = sqr(m_N / m_tau), y_h2 = sqr(m_meson / m_tau);
    double root = std::sqrt(kallen(1., y_N2, y_h2));
    if (is_vector_meson(meson))
        return sqr(constant) * Pythia8::pow3(m_tau) / (16. * M_PI * sqr(m_meson)) * (sqr(1. - y_N2) + y_h2 * (1. + y_N2 - 2. * y_h2)) * root;
    return sqr(constant) * Pythia8::pow3(m_tau) / (16. * M_PI) * (sqr(1. - y_N2) - y_h2 * (1. + y_N2)) * root;
}

double tau_leptonic_matrix_element(Pythia8::Vec4 const& p, Pythia8::Vec4 const& k_a, Pythia8::Vec4 const& k_b, Pythia8::Vec4 const& k_c) {
    return 64. * (p * k_c) * (k_a * k_b);
}

// dGamma / dm_ab^2 = |M|^2(m_ab^2) (m_bc^2 max - m_bc^2 min) / ((2 pi)^3 32 m_tau^3); |M|^2 depends on m_ab^2 only
double tau_leptonic_width(double m_tau, double m_a, double m_b, double m_c) {
    if (m_tau <= m_a + m_b + m_c) return 0.;
    double low = sqr(m_a + m_b), high = sqr(m_tau - m_c);
    auto integrand = [&](double m_ab2) {
        double m_ab = std::sqrt(m_ab2);
        double e_b = (m_ab2 - sqr(m_a) + sqr(m_b)) / (2. * m_ab); // in the a b rest frame
        double e_c = (sqr(m_tau) - m_ab2 - sqr(m_c)) / (2. * m_ab);
        double range = 4. * std::sqrt(std::max(0., sqr(e_b) - sqr(m_b))) * std::sqrt(std::max(0., sqr(e_c) - sqr(m_c)));
        double p_k_c = (sqr(m_tau) + sqr(m_c) - m_ab2) / 2.;
        double k_a_k_b = (m_ab2 - sqr(m_a) - sqr(m_b)) / 2.;
        return 64. * p_k_c * k_a_k_b * range;
    };
    double integral = boost::math::quadrature::gauss_kronrod<double, 61>::integrate(integrand, low, high, 15, 1e-10);
    return integral / (Pythia8::pow3(2. * M_PI) * 32. * Pythia8::pow3(m_tau));
}

TauResonance::TauResonance(Pythia8::Pythia& pythia, Coupling const& neutrino_coupling_) :
    Resonance(pythia, neutrino_coupling_, pdg::tau) {}

bool TauResonance::init(Pythia8::Info* infoPtrIn) {
    // The SM channels carry the tau decay matrix elements of TauDecays (meMode 1521 to 1561), which
    // ResonanceWidths::init() reports as not acceptable for a resonance; calcWidth() gives them their stored widths, as
    // init() does for meMode >= 100. Hide the meModes from init() and restore them for the decays.
    std::vector<std::pair<int, int>> me_modes;
    for (int i = 0; i < particlePtr->sizeChannels(); ++i) if (particlePtr->channel(i).meMode() > 103) {
        me_modes.emplace_back(i, particlePtr->channel(i).meMode());
        particlePtr->channel(i).meMode(0);
    }
    bool initialised = Resonance::init(infoPtrIn);
    for (auto [i, me_mode] : me_modes) particlePtr->channel(i).meMode(me_mode);
    return initialised;
}

// for each HNL: tau- -> N pi-, N K-, N rho-, N K*-, N l- nubar_l through its mixing with nu_tau, tau- -> nu_tau l- N
// through its mixing with nu_e or nu_mu; channels without the mixing get zero width
void TauResonance::add_channels() {
    for (auto neutrino : heavy_neutral_leptons()) {
        for (auto meson : {pdg::pi_plus, pdg::K_plus, pdg::rho_plus, pdg::K_star_plus}) particlePtr->addChannel(1, 0., 0, neutrino, -meson);
        for (auto lepton : {pdg::electron, pdg::muon}) particlePtr->addChannel(1, 0., 0, neutrino, lepton, -neutrino_of(lepton));
        for (auto lepton : {pdg::electron, pdg::muon}) particlePtr->addChannel(1, 0., 0, pdg::nu_tau, lepton, neutrino);
    }
}

double TauResonance::hnl_width(Pythia8::DecayChannel const& channel) {
    double m_tau = particleDataPtr->m0(idRes);
    double G_F2 = sqr(coupSMPtr->GF());
    if (channel.multiplicity() == 2) { // N h
        int neutrino = channel.product(0), meson = std::abs(channel.product(1));
        double coupling = neutrino_coupling(neutrino, pdg::nu_tau);
        if (coupling <= 0.) return 0.;
        double V2 = coupSMPtr->V2CKMid(pdg::up, meson == pdg::pi_plus || meson == pdg::rho_plus ? pdg::down : pdg::strange);
        return G_F2 * V2 * coupling * tau_meson_width(*particleDataPtr, particleDataPtr->m0(neutrino), meson);
    }
    if (is_heavy_neutral_lepton(channel.product(0))) { // N l nubar_l
        int neutrino = channel.product(0), lepton = channel.product(1);
        double coupling = neutrino_coupling(neutrino, pdg::nu_tau);
        if (coupling <= 0.) return 0.;
        return G_F2 * coupling * tau_leptonic_width(m_tau, particleDataPtr->m0(neutrino), particleDataPtr->m0(lepton), 0.);
    }
    // nu_tau l N, Nbar for a Dirac HNL
    int lepton = channel.product(1), neutrino = std::abs(channel.product(2));
    double coupling = neutrino_coupling(neutrino, neutrino_of(lepton));
    if (coupling <= 0.) return 0.;
    return G_F2 * coupling * tau_leptonic_width(m_tau, 0., particleDataPtr->m0(lepton), particleDataPtr->m0(neutrino));
}

}
