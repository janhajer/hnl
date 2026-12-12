#pragma once

#include "Pythia8/Basics.h"

#include "Resonance.hh"

namespace hnl {

// HNL production in tau decays, arXiv:1805.08567 (subsection 'HNL production from tau lepton'): tau -> N h (h = pi, K, rho, K*) and tau -> N l nubar_l
// for mixing with nu_tau, tau -> nu_tau l N for mixing with nu_e or nu_mu (l = e, mu).

// Gamma(tau -> N h) / (G_F^2 |V_UD|^2 |U_tau|^2) [GeV^3] with the masses of the particle data; f_h for pseudoscalars,
// g_h = f_h m_h for vectors. The rho and K* are two pseudoscalars of the vector current (vector_current_kinematics(),
// as in N -> l V): open from m_N + m_1 + m_2, the narrow width for a massless HNL.
double tau_meson_width(Pythia8::ParticleData& particle_data, double m_N, int meson);

// spin-averaged |M|^2 / (G_F^2 |U|^2) = 64 (p.k_c)(k_a.k_b) of tau(p) -> a b c through a virtual W, with (a, b, c) =
// (N, l, nubar_l) for mixing with nu_tau and (nu_tau, l, N) for mixing with nu_l
double tau_leptonic_matrix_element(Pythia8::Vec4 const& p, Pythia8::Vec4 const& k_a, Pythia8::Vec4 const& k_b, Pythia8::Vec4 const& k_c);

// Gamma(tau -> a b c) / (G_F^2 |U|^2) [GeV^5] of that matrix element; m_tau^5 / (192 pi^3) for massless products
double tau_leptonic_width(double m_tau, double m_a, double m_b, double m_c);

// tau with its HNL channels; width SM plus HNL (Resonance)
struct TauResonance : public Resonance {
    TauResonance(Pythia8::Pythia& pythia, Coupling const& neutrino_coupling_);
    bool init(Pythia8::Info* infoPtrIn) override;
protected:
    void add_channels() override;
    double hnl_width(Pythia8::DecayChannel const& channel) override;
};

}
