#pragma once

#include <vector>

#include "Pythia8/Basics.h"

namespace Pythia8 {
    class ParticleData;
    class Rndm;
}

namespace hnl {

// The hadrons of N -> l- u dbar and nu q qbar (light quarks) beyond the one-meson channels. For u dbar: the mass W of the
// hadronic system and its composition from tau decays, which are made by the same current. Pythia's string fragmentation, tuned at LEP, does not describe a system of
// a few GeV: at m_N = m_tau half of it was pi pi0, which is the l rho channel already, an eighth eta pi, forbidden by G parity,
// and a tenth 4 pi, which are four fifths of these tau decays (PDG 2025). See also arXiv:2609.07189 and arXiv:2609.16104.
// The width of the channel (NeutrinoResonance::remainder_charged()) follows from the same spectral function up to m_N - m_l =
// 2 GeV and is the quarks minus the one-meson channels from 2.2 GeV.
//
// Spectral function of these states over that of free massless quarks, v + a = 1:
// - up to W = 1.65 GeV a sum over 4 pi, K Kbar, K Kbar pi, eta pi pi0 and 5 pi, each normalised to its branching ratio in tau
//   decays (PDG 2025). Shape of 4 pi: e+ e- -> 4 pi of BaBar by isospin; of the others (1 - s_0 / s)^n, with s_0 and n
//   chosen by hand. The sum of the others and 4 pi both agree with the ALEPH spectral functions (arXiv:1312.1501, original
//   tables: v + a minus 2 pi, 3 pi and 4 pi) to about 10 - 20 % at 1.3 - 1.65 GeV;
// - linear in W up to 1.1, the perturbative value, at 2 GeV, constant above (an assumption; ALEPH: v + a = 1.0 - 1.2 at
//   1.35 - 1.65 GeV with 2 pi and 3 pi).
// Composition above 1.65 GeV: 4 pi from the same e+ e- data (vector current; the axial one has no 4 pi by G parity). The
// probabilities of K Kbar, K Kbar pi and eta pi pi0 fall as W^-power; power = 4 is the model of arXiv:2609.16104, not measured
// for the weak current: vary it. The rest is Pythia's string fragmentation without the states of string_state_allowed().
//
// Neutral current, N -> nu + hadrons, with its couplings T_3 - 2 Q sin^2 theta_W (vector) and T_3 (axial) in the spectral function,
// which for free massless quarks is g_L^2 + g_R^2 summed over the quarks of the current:
// - light, u ubar and d dbar together: the isovector current is that of tau decays rotated in isospin, (1 - 2 sin^2)^2 v / 2 +
//   a / 2, with v the 4 pi, K Kbar, eta pi pi0 and a 5 pi and most of K Kbar pi. v and a agree with those of ALEPH without 2 pi and
//   3 pi to 10 - 25 % at 1.25 - 1.65 GeV; linear up to 0.55 each at 2 GeV. The isoscalar current of the light quarks is
//   only a vector current, with the coupling of the omega: a few per cent of the sum, neglected;
// - strange, s sbar. Vector current: e+ e- -> K* Kbar with isospin 0 and phi eta (BaBar, arXiv:0710.4451), phi pi pi (BaBar,
//   arXiv:1103.3001), all attributed to s sbar; other states (K Kbar pi pi, ...) fill it up to 0.55, from 1.6 to 1.85 GeV, where BaBar
//   finds them to rise. Axial current: not measured. The f_1(1420), as partner of the a_1 with its decay constant times f_phi /
//   f_rho, decaying into K* Kbar, and other states up to 0.55 from 1.6 to 2 GeV, a model. The width from both and the
//   phi, eta and eta' is that of the quarks to 2 % of the hadronic width at 2.2 GeV.
// Charge conjugation forbids pi0 pi0, eta pi0, eta eta and K_S K_S.
enum class Current { charged, light, strange };

double multi_hadron_spectral_function(double W, Current current = Current::charged);

// lowest mass [GeV] with multi_hadron_spectral_function() > 0, and its largest value up to W
double multi_hadron_threshold(Current current = Current::charged);
double multi_hadron_maximum(double W, Current current = Current::charged);

// width of N -> l- + these hadrons (nu + hadrons for a neutral current, m_l = 0) over that of N -> l- u dbar with free massless
// quarks (and massless l), G_F^2 m_N^5 |V_ud U|^2 / (64 pi^3), without V_ud for a neutral current: the integral over W of the
// spectral function
double multi_hadron_width(double m_N, double m_l, Current current = Current::charged);

// range of the largest W, m_N - m_l [GeV], in which the width goes over from multi_hadron_width() to the quarks minus the
// one-meson channels: they agree there to 4 % (u dbar) and 10 - 13 % (neutral), but below the quarks say nothing about the few open channels
double const spectral_width_until = 2., quark_width_from = 2.2;

enum class MultiHadrons { four_pions, two_kaons, two_kaons_pion, eta_two_pions, phi_eta, rest };

// probability of each group at the mass W, in the order of the enum; the power is not used for the strange current, whose groups
// have the shape of the e+ e- data up to 2.5 GeV and fall as W^-4 above
std::vector<double> multi_hadron_probabilities(double W, double power = 4., Current current = Current::charged);

// whether the hadrons (undecayed) of a u dbar string belong to the rest: not pi pi and 3 pi (the l rho and l a_1 channels),
// not eta pi and eta' pi (G parity), not one of the other groups. Resonances count as the pions and kaons they decay into.
// Neutral strings: also not two of pi0, eta and eta' (charge conjugation), not phi eta, which is a group, and not the states without
// kaons that have the wrong isospin for certain: 1 for u ubar and d dbar (not eta omega), 0 for s sbar (not phi rho0).
bool string_state_allowed(std::vector<int> const& hadrons, Current current = Current::charged);

// Hadrons of the group at rest with the mass W: a few resonances and pions in phase space (omega pi, rho pi pi, K* Kbar, eta rho,
// omega pi pi, ...), with the charge states as in tau decays. sign = +1 for u dbar, -1 for d ubar. For the rest five pions (s sbar:
// phi pi pi below 1.65 GeV and K* Kbar pi above): all of it up to 1.65 GeV, above only if the string gives none of its states.
struct Hadrons {
    std::vector<int> ids;
    std::vector<double> masses;
    std::vector<Pythia8::Vec4> momenta;
};
Hadrons multi_hadrons(Pythia8::ParticleData& particle_data, Pythia8::Rndm& rndm, MultiHadrons group, double W, int sign, Current current = Current::charged);

// highest W [GeV] with the composition from exclusive tau decays alone
double const tau_data_limit = 1.65;

}
