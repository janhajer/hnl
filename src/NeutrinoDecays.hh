#pragma once

#include <complex>
#include <functional>
#include <map>
#include <optional>
#include <tuple>
#include <utility>
#include <vector>

#include "Pythia8/Basics.h"
#include "Pythia8/HadronWidths.h"
#include "Pythia8/ParticleData.h"
#include "Pythia8/StandardModel.h"

#include "MultiHadrons.hh"

namespace hnl {

// The spin of the HNL between its production and its decay.
//
// Every HNL vertex is V-A: the HNL couples through its mixing with a left-handed neutrino. Between the chiral projectors,
// P_L u ubar P_R = P_L (k - m s) / 2 P_R and P_L v vbar P_R = P_L (k + m s) / 2 P_R for a spinor of momentum k, mass m and
// spin four-vector s (u ubar = (k + m)(1 + gamma_5 s) / 2, v vbar = (k - m)(1 + gamma_5 s) / 2, s the physical spin).
// So |M|^2 of a process with an HNL of spin s is half the spin-summed |M|^2 with
//     k_N -> k_N - L m_N s
// in the trace of the HNL line only (not in q^2 or the form factors), where L = +1 if the HNL is created or annihilated
// like a neutrino (u spinor: B0 -> D- mu+ N, tau- -> N pi-, N -> mu- pi+) and L = -1 like an antineutrino (v spinor:
// Lambda_b -> Lambda_c mu- N, tau- -> nu_tau mu- N, N -> mu+ pi-). L is fixed by lepton-number conservation at the vertex
// (lepton_number() of the other leptons); a Majorana HNL is created and decays with either sign, a Dirac one only with L
// = +1 (N) or -1 (Nbar).
//
// The spin-summed |M|^2 of the production is linear in k_N, J.k_N, which gives the polarisation four-vector of the HNL,
//     P = L (m_N J / (J.k_N) - k_N / m_N),     P.k_N = 0, -P.P <= 1,
// and the decay distribution of the polarised HNL is |M|^2 of the decay at s = P: for a narrow HNL the chain factorises,
// sum_spins |sum_s M_D(s) M_P(s)|^2 = |M_P|^2_summed |M_D(P)|^2. Checked against the chain with explicit spinors,
// including the Majorana propagator of lepton-number violating chains.
//
// The same holds for the tau in tau -> N X (MesonDecays): its V-A production (D_s -> tau nu, B -> D tau nu, ...) gives it
// the polarisation P_tau, with L = +1 for tau-, and k_tau -> k_tau - L m_tau P_tau in its line enters both its decay and
// the J of the HNL.

// 2 (k_a h)(k_b h) - h^2 (k_a k_b): a quarter of the spin-summed trace of [ubar_a h (1 - gamma_5) v_b] for a real current h
double lepton_tensor(Pythia8::Vec4 const& h, Pythia8::Vec4 const& k_a, Pythia8::Vec4 const& k_b);

// the same for a vector meson of momentum p, summed over its three real polarisation vectors
double vector_lepton_tensor(Pythia8::Vec4 const& p, Pythia8::Vec4 const& k_a, Pythia8::Vec4 const& k_b);

// J with f(v) = J.v for all v, for f linear in v (the spin-summed |M|^2 as a function of k_N)
Pythia8::Vec4 gradient(std::function<double(Pythia8::Vec4 const&)> const& f);

// polarisation four-vector P = L (m_N J / (J.k_N) - k_N / m_N) of an HNL produced with the J of its |M|^2; zero if J.k_N <= 0
Pythia8::Vec4 polarisation(Pythia8::Vec4 const& J, Pythia8::Vec4 const& k_N, int L);

// rotates the momenta (products at rest, distributed as the spin-summed |M|^2) uniformly in SO(3) until accepted with
// M(s) / (M(s) + M(-s)), where matrix_element(s) is |M|^2 of the current momenta for the decaying fermion with spin s,
// linear in s; false if no orientation is accepted
bool rotate_with_spin(Pythia8::Rndm& rndm, std::vector<Pythia8::Vec4>& momenta, Pythia8::Vec4 const& s, std::function<double(Pythia8::Vec4 const&)> const& matrix_element);

// Form factor F(s), F(0) = 1, of the vector current of V -> P_1 P_2 (rho -> pi pi, K* -> K pi),
// <P_1 P_2|J^mu|0> ~ F(s) h^mu with h = (p_1 - p_2)_T: p-wave Breit-Wigners with running widths, the V and its excitations
// with the masses, widths and weights of Pythia's tau decays (Kuhn-Santamaria: rho(770), rho(1450), rho(1700); Belle's fit,
// arXiv:0706.2231: K*(892), K*(1410)), not the particle data of the V. In the narrow-width limit the current is g_V times
// the polarisation vector of the V.
std::complex<double> vector_form_factor(Pythia8::ParticleData& particle_data, int id, double s, double m_1, double m_2);

// |F(s)|^2 p*^3 / sqrt(s) of V -> P_1 P_2: the spectral function of the pair up to a constant (a narrow V has
// g_V^2 / m_V^2 delta(s - m_V^2))
double vector_spectral_function(Pythia8::ParticleData& particle_data, int id, double s, double m_1, double m_2);

// a decay V -> P_1 P_2 of a rho or K* in its decay table: position, masses and branching ratio
struct VectorPair {
    int channel;
    double m_1, m_2, ratio;
};

std::vector<VectorPair> vector_pairs(Pythia8::ParticleData& particle_data, int id);

// h = (p_1 - p_2) - q (p_1^2 - p_2^2) / q^2, q = p_1 + p_2: the spin-one part of p_1 - p_2
Pythia8::Vec4 transverse_current(Pythia8::Vec4 const& p_1, Pythia8::Vec4 const& p_2);

// epsilon_{mu nu rho sigma} a^mu b^nu c^rho d^sigma with epsilon_{0123} = 1
double epsilon(Pythia8::Vec4 const& a, Pythia8::Vec4 const& b, Pythia8::Vec4 const& c, Pythia8::Vec4 const& d);

// v with v * a = epsilon(a, b, c, d) for all a
Pythia8::Vec4 epsilon(Pythia8::Vec4 const& b, Pythia8::Vec4 const& c, Pythia8::Vec4 const& d);

// The HNL channels of NeutrinoResonance by their matrix element: l P and l V, nu P0 and nu V0 (two-body), l l' nu
// through the charged current (meMode 94), nu l l and nu nu nubar (meMode 0), l- U Dbar through the charged current
// (meMode 94) and nu q qbar through the neutral one (meMode 93)
enum class NeutrinoChannel { lepton_pseudoscalar, lepton_vector, neutrino_pseudoscalar, neutrino_vector, leptons, neutrino_leptons, neutrinos, charged_quarks, neutral_quarks, unknown };

NeutrinoChannel neutrino_channel(Pythia8::DecayChannel const& channel);

// Lightest hadronic mass [GeV] of the states that the one-meson channels of the current of a quark q and an antiquark
// qbar' (signs do not matter; neutral current for q = q') do not cover; the remainder of the inclusive width over these
// channels (NeutrinoResonance) is open above it. Light currents: tau spectral functions are saturated by pi, pi pi and
// 3 pi below about 1 GeV; s sbar has K Kbar pi, hardly any below 1.2 GeV; currents with a c or b quark: the open-flavour
// thresholds D pi, D K, D Dbar, B pi, B_c pi, B Bbar.
double remainder_threshold(int quark, int antiquark);

// Mass of the lightest two mesons with the flavours of q and qbar' (signs do not matter), as Pythia's mini-string
// fragmentation forms them: the lightest q qbar' meson and a pi0, or the lightest q fbar and f qbar' mesons with
// f = u, d, s (lightest as in StringFlav::combineToLightest(): pi0 for u ubar and d dbar, eta for s sbar). Below it a
// q qbar' system can only be a single meson, and the fragmentation fails unless another hadron takes the recoil:
// c dbar 2.004 GeV (D0 pi+), c sbar 2.103 GeV (D_s pi0, isospin violating), c cbar 3.116 GeV (eta_c pi0).
double two_hadron_threshold(Pythia8::ParticleData& particle_data, int quark, int antiquark);

// Lowest mass of the q qbar' pair of a quark channel (the remainder of its current): two_hadron_threshold(), and for
// currents with a c or b quark also remainder_threshold(), where the remainder starts (D pi 2.01, D K 2.36, D Dbar 3.74,
// B pi 5.42 GeV); below it these currents are the one-meson channels (D, D*, D_s, D_s*, eta_c, J/psi, B). For the light
// currents remainder_threshold() only decides where the remainder opens: their multi-hadron states (K Kbar, 4 pi, ...)
// start below it, and the pair keeps the constituent masses as lower end.
double quark_pair_threshold(Pythia8::ParticleData& particle_data, int quark, int antiquark);

// whether the products are those of l- u dbar (products dbar u l-) or its conjugate, whose hadrons follow tau decays
// (MultiHadrons.hh)
bool is_up_down(std::vector<int> const& ids);

// the current of the products l- u dbar, nu u ubar, nu d dbar or nu s sbar whose hadrons follow MultiHadrons.hh, none for others
std::optional<Current> multi_hadron_current(std::vector<int> const& ids);

// Decay products as Pythia's DecayHandler::chainDecay() takes them, without the decaying particle: ids, masses, momenta
// and the mother of each, 0 for the decaying particle and k for the k-th product (counted from 1), so that a product can
// decay in turn (e.g. N -> l rho, rho -> pi pi with the correlations of the whole chain)
struct Products {
    std::vector<int> ids;
    std::vector<int> mothers;
    std::vector<double> masses;
    std::vector<Pythia8::Vec4> momenta;
};

// Decays of spin-one mesons whose correlation with the spin of their mother is known, by their products: two
// pseudoscalars (rho -> pi pi, D* -> D pi, phi -> K K), a pseudoscalar and a photon (D_s* -> D_s gamma, omega -> pi0
// gamma), a lepton pair (J/psi -> l+ l-), three pseudoscalars (omega, phi -> pi+ pi- pi0) and a spin-one meson and a
// pseudoscalar (a_1 -> rho pi in the S wave, phi, J/psi -> rho pi in the P wave)
enum class VectorDecay { two_pseudoscalars, pseudoscalar_photon, leptons, three_pseudoscalars, vector_pseudoscalar, unknown };

VectorDecay vector_decay(Pythia8::ParticleData& particle_data, std::vector<int> const& products);

// spin one and massive: the vector and axial-vector mesons
bool is_spin_one(Pythia8::ParticleData& particle_data, int id);

// The currents J_j of the spin-one product `node` (counted from 0) of `products`: the amplitude of its decay with
// polarisation e is sum_j (J_j e), so that the sum over e of |M|^2 has sum_j J_j^mu J_j^nu in place of the polarisation sum.
// Built from the products of `node` (mothers), recursively for spin-one products that have products in turn; a spin-one
// product without products has the three unit polarisation vectors of its rest frame. Each J_j is orthogonal to the
// momentum of `node`.
std::vector<Pythia8::Vec4> currents(Pythia8::ParticleData& particle_data, Products const& products, int node);

// HNL decays with the spin of the HNL. A channel needs two things: generate(), the products of the HNL at rest distributed
// as the spin-summed |M|^2, and matrix_element(), |M|^2 of the decay of an HNL with spin s, linear in s (in any
// normalisation, so that M(s) + M(-s) is the spin sum). decay() then rotates the generated products at random until they
// are accepted with M(s) / (M(s) + M(-s)) <= 1. This is exact because the spin-summed distribution is rotation invariant
// and the spin-dependent part averages to zero over the rotations.
// l V and nu V: the rho and K* get their mass from the vector current, as the widths of NeutrinoResonance, and decay here
// into two pseudoscalars, l (V -> P_1 P_2) with the vector current F(s) h (the V stays in the event record with mass
// m(P_1 P_2)). Every other V, and the rho and K* when they decay otherwise (with the mass from the current), are left
// undecayed with their polarisations summed; decay_vector() decays them later, when Pythia passes them to MesonDecays,
// with the correlation to the HNL and its spin.
// Quarks: l- U Dbar as l- nu_l' l'+ and nu q qbar as nu l l through the Z alone, with the chiral couplings of the quark;
// MesonDecays fragments them. These channels are the remainders of NeutrinoResonance, the inclusive widths minus the
// one-meson channels, so their quark pair is a system of at least two hadrons: its mass is generated from
// quark_pair_threshold() on (Pythia's constituent masses otherwise), with the matrix element above it. The mass of u dbar
// and of light quark pairs of the neutral current follows the hadrons of tau decays and e+ e- instead (MultiHadrons.hh).
//
// The three-lepton channels are the four-fermion interactions of the HNL below the W and Z masses. N -> nu_alpha f fbar
// (f = l_beta, nu_beta) is the Z exchange and, for f = l_alpha, the W exchange, Fierz rearranged (coefficient +1 for
// (V-A) x (V-A) of anticommuting fields) into the same form,
//     M = -4 G_F / sqrt2 U [ubar_nu gamma^mu P_L u_N][ubar_f gamma_mu (C_L P_L + C_R P_R) v_f],
//     l_beta: C_L = -1/2 + sin^2 theta_W + delta_alpha beta, C_R = sin^2 theta_W,
//     nu_beta: C_L = (1 + delta_alpha beta) / 2, C_R = 0 (for alpha = beta both neutrinos come from either current: the
//     amplitude doubles, the phase space of the identical neutrinos halves),
// so that sum |M|^2 = 128 G_F^2 |U|^2 [C_L^2 (k_N k_fbar)(k_nu k_f) + C_R^2 (k_N k_f)(k_nu k_fbar) + C_L C_R m_f^2 (k_N k_nu)].
// Integrated, this is the width of NeutrinoResonance (1805.08567 eq. (3.4) and table 3 with C_1 = C_L^2 + C_R^2, C_2 = C_L C_R;
// eq. (3.5) for 3 nu).
// N -> l_alpha- l_beta+ nu_beta (alpha != beta) is the W exchange alone, C_L = 1, C_R = 0, as muon decay, and so is
// N -> l- U Dbar; N -> nu q qbar has C_L = T_3 - Q sin^2 theta_W, C_R = - Q sin^2 theta_W.
//
// Correlations along a chain N -> l V, V -> ... (decay_vector()): with the currents J_j of V (currents()) the |M|^2 of the
// whole chain is sum_j T(J_j) with T(h) = lepton_tensor(h, k_l, k_N - L m_N s) positive, so that it is at most T summed
// over the polarisations of V (the |M|^2 with V undecayed) times sum_j |J_j|^2. A decay of V, generated as Pythia would
// (masses, isotropic, flat phase space), is accepted with the ratio; for V inside a chain (a_1 -> rho pi, rho -> pi pi)
// the same holds with the currents of its mother.
enum class VectorStatus { decayed, pythia };

struct NeutrinoDecays {
    // hadron_widths: Pythia's mass-dependent widths, with which it picks the decays of broad hadrons (a_1, K*); without
    // them the channels of the decay table
    NeutrinoDecays(Pythia8::ParticleData* particle_data_, Pythia8::Rndm* rndm_, Pythia8::CoupSM* coup_sm_, Pythia8::HadronWidths* hadron_widths_ = nullptr);
    // whether decay() generates this kind of channel
    bool handles(NeutrinoChannel channel) const;
    // the HNL id (negative: Dirac antineutrino, products conjugated as in Pythia) of mass m_N at rest with polarisation
    // four-vector s (s = (P, 0), |P| <= 1) decays into the products of the channel; their momenta in the HNL rest frame.
    // False if the channel is not handled or the products do not fit.
    bool decay(int id, Pythia8::DecayChannel const& channel, double m_N, Pythia8::Vec4 const& s, Products& products);
    // |M|^2 of N(k_N, spin s) -> products, up to a constant; linear in s. For three leptons |M|^2 / (64 G_F^2 |U|^2), summed
    // over the spins of the products
    double matrix_element(NeutrinoChannel channel, Products const& products, Pythia8::Vec4 const& k_N, Pythia8::Vec4 const& s) const;
    // |M|^2 of N(k_N, spin s) -> l V with the chain of V as far as it is in `chain`: product 0 the lepton, 1 the V, the
    // others the products of V and their products (mothers)
    double chain_weight(Products const& chain, Pythia8::Vec4 const& k_N, Pythia8::Vec4 const& s) const;
    // decays the spin-one meson `node` of `chain` (HNL rest frame, mass m_N, spin s; node has no products yet): its
    // products are appended to `chain` (decayed), or Pythia decays it with only the channels in `pythia_channels` open
    // (channels whose correlation is unknown, picked as Pythia would; empty: all as they are). The rho and K* directly from
    // the HNL decay only
    // into the channels other than two pseudoscalars, which decay() has taken.
    VectorStatus decay_vector(Products& chain, int node, double m_N, Pythia8::Vec4 const& s, std::vector<int>& pythia_channels);
    // a fermion of mass m_N at rest -> f V, products with the ids (and mothers) of f and V set, spin summed: l V and nu V
    // of the HNL, N V of the tau (MesonDecays). The rho and K* get their mass from the vector current and decay here into
    // two pseudoscalars (products 2 and 3, mother the V); for their other decays they stay undecayed with that mass. Every
    // other V isotropic with the mass of its Breit-Wigner.
    bool vector_meson(double m_N, Products& products);
private:
    // the products (ids set) of the HNL at rest, distributed as the spin-summed |M|^2
    bool generate(NeutrinoChannel channel, double m_N, Products& products);
    // two products, isotropic, masses from the particle data (as Pythia)
    bool two_body(double m_N, Products& products);
    // the products of a decay of the V (id) in the products of the HNL
    void add_products(Pythia8::DecayChannel const& channel, int id, Products& products) const;
    // m2 = m(V)^2 of N -> l V from the vector current summed over the pairs with weights ratio, and the pair at that mass
    bool vector_mass(int id, double m_N, double m_l, std::vector<VectorPair> const& pairs, double& m2, std::size_t& pair);
    // l V, V -> P_1 P_2 through the vector current at m(V)^2 = s
    void vector_current(double m_N, double s, Products& products);
    // products l V P_1 P_2 with two pseudoscalars from the V
    bool pseudoscalars(Products const& products) const;
    // three leptons or a lepton and two quarks with the spin-summed matrix_element(); the quarks above quark_pair_threshold()
    bool three_body(NeutrinoChannel channel, double m_N, Products& products);
    // C_L and C_R of the three leptons or of nu q qbar (products in the order of the channel)
    std::pair<double, double> chiral_couplings(NeutrinoChannel channel, std::vector<int> const& ids) const;
    // upper bound of matrix_element() of the unpolarised HNL at rest
    double maximum(NeutrinoChannel channel, double m_N, Products const& products) const;
    Pythia8::ParticleData* particle_data;
    Pythia8::Rndm* rndm;
    Pythia8::CoupSM* coup_sm;
    Pythia8::HadronWidths* hadron_widths;
    std::map<std::tuple<int, int, int, int, int>, double> max_weight;
};

}
