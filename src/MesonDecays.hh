#pragma once

#include <map>
#include <memory>
#include <tuple>

#include "Pythia8/ParticleDecays.h"
#include "NeutrinoDecays.hh"
#include "ThreeBodyWidth.hh"

namespace Pythia8{
    class Pythia;
}

namespace hnl
{

// Meson (and Lambda_b) decays into HNLs with the matrix element instead of phase space, and the decays of the HNLs with
// the polarisation they have from these decays (NeutrinoDecays.hh).
// The HNL channels stay in the decay tables: the channel is picked here as Pythia would, SM channels go back to Pythia,
// and so do the HNL channels without a matrix element for a polarised HNL (Pythia then picks among those only).
struct MesonDecays : public Pythia8::DecayHandler {
    MesonDecays(Pythia8::Pythia& pythia, std::vector<int> const& mesons_);
    ~MesonDecays();
    bool decay(std::vector<int>& ids, std::vector<double>& masses, std::vector<Pythia8::Vec4>& momenta, int line, Pythia8::Event const& event) override;
    // the HNLs, which Pythia sends here first, and the spin-one mesons from their decays; their products as a chain (mothers).
    // The taus through decay(), where the channel is picked (also by handlers deriving from this one), with the two
    // pseudoscalars of the rho or K* of tau -> N V added as products of the V.
    bool chainDecay(std::vector<int>& ids, std::vector<int>& mothers, std::vector<double>& masses, std::vector<Pythia8::Vec4>& momenta, int line, Pythia8::Event const& event) override;
    // the mesons, and the HNLs and spin-one mesons if hnl_spin
    std::vector<int> handledParticles() override;
    // the HNLs decay here with their spin, and the taus of tau -> N X with theirs. Set before Pythia::init(), which adds
    // the HNLs to the handled particles (the taus read it at each decay). Otherwise Pythia decays the HNLs,
    // isotropically, and the taus decay here unpolarised.
    bool hnl_spin = true;
    // hadrons of N -> l- u dbar, nu u ubar and nu d dbar (with hnl_spin): above W = 1.65 GeV the probabilities of K Kbar, K Kbar pi and eta pi pi0 fall as
    // W^-multi_hadron_power. A model (MultiHadrons.hh): vary it, e.g. from 2 to 6, for its uncertainty
    double multi_hadron_power = 4.;
    // polarisation four-vector (in the frame of the event) of the HNL or of the tau in line `line`, from its production as
    // it is in the event: mother and the other daughters of the mother. HNL: if the production is not one of ours
    // (particle gun, W, ...), the helicity pol() of the HNL if it is set (|pol| <= 1), otherwise zero; a tau decaying into
    // it enters with its own polarisation. Tau: from P -> tau nu and from the hadron -> h tau nu whose form factors
    // matrix_element() knows, whatever the mother is; from b hadron -> h tau nu without them with Pythia's free-quark matrix
    // element (meMode 22); from W -> tau nu (helicity -1 for tau-); zero otherwise. tau -> N X uses the polarisation of the
    // tau both for its decay and for the HNL.
    Pythia8::Vec4 polarisation(Pythia8::Event const& event, int line);
    // lepton number with which the HNL in line `line` is created: +1 like a neutrino (B0 -> D- mu+ N), -1 like an
    // antineutrino (anti-B0 -> D+ mu- N); 0 if its mother is not one of ours
    int production_lepton_number(Pythia8::Event const& event, int line);
    // event line of a meson that has to decay into HNLs (0: none)
    int forced = 0;
    // all tau leptons decay into HNLs (needs TauResonance and 15 among the handled particles)
    bool force_tau = false;
    // |M|^2 / (4 G_F^2 |V|^2 |U|^2) of meson(p) -> daughter(p_to) lepton(k_l) N(k_N)
    double matrix_element(int id_from, int id_to, Pythia8::Vec4 const& p, Pythia8::Vec4 const& p_to, Pythia8::Vec4 const& k_l, Pythia8::Vec4 const& k_N);
    // density in (q2, cos_theta, phi) at rest; sets the momenta
    double weight(int id_from, int id_to, double m_from, double m_to, double m_l, double m_N, double q2, double cos_theta, double phi, Pythia8::Vec4& p_to, Pythia8::Vec4& k_l, Pythia8::Vec4& k_N);
    // meson at rest -> daughter, lepton and N, distributed according to the matrix element
    bool three_body(int id_from, int id_to, double m_from, double m_to, double m_l, double m_N, Pythia8::Vec4& p_to, Pythia8::Vec4& k_l, Pythia8::Vec4& k_N);
private:
    void restore();
    // fragments the quarks of an HNL decay: the hadrons replace them
    bool hadronise(Products& products, double m_N);
    // a spin-one meson from an HNL decayed here
    bool vector_decay(std::vector<int>& ids, std::vector<int>& mothers, std::vector<double>& masses, std::vector<Pythia8::Vec4>& momenta, int line, Pythia8::Event const& event);
    // tau at rest -> N h, N l nubar_l or nu_tau l N (products as in the decay table), with the V-A matrix element of an
    // unpolarised tau; decay() then turns the products to the spin of the tau. The rho and K* of N V with the vector current
    // (NeutrinoDecays::vector_meson()): their two pseudoscalars, or another decay of theirs, follow with mother 2 (the V).
    bool tau_decay(std::vector<int> const& products, double m_tau, Products& result);
    // the V of tau -> N V (products), undecayed, into a decay other than two pseudoscalars
    void vector_other_decay(Products& products);
    Pythia8::ParticleData* particle_data;
    Pythia8::Rndm* rndm;
    Pythia8::Settings* settings;
    std::unique_ptr<Pythia8::Pythia> hadroniser; // fragments the quarks of HNL decays
    bool leave_to_pythia = false; // chainDecay() has switched off channels for Pythia's decay that follows
    Products vector_products; // from decay() of a tau: the products of the V of tau -> N V, which chainDecay() adds
    std::vector<int> mesons;
    MesonThreeBodyWidth three_body_width;
    NeutrinoDecays neutrino_decays;
    std::map<std::tuple<int, int, int, int, int>, double> max_weight;
    std::vector<std::tuple<Pythia8::ParticleDataEntryPtr, int, int>> switched_off;
};

}
