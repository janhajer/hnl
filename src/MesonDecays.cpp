#include <algorithm>
#include <array>
#include <functional>
#include <map>
#include <string>

#include "Pythia8/Pythia.h"

#include "MesonDecays.hh"
#include "MultiHadrons.hh"
#include "ExcitedCharm.hh"
#include "BaryonDecays.hh"
#include "FormFactors.hh"
#include "TauResonance.hh"
#include "id.hh"
#include "util/math.hh"
#include "pythia.hh"

namespace hnl {

namespace {

// a Majorana HNL also has the charge conjugated channels (lepton number -1); a Dirac one only N -> l- X+ and N -> nu X
bool has_antineutrino_channels(Pythia8::ParticleDataEntry const& entry) {
    bool result = false;
    for_each(entry, [&](Pythia8::DecayChannel const& channel) {
        int L = 0;
        for (int i = 0; i < channel.multiplicity(); ++i) L += lepton_number(channel.product(i));
        if (L < 0) result = true;
    });
    return result;
}

// the spin-one mesons that HNLs decay into, directly or in the decays of those (a_1 -> rho pi, phi -> rho pi, ...)
std::vector<int> spin_one_mesons() {
    using namespace pdg;
    return {rho_0, rho_plus, omega, phi, K_star_0, K_star_plus, a_1_0, a_1_plus, D_star_plus, D_s_star, J_psi};
}

// whether matrix_element() knows hadron -> h l N: the form factors of the library, whatever the channels of the run
bool has_matrix_element(int id_from, int id_to) {
    using namespace pdg;
    id_from = std::abs(id_from);
    id_to = std::abs(id_to);
    if (id_from == Lambda_b) return id_to == Lambda_c || id_to == proton || is_excited_lambda_c(id_to);
    if (id_from == Xi_b_minus || id_from == Xi_b_0) return id_to == (id_from == Xi_b_minus ? Xi_c_0 : Xi_c_plus);
    if (id_from == Lambda_c) return id_to == Lambda;
    if (is_excited_charm(id_to)) return is_B(id_from) || is_B_s(id_from);
    return is_meson(id_from) && has_form_factors(id_from, id_to);
}

// the two pseudoscalars of the rho or K* of tau -> N V
bool is_pseudoscalar_pair(int id_1, int id_2) {
    auto pseudoscalar = [](int id) { return is_pi(std::abs(id)) || is_K(std::abs(id)); };
    return pseudoscalar(id_1) && pseudoscalar(id_2);
}

// |M|^2 of tau -> N h, N l nubar_l or nu_tau l N (products in the order of the channel) with k_tau in the line of the tau,
// k_tau - L m_tau s for a tau of spin s: [ubar_N h (1 - gamma_5) u_tau] with h = p_h (vectors: summed over their
// polarisations; N V P_1 P_2: the vector current (p_1 - p_2)_T, whose form factor depends on m(V) only), 64 (k_tau k_c)(k_a k_b)
double tau_matrix_element(std::vector<int> const& products, Pythia8::Vec4 const& k_tau, std::vector<Pythia8::Vec4> const& k) {
    if (products.size() == 4 && is_pseudoscalar_pair(products[2], products[3])) return lepton_tensor(transverse_current(k[2], k[3]), k_tau, k[0]);
    if (is_lepton(std::abs(products[1]))) return tau_leptonic_matrix_element(k_tau, k[0], k[1], k[2]);
    return is_vector_meson(std::abs(products[1])) ? vector_lepton_tensor(k[1], k_tau, k[0]) : lepton_tensor(k[1], k_tau, k[0]);
}

}

MesonDecays::MesonDecays(Pythia8::Pythia& pythia, std::vector<int> const& mesons_) :
    particle_data(&pythia.particleData), rndm(&pythia.rndm), settings(&pythia.settings), mesons(mesons_), neutrino_decays(particle_data, rndm, &pythia.coupSM, &pythia.hadronWidths) {
    three_body_width.set_pointers(particle_data);
}

MesonDecays::~MesonDecays() = default;

std::vector<int> MesonDecays::handledParticles() {
    auto result = mesons;
    if (hnl_spin) for (auto list : {heavy_neutral_leptons(), spin_one_mesons()}) for (auto id : list) if (std::find(result.begin(), result.end(), id) == result.end()) result.push_back(id);
    return result;
}

void MesonDecays::restore() {
    for (auto& [entry, pos, on_mode] : switched_off) entry->channel(pos).onMode(on_mode);
    switched_off.clear();
}

bool MesonDecays::chainDecay(std::vector<int>& ids, std::vector<int>& mothers, std::vector<double>& masses, std::vector<Pythia8::Vec4>& momenta, int line, Pythia8::Event const& event) {
    restore();
    leave_to_pythia = false;
    int id = ids[0];
    if (std::abs(id) == pdg::tau) {
        vector_products = Products();
        if (!decay(ids, masses, momenta, line, event)) {
            leave_to_pythia = true; // Pythia calls decay() again and then decays the tau itself
            return false;
        }
        mothers.resize(ids.size(), 0);
        for (std::size_t pos = 0; pos < vector_products.ids.size(); ++pos) {
            ids.push_back(vector_products.ids[pos]);
            mothers.push_back(vector_products.mothers[pos]);
            masses.push_back(vector_products.masses[pos]);
            momenta.push_back(vector_products.momenta[pos]);
        }
        return true;
    }
    if (!hnl_spin) return false;
    if (is_spin_one(*particle_data, id)) return vector_decay(ids, mothers, masses, momenta, line, event);
    if (!is_heavy_neutral_lepton(std::abs(id))) return false; // mesons: decay()
    auto entry = particle_data->particleDataEntryPtr(id);
    if (!entry->preparePick(id, masses[0])) return false;
    auto const& channel = entry->pickChannel();
    auto switch_off = [&](auto const& condition) {
        for (int pos = 0; pos < entry->sizeChannels(); ++pos) if (condition(entry->channel(pos))) {
            switched_off.emplace_back(entry, pos, entry->channel(pos).onMode());
            entry->channel(pos).onMode(0);
        }
    };
    if (!neutrino_decays.handles(neutrino_channel(channel))) { // Pythia picks again, among the channels not handled here
        switch_off([&](Pythia8::DecayChannel const& other) { return neutrino_decays.handles(neutrino_channel(other)); });
        leave_to_pythia = true;
        return false;
    }
    // A Dirac HNL without antiparticle in the particle data that is created like an antineutrino has the channels of N.
    // It decays here as Nbar, with the products conjugated; the channels left to Pythia keep those of N.
    if (!entry->hasAnti() && production_lepton_number(event, line) == -1 && !has_antineutrino_channels(*entry)) id = -id;
    auto s = polarisation(event, line);
    s.bstback(momenta[0], masses[0]); // the rest frame of the HNL in which the products are generated
    Products products;
    auto kind = neutrino_channel(channel);
    bool quarks = kind == NeutrinoChannel::charged_quarks || kind == NeutrinoChannel::neutral_quarks;
    // Quarks above quark_pair_threshold() fail to fragment only if the shower takes the string below the lightest two
    // hadrons (a photon, g -> q qbar); they are generated again. Left to Pythia, a pair it cannot fragment makes it decay the HNL again, into a
    // channel picked anew, so that the channel would lose events.
    bool success = false;
    for (int tries = 0; tries < (quarks ? 100 : 10) && !success; ++tries) success = neutrino_decays.decay(id, channel, masses[0], s, products) && (!quarks || hadronise(products, masses[0]));
    if (!success) { // Pythia decays this channel, without the spin
        if (quarks) warn("MesonDecays: the quarks of", products.ids, "at m_N =", masses[0], "do not fragment; left to Pythia");
        switch_off([&](Pythia8::DecayChannel const& other) { return &other != &channel; });
        leave_to_pythia = true;
        return false;
    }
    for (std::size_t pos = 0; pos < products.ids.size(); ++pos) {
        auto momentum = products.momenta[pos];
        momentum.bst(momenta[0], masses[0]);
        ids.push_back(products.ids[pos]);
        mothers.push_back(products.mothers[pos]);
        masses.push_back(products.masses[pos]);
        momenta.push_back(momentum);
    }
    return true;
}

// N -> l q qbar' or nu q qbar: the quarks shower and fragment in a second Pythia with the settings of this one, as Pythia
// would do them in the decay (ParticleDecays:FSRinDecays). An external decay cannot give the quarks colours (and Pythia's
// check of the event rejects quarks or strings without them), so the hadrons, undecayed, replace the quarks as products
// of the HNL. The pair has at least the mass of two hadrons (NeutrinoDecays::three_body()); there is no other hadron to
// take the recoil of a lighter system, which the mini-string fragmentation would turn into a single meson. The second
// Pythia gets the hadron masses and widths of this one, with which that mass is computed.
// u dbar, u ubar, d dbar and s sbar have the composition of tau decays and e+ e- (MultiHadrons.hh): the group of hadrons is drawn first; the rest above 1.65 GeV comes
// from the string, fragmented until it is none of the other groups or of the one-meson channels.
bool MesonDecays::hadronise(Products& products, double m_N) {
    if (!hadroniser) {
        hadroniser = std::make_unique<Pythia8::Pythia>(xml_dir(), false);
        for (auto prefix : {"StringFlav:", "StringZ:", "StringPT:", "StringFragmentation:", "MiniStringFragmentation:", "FragmentationSystems:", "Fragmentation:", "HadronLevel:", "TimeShower:"}) {
            auto lower = std::string(prefix);
            std::transform(lower.begin(), lower.end(), lower.begin(), ::tolower);
            for (auto const& [key, flag] : settings->getFlagMap(lower)) if (key.rfind(lower, 0) == 0) hadroniser->settings.flag(key, flag.valNow);
            for (auto const& [key, mode] : settings->getModeMap(lower)) if (key.rfind(lower, 0) == 0) hadroniser->settings.mode(key, mode.valNow);
            for (auto const& [key, parm] : settings->getParmMap(lower)) if (key.rfind(lower, 0) == 0) hadroniser->settings.parm(key, parm.valNow);
            for (auto const& [key, word] : settings->getWordMap(lower)) if (key.rfind(lower, 0) == 0) hadroniser->settings.word(key, word.valNow);
        }
        for (auto const& [id, entry] : *particle_data) if (entry->isHadron()) if (auto copy = hadroniser->particleData.findParticle(id)) {
            copy->setM0(entry->m0());
            copy->setMWidth(entry->mWidth());
            copy->setMMin(entry->mMin());
            copy->setMMax(entry->mMax());
        }
        hadroniser->readString("ProcessLevel:all = off");
        hadroniser->readString("HadronLevel:Decay = off"); // the hadrons decay in this Pythia
        hadroniser->readString("Print:quiet = on");
        hadroniser->readString("Random:setSeed = on");
        hadroniser->readString("Random:seed = " + std::to_string(1 + int(9e8 * rndm->flat())));
        if (!hadroniser->init()) warn("MesonDecays: the Pythia that fragments the quarks of HNL decays does not initialise");
    }
    int quark = -1, antiquark = -1;
    for (std::size_t pos = 0; pos < products.ids.size(); ++pos) if (is_quark(std::abs(products.ids[pos]))) (products.ids[pos] > 0 ? quark : antiquark) = pos;
    if (quark < 0 || antiquark < 0) return false;
    auto pair = products.momenta[quark] + products.momenta[antiquark];
    Products result;
    for (std::size_t pos = 0; pos < products.ids.size(); ++pos) if (!is_quark(std::abs(products.ids[pos]))) {
        result.ids.push_back(products.ids[pos]);
        result.mothers.push_back(0);
        result.masses.push_back(products.masses[pos]);
        result.momenta.push_back(products.momenta[pos]);
    }
    auto add = [&](int id, double mass, Pythia8::Vec4 const& momentum) {
        result.ids.push_back(id);
        result.mothers.push_back(0);
        result.masses.push_back(mass);
        result.momenta.push_back(momentum);
    };
    auto current = multi_hadron_current(products.ids);
    auto add_group = [&](MultiHadrons group) {
        double W = pair.mCalc();
        auto hadrons = multi_hadrons(*particle_data, *rndm, group, W, is_up_type(products.ids[quark]) ? 1 : -1, *current);
        for (std::size_t pos = 0; pos < hadrons.ids.size(); ++pos) {
            hadrons.momenta[pos].bst(pair, W);
            add(hadrons.ids[pos], hadrons.masses[pos], hadrons.momenta[pos]);
        }
        products = result;
        return !hadrons.ids.empty();
    };
    if (current) {
        auto probabilities = multi_hadron_probabilities(pair.mCalc(), multi_hadron_power, *current);
        int group = rndm->pick(probabilities);
        if (MultiHadrons(group) != MultiHadrons::rest || pair.mCalc() <= tau_data_limit) return add_group(MultiHadrons(group));
    }
    auto& event = hadroniser->event;
    auto fragment = [&] {
        event.reset();
        event.append(products.ids[quark], 23, 101, 0, products.momenta[quark], products.masses[quark]);
        event.append(products.ids[antiquark], 23, 0, 101, products.momenta[antiquark], products.masses[antiquark]);
        event[1].scale(m_N);
        event[2].scale(m_N);
        event[0].p(pair); // the system, against which Pythia checks energy and momentum
        event[0].m(pair.mCalc());
        if (settings->flag("ParticleDecays:FSRinDecays")) hadroniser->forceTimeShower(1, 2, m_N);
        return hadroniser->forceHadronLevel(false);
    };
    // baryons only from the first string: a baryon pair is one of the few light states allowed, and trying again until there is
    // one that is allowed would give several times as many as Pythia
    auto allowed = [&](bool baryons) {
        std::vector<int> hadrons;
        for (int line = 0; line < event.size(); ++line) if (event[line].isFinal()) {
            if (!baryons && particle_data->isBaryon(event[line].id())) return false;
            hadrons.push_back(event[line].id());
        }
        return string_state_allowed(hadrons, *current);
    };
    bool success = false;
    for (int tries = 0; tries < (current ? 2000 : 1) && !success; ++tries) success = fragment() && (!current || allowed(tries == 0));
    if (!success) return current && add_group(MultiHadrons::rest);
    for (int line = 0; line < event.size(); ++line) if (event[line].isFinal()) add(event[line].id(), event[line].m(), event[line].p());
    products = result;
    return true;
}

// A spin-one meson from an HNL decayed here, directly (N -> l V) or through spin-one mesons decayed here (a_1 -> rho pi):
// the chain from the HNL as it is in the event, in the rest frame of the HNL, and its decay with the correlation to the
// lepton and the spin of the HNL (NeutrinoDecays::decay_vector()).
bool MesonDecays::vector_decay(std::vector<int>& ids, std::vector<int>& mothers, std::vector<double>& masses, std::vector<Pythia8::Vec4>& momenta, int line, Pythia8::Event const& event) {
    int top = line;
    while (true) { // up to the HNL through spin-one mesons that are products of decays here (status 93)
        if (event[top].statusAbs() != 93 || event[top].mother1() <= 0 || event[top].mother2() > 0) return false;
        int mother = event[top].mother1();
        if (is_heavy_neutral_lepton(event[mother].idAbs())) break;
        if (!is_spin_one(*particle_data, event[mother].id())) return false;
        top = mother;
    }
    auto const& hnl = event[event[top].mother1()];
    auto daughters = hnl.daughterList();
    if (daughters.size() != 2) return false;
    int lepton = daughters[0] == top ? daughters[1] : daughters[0];
    if (!is_lepton(event[lepton].idAbs())) return false;
    Products chain;
    std::map<int, int> index; // event line -> position in the chain
    std::function<void(int, int)> add = [&](int at, int mother) {
        index[at] = chain.ids.size();
        auto p = event[at].p();
        p.bstback(hnl.p(), hnl.m());
        chain.ids.push_back(event[at].id());
        chain.mothers.push_back(mother);
        chain.masses.push_back(event[at].m());
        chain.momenta.push_back(p);
        if (!is_spin_one(*particle_data, event[at].id()) || event[at].status() > 0) return;
        auto products = event[at].daughterList();
        if (products.empty() || event[products[0]].statusAbs() != 93) return; // decayed by Pythia: polarisations summed
        int position = index[at] + 1;
        for (int product : products) add(product, position);
    };
    add(lepton, 0);
    add(top, 0);
    if (!index.count(line)) return false;
    auto s = polarisation(event, event[top].mother1());
    s.bstback(hnl.p(), hnl.m());
    std::size_t size = chain.ids.size();
    std::vector<int> pythia_channels;
    if (neutrino_decays.decay_vector(chain, index[line], hnl.m(), s, pythia_channels) == VectorStatus::pythia) {
        if (!pythia_channels.empty()) {
            auto entry = particle_data->particleDataEntryPtr(ids[0]);
            for (int pos = 0; pos < entry->sizeChannels(); ++pos) if (std::find(pythia_channels.begin(), pythia_channels.end(), pos) == pythia_channels.end()) {
                switched_off.emplace_back(entry, pos, entry->channel(pos).onMode());
                entry->channel(pos).onMode(0);
            }
        }
        leave_to_pythia = true;
        return false;
    }
    for (std::size_t pos = size; pos < chain.ids.size(); ++pos) {
        auto momentum = chain.momenta[pos];
        momentum.bst(hnl.p(), hnl.m());
        ids.push_back(chain.ids[pos]);
        mothers.push_back(0);
        masses.push_back(chain.masses[pos]);
        momenta.push_back(momentum);
    }
    return true;
}

int MesonDecays::production_lepton_number(Pythia8::Event const& event, int line) {
    auto const& hnl = event[line];
    if (hnl.mother1() <= 0 || hnl.mother2() > 0) return 0;
    auto const& parent = event[hnl.mother1()];
    if (std::find(mesons.begin(), mesons.end(), parent.idAbs()) == mesons.end()) return 0;
    int L = lepton_number(parent.id());
    for (auto daughter : parent.daughterList()) if (daughter != line) L -= lepton_number(event[daughter].id());
    return std::abs(L) == 1 ? L : 0;
}

// Polarisation of the HNL or of the tau in line `line`, from its production as the event has it: the mother and its other
// daughters, in the rest frame of the mother. The spin-summed |M|^2 of the production is linear in the momentum k of the
// particle; J is its gradient and P = L (m J / (J.k) - k / m) (NeutrinoDecays.hh).
// - HNL: every production of MesonDecays and TauResonance; from a mother not handled here (W, Z, a particle gun) the
//   helicity pol() it is given, if set. In tau -> N X the tau enters with its own polarisation: k_tau -> k_tau - L m_tau
//   s_tau in its line.
// - tau, whatever its mother (the kinematics are those of Pythia's SM decay): k_tau in place of k_l and the neutrino (or
//   HNL) in place of k_N, in P -> l N and, if matrix_element() knows the transition, in hadron -> h l N. A b hadron -> h tau
//   nu without form factors here (B -> a_1, f_2, ...; B_c -> psi(2S); the partonic Omega_b -> nubar tau c (ss), which Pythia
//   turns into an Omega_c(*), while the partonic Xi_b gives a Xi_c, with form factors) has the polarisation of the matrix
//   element with which Pythia generates it (meMode 22, the free-quark (P k_nu)(p_h k_tau) of b -> c tau nu with the hadron
//   as the c quark), so that polarisation and kinematics agree. An approximation: for the spin-0 hadrons (a_0, f_0, eta_c(2S);
//   3e-4 of the b-hadron taus) the longitudinal polarisation in the tau nu frame is positive, as in B -> D tau nu, against
//   about -0.25 from the free quark. W -> tau nu: helicity -1 for tau-, +1 for tau+ in the rest frame of the W, whatever the
//   polarisation of the W (V-A with a massless neutrino; corrections of order m_tau^2 / m_W^2), also after QED radiation of
//   the tau (the W is the mother of its top copy). Unpolarised from anything else (Z, Upsilon -> tau tau, B -> K tau tau, a
//   photon in place of the hadron) and without hnl_spin.
Pythia8::Vec4 MesonDecays::polarisation(Pythia8::Event const& event, int line) {
    auto const& particle = event[line]; // the HNL or the tau
    bool tau = particle.idAbs() == pdg::tau;
    if (tau && !hnl_spin) return Pythia8::Vec4(); // the tau decays unpolarised, as before
    auto given = [&]() { // HNL: the helicity pol() along the momentum, if it is set (Pythia: 9 if unknown); tau: none
        double h = particle.pol();
        if (tau || std::abs(h) > 1. || particle.pAbs() <= 0.) return Pythia8::Vec4();
        auto const& p = particle.p();
        double m = particle.m();
        return h * Pythia8::Vec4(p.px() / p.pAbs() * p.e() / m, p.py() / p.pAbs() * p.e() / m, p.pz() / p.pAbs() * p.e() / m, p.pAbs() / m);
    };
    if (tau) { // W -> tau nu
        auto const& top = event[particle.iTopCopyId()];
        if (top.mother1() > 0 && top.mother2() == 0 && event[top.mother1()].idAbs() == pdg::W_plus && particle.pAbs() > 0.) {
            auto const& w = event[top.mother1()];
            auto k = particle.p();
            k.bstback(w.p(), w.m());
            double h = - lepton_number(particle.id()), m_tau = particle.m();
            Pythia8::Vec4 s(h * k.px() / k.pAbs() * k.e() / m_tau, h * k.py() / k.pAbs() * k.e() / m_tau, h * k.pz() / k.pAbs() * k.e() / m_tau, h * k.pAbs() / m_tau);
            s.bst(w.p(), w.m());
            return s;
        }
    }
    if (particle.mother1() <= 0 || particle.mother2() > 0) return given();
    auto const& parent = event[particle.mother1()];
    if (!tau && std::find(mesons.begin(), mesons.end(), parent.idAbs()) == mesons.end()) return given();
    auto p = parent.p();
    double m = parent.m();
    auto at_rest = [&](Pythia8::Vec4 v) {
        v.bstback(p, m);
        return v;
    };
    Pythia8::Vec4 P(0., 0., 0., m), k_N = at_rest(particle.p()), k_l, k_nu, p_h; // k_N: the HNL or the tau
    int L = lepton_number(parent.id()), id_l = 0, id_nu = 0, id_h = 0, line_h = 0, others = 0; // L: lepton number of the HNL
    for (auto daughter : parent.daughterList()) if (daughter != line) {
        int id = event[daughter].id();
        L -= lepton_number(id);
        ++others;
        auto momentum = at_rest(event[daughter].p());
        if (is_light_neutrino(std::abs(id)) || is_heavy_neutral_lepton(std::abs(id))) { // the HNL only next to a tau
            id_nu = id;
            k_nu = momentum;
        } else if (is_lepton(std::abs(id))) {
            id_l = id;
            k_l = momentum;
        } else {
            id_h = id;
            line_h = daughter;
            p_h = momentum;
        }
    }
    if (tau) L = lepton_number(particle.id());
    if (std::abs(L) != 1) return given();
    Pythia8::Vec4 J;
    if (tau) {
        if (others == 1 && id_nu != 0 && is_meson(parent.idAbs()) && parent.idAbs() % 10 == 1) // P -> tau nu
            J = gradient([&](Pythia8::Vec4 const& v) { return lepton_tensor(P, k_nu, v); });
        else if (others == 2 && id_nu != 0 && id_h != 0 && has_matrix_element(parent.id(), id_h)) // hadron -> h tau nu
            J = gradient([&](Pythia8::Vec4 const& v) { return matrix_element(parent.id(), id_h, P, p_h, v, k_nu); });
        else if (others == 2 && id_nu != 0 && std::abs(id_h) > 100 && is_bottom_hadron(parent.id())) J = (P * k_nu) * p_h; // free quark
        else return given();
    } else if (parent.idAbs() == pdg::tau) { // tau -> N X: tau_matrix_element() of the polarised tau over the slot of the HNL
        auto k_tau = P - lepton_number(parent.id()) * m * at_rest(polarisation(event, particle.mother1()));
        int id = particle.id();
        if (others == 1 && id_h != 0) { // (N, h), and (N, V, P_1, P_2) if the V has decayed here into two pseudoscalars
            std::vector<int> ids{id, id_h};
            std::vector<Pythia8::Vec4> k{Pythia8::Vec4(), p_h};
            auto pair = event[line_h].daughterList();
            if (pair.size() == 2 && event[pair[0]].statusAbs() == 93 && is_pseudoscalar_pair(event[pair[0]].id(), event[pair[1]].id()))
                for (int product : pair) {
                    ids.push_back(event[product].id());
                    k.push_back(at_rest(event[product].p()));
                }
            J = gradient([&](Pythia8::Vec4 const& v) {
                k[0] = v;
                return tau_matrix_element(ids, k_tau, k);
            });
        }
        else if (others == 2 && id_l != 0 && std::abs(id_nu) == pdg::nu_tau) // (nu_tau, l, N)
            J = gradient([&](Pythia8::Vec4 const& v) { return tau_matrix_element({id_nu, id_l, id}, k_tau, {k_nu, k_l, v}); });
        else if (others == 2 && id_l != 0 && id_nu != 0) // (N, l, nubar_l)
            J = gradient([&](Pythia8::Vec4 const& v) { return tau_matrix_element({id, id_l, id_nu}, k_tau, {v, k_l, k_nu}); });
        else return given();
    } else if (others == 1 && id_l != 0 && parent.idAbs() % 10 == 1) J = gradient([&](Pythia8::Vec4 const& v) { return lepton_tensor(P, k_l, v); }); // P -> l N
    else if (others == 1 && id_nu != 0 && is_vector_quarkonium(parent.idAbs())) J = gradient([&](Pythia8::Vec4 const& v) { return vector_lepton_tensor(P, k_nu, v); }); // J/psi -> N nu
    else if (others == 2 && id_l != 0 && id_h != 0) J = gradient([&](Pythia8::Vec4 const& v) { return matrix_element(parent.id(), id_h, P, p_h, k_l, v); });
    else return given();
    auto s = hnl::polarisation(J, k_N, L);
    s.bst(p, m);
    return s;
}

bool MesonDecays::decay(std::vector<int>& ids, std::vector<double>& masses, std::vector<Pythia8::Vec4>& momenta, int line, Pythia8::Event const& event) {
    if (leave_to_pythia) { // chainDecay() has left the channel to Pythia, with the other channels switched off
        leave_to_pythia = false;
        return false;
    }
    if (is_heavy_neutral_lepton(std::abs(ids[0])) || std::find(mesons.begin(), mesons.end(), std::abs(ids[0])) == mesons.end()) return false;
    restore();
    int id = ids[0];
    auto entry = particle_data->particleDataEntryPtr(id);
    if (line == forced || (force_tau && std::abs(id) == pdg::tau)) for (int pos = 0; pos < entry->sizeChannels(); ++pos) if (!has_neutrino(entry->channel(pos))) {
        switched_off.emplace_back(entry, pos, entry->channel(pos).onMode());
        entry->channel(pos).onMode(0);
    }
    if (!entry->preparePick(id, masses[0])) return false;
    auto const& channel = entry->pickChannel();
    if (!has_neutrino(channel)) { // SM decay: Pythia picks again, without the HNL channels
        for (int pos = 0; pos < entry->sizeChannels(); ++pos) if (has_neutrino(entry->channel(pos))) {
            switched_off.emplace_back(entry, pos, entry->channel(pos).onMode());
            entry->channel(pos).onMode(0);
        }
        return false;
    }
    std::vector<int> products;
    for (int pos = 0; pos < channel.multiplicity(); ++pos) {
        int product = channel.product(pos);
        products.push_back(id < 0 && particle_data->hasAnti(product) ? -product : product);
    }
    if (std::abs(id) == pdg::tau) { // the products of a V of tau -> N V go to chainDecay()
        Products result;
        if (!tau_decay(products, masses[0], result)) {
            warn("MesonDecays: no decay of the tau into", products);
            return false;
        }
        auto s = polarisation(event, line); // of the tau from its production (zero without hnl_spin), then in its rest frame
        s.bstback(momenta[0], masses[0]);
        Pythia8::Vec4 p(0., 0., 0., masses[0]);
        auto spin_matrix_element = [&](Pythia8::Vec4 const& spin) {
            return tau_matrix_element(result.ids, p - lepton_number(id) * masses[0] * spin, result.momenta);
        };
        if (s.pAbs2() > 0. && !rotate_with_spin(*rndm, result.momenta, s, spin_matrix_element))
            warn("MesonDecays: no orientation accepted for tau ->", products);
        for (std::size_t pos = 0; pos < result.ids.size(); ++pos) {
            auto momentum = result.momenta[pos];
            momentum.bst(momenta[0], masses[0]);
            if (result.mothers[pos] == 0) {
                ids.push_back(result.ids[pos]);
                masses.push_back(result.masses[pos]);
                momenta.push_back(momentum);
            } else {
                vector_products.ids.push_back(result.ids[pos]);
                vector_products.mothers.push_back(result.mothers[pos]);
                vector_products.masses.push_back(result.masses[pos]);
                vector_products.momenta.push_back(momentum);
            }
        }
        return true;
    }
    int id_N = 0, id_l = 0, id_to = 0;
    for (auto product : products) {
        if (is_heavy_neutral_lepton(std::abs(product))) id_N = product;
        else if (is_lepton(std::abs(product))) id_l = product;
        else id_to = product;
    }
    double m_N = particle_data->m0(id_N);
    double m_l = particle_data->m0(id_l);
    Pythia8::Vec4 k_N, k_l, p_to;
    double m_to = 0.;
    if (products.size() == 2) {
        if (masses[0] < m_N + m_l) return false;
        std::tie(k_N, k_l) = rndm->phaseSpace2(masses[0], m_N, m_l);
    } else {
        bool success = false;
        for (int tries = 0; tries < 10 && !success; ++tries) {
            m_to = particle_data->mSel(id_to);
            success = three_body(id, id_to, masses[0], m_to, m_l, m_N, p_to, k_l, k_N);
        }
        if (!success) return false;
    }
    for (auto product : products) {
        auto momentum = product == id_N ? k_N : product == id_l ? k_l : p_to;
        momentum.bst(momenta[0], masses[0]);
        ids.push_back(product);
        masses.push_back(product == id_N ? m_N : product == id_l ? m_l : m_to);
        momenta.push_back(momentum);
    }
    return true;
}

double MesonDecays::matrix_element(int id_from, int id_to, Pythia8::Vec4 const& p, Pythia8::Vec4 const& p_to, Pythia8::Vec4 const& k_l, Pythia8::Vec4 const& k_N) {
    if (std::abs(id_to) == pdg::proton) return lambda_b_proton_matrix_element(p, p_to, k_l, k_N); // Lambda_b -> p l N
    if (is_excited_lambda_c(std::abs(id_to))) return lambda_c_star_matrix_element(id_to, p, p_to, k_l, k_N); // Lambda_b -> Lambda_c(2595, 2625) l N
    if (std::abs(id_from) == pdg::Lambda_b || std::abs(id_from) == pdg::Xi_b_minus || std::abs(id_from) == pdg::Xi_b_0)
        return lambda_b_matrix_element(p, p_to, k_l, k_N); // Lambda_b -> Lambda_c, Xi_b -> Xi_c l N
    if (std::abs(id_from) == pdg::Lambda_c) return lambda_c_matrix_element(p, p_to, k_l, k_N); // Lambda_c -> Lambda l N
    if (is_excited_charm(id_to)) return excited_charm_matrix_element(id_to, p, p_to, k_l, k_N); // B -> D** l N
    auto P = p + p_to;
    auto q = p - p_to;
    auto form_factors = three_body_width.form_factors(id_from, id_to, q.m2Calc());
    if (!is_vector_meson(std::abs(id_to))) { // eq. 22 of 1805.08567
        double f_minus = (form_factors[1] - form_factors[0]) * (p.m2Calc() - p_to.m2Calc()) / q.m2Calc();
        auto h = form_factors[0] * P + f_minus * q;
        return 2. * (k_l * h) * (k_N * h) - (h * h) * (k_l * k_N);
    }
    // eqs. 23 and 24 of 1805.08567, summed over three real polarisation vectors. The sign of the epsilon term is fixed by
    // V-A: for m_N -> 0 the lepton is harder than the neutrino, as in b -> c l nu where |M|^2 ~ (p_b p_nu)(p_c p_l)
    double result = 0.;
    for (auto e : {Pythia8::Vec4(1., 0., 0., 0.), Pythia8::Vec4(0., 1., 0., 0.), Pythia8::Vec4(0., 0., 1., 0.)}) {
        e.bst(p_to, p_to.mCalc());
        auto a = - form_factors[1] * e - form_factors[2] * (e * p) * P - form_factors[3] * (e * p) * q; // axial current, real
        auto b = form_factors[0] * epsilon(e, P, q); // vector current, imaginary
        result += 2. * ((k_l * a) * (k_N * a) + (k_l * b) * (k_N * b)) - (a * a + b * b) * (k_l * k_N) + 2. * epsilon(a, b, k_l, k_N);
    }
    return result;
}

double MesonDecays::weight(int id_from, int id_to, double m_from, double m_to, double m_l, double m_N, double q2, double cos_theta, double phi, Pythia8::Vec4& p_to, Pythia8::Vec4& k_l, Pythia8::Vec4& k_N) {
    double lambda_q = kallen(sqr(m_from), q2, sqr(m_to));
    double lambda_l = kallen(q2, sqr(m_l), sqr(m_N));
    if (lambda_q <= 0. || lambda_l <= 0.) return 0.;
    double p_l = std::sqrt(lambda_l / q2) / 2.; // in the l N frame
    double p_q = std::sqrt(lambda_q) / 2. / m_from; // in the meson frame
    double sin_theta = std::sqrt(1. - sqr(cos_theta));
    k_l = Pythia8::Vec4(p_l * sin_theta * std::cos(phi), p_l * sin_theta * std::sin(phi), p_l * cos_theta, std::sqrt(sqr(p_l) + sqr(m_l)));
    k_N = Pythia8::Vec4(-k_l.px(), -k_l.py(), -k_l.pz(), std::sqrt(sqr(p_l) + sqr(m_N)));
    double beta = p_q / std::sqrt(sqr(p_q) + q2);
    k_l.bst(0., 0., beta);
    k_N.bst(0., 0., beta);
    p_to = Pythia8::Vec4(0., 0., -p_q, std::sqrt(sqr(p_q) + sqr(m_to)));
    // flat in (m_lN^2, m_hl^2) is flat in (q2, cos_theta) times sqrt(lambda_q lambda_l) / q2
    return matrix_element(id_from, id_to, Pythia8::Vec4(0., 0., 0., m_from), p_to, k_l, k_N) * std::sqrt(lambda_q * lambda_l) / q2;
}

bool MesonDecays::three_body(int id_from, int id_to, double m_from, double m_to, double m_l, double m_N, Pythia8::Vec4& p_to, Pythia8::Vec4& k_l, Pythia8::Vec4& k_N) {
    double q2_min = sqr(m_l + m_N);
    double q2_max = sqr(m_from - m_to);
    if (q2_min >= q2_max) return false;
    auto random_weight = [&]() {
        return weight(id_from, id_to, m_from, m_to, m_l, m_N, q2_min + (q2_max - q2_min) * rndm->flat(), 2. * rndm->flat() - 1., 2. * M_PI * rndm->flat(), p_to, k_l, k_N);
    };
    auto key = std::make_tuple(std::abs(id_from), std::abs(id_to), int(1e2 * m_to), int(1e4 * m_l), int(1e4 * m_N)); // m_to varies for rho, K*
    if (!max_weight.count(key)) {
        double max = 0.;
        for (int point = 0; point < 10000; ++point) max = std::max(max, random_weight());
        max_weight[key] = 1.5 * max;
    }
    auto& max = max_weight[key];
    for (int tries = 0; tries < 100000; ++tries) {
        double now = random_weight();
        if (now > max) {
            warn("MesonDecays: weight", now, "above maximum", max, "for", id_from, id_to);
            max = 1.2 * now;
        }
        if (now < max * rndm->flat()) continue;
        double theta = std::acos(2. * rndm->flat() - 1.);
        double phi = 2. * M_PI * rndm->flat();
        for (auto* momentum : {&p_to, &k_l, &k_N}) momentum->rot(theta, phi);
        return true;
    }
    return false;
}

bool MesonDecays::tau_decay(std::vector<int> const& products, double m_tau, Products& result) {
    result = Products();
    result.ids = products;
    result.mothers.assign(products.size(), 0);
    if (products.size() == 2 && (is_rho(std::abs(products[1])) || is_K_star(std::abs(products[1])))) { // N V, V -> P_1 P_2
        if (!neutrino_decays.vector_meson(m_tau, result)) return false;
        if (result.ids.size() == 2) vector_other_decay(result);
        return true;
    }
    if (products.size() == 2) { // N h, isotropic
        double m_N = particle_data->m0(products[0]);
        for (int tries = 0; tries < 10; ++tries) {
            double m_h = particle_data->mSel(products[1]);
            if (m_tau <= m_N + m_h) continue;
            auto [k_N, k_h] = rndm->phaseSpace2(m_tau, m_N, m_h);
            result.masses = {m_N, m_h};
            result.momenta = {k_N, k_h};
            return true;
        }
        return false;
    }
    // a and b come from the W, c recoils; |M|^2 = 64 (p.k_c)(k_a.k_b); uniform in m_ab^2 and in the a b rest frame angles
    double m_a = particle_data->m0(products[0]), m_b = particle_data->m0(products[1]), m_c = particle_data->m0(products[2]);
    if (m_tau <= m_a + m_b + m_c) return false;
    double low = sqr(m_a + m_b), high = sqr(m_tau - m_c);
    Pythia8::Vec4 p(0., 0., 0., m_tau), k_a, k_b, k_c;
    auto random_weight = [&]() {
        double m_ab2 = low + (high - low) * rndm->flat();
        double m_ab = std::sqrt(m_ab2);
        double p_c = std::sqrt(std::max(0., kallen(sqr(m_tau), m_ab2, sqr(m_c)))) / (2. * m_tau);
        double p_a = std::sqrt(std::max(0., kallen(m_ab2, sqr(m_a), sqr(m_b)))) / (2. * m_ab);
        double cos_theta = 2. * rndm->flat() - 1.;
        double sin_theta = std::sqrt(1. - sqr(cos_theta));
        double phi = 2. * M_PI * rndm->flat();
        k_c = Pythia8::Vec4(0., 0., p_c, std::sqrt(sqr(p_c) + sqr(m_c)));
        k_a = Pythia8::Vec4(p_a * sin_theta * std::cos(phi), p_a * sin_theta * std::sin(phi), p_a * cos_theta, std::sqrt(sqr(p_a) + sqr(m_a)));
        k_b = Pythia8::Vec4(-k_a.px(), -k_a.py(), -k_a.pz(), std::sqrt(sqr(p_a) + sqr(m_b)));
        Pythia8::Vec4 ab(0., 0., -p_c, std::sqrt(sqr(p_c) + m_ab2));
        k_a.bst(ab);
        k_b.bst(ab);
        return tau_leptonic_matrix_element(p, k_a, k_b, k_c) * p_c * p_a / m_ab;
    };
    auto key = std::make_tuple(int(pdg::tau), std::abs(products[0]), std::abs(products[2]), int(1e4 * m_b), int(1e4 * (m_a + m_c)));
    if (!max_weight.count(key)) {
        double max = 0.;
        for (int point = 0; point < 10000; ++point) max = std::max(max, random_weight());
        max_weight[key] = 1.5 * max;
    }
    auto& max = max_weight[key];
    for (int tries = 0; tries < 100000; ++tries) {
        double now = random_weight();
        if (now > max) {
            warn("MesonDecays: weight", now, "above maximum", max, "for tau ->", products);
            max = 1.2 * now;
        }
        if (now < max * rndm->flat()) continue;
        double theta = std::acos(2. * rndm->flat() - 1.);
        double phi = 2. * M_PI * rndm->flat();
        for (auto* momentum : {&k_a, &k_b, &k_c}) momentum->rot(theta, phi);
        result.masses = {m_a, m_b, m_c};
        result.momenta = {k_a, k_b, k_c};
        return true;
    }
    return false;
}

// The rho or K* of tau -> N V that NeutrinoDecays::vector_meson() has left undecayed with the mass of the current, because
// it picked another than a two-pseudoscalar decay (rho+ -> pi+ gamma 4.5e-4, K*+ -> K+ gamma 1e-3): picked again among
// those as Pythia would, two-body isotropic in the V frame (no correlation with the tau); a V that may not decay, or a
// decay of more bodies or that does not fit, is left to Pythia.
void MesonDecays::vector_other_decay(Products& products) {
    int id = products.ids[1];
    double m = products.masses[1];
    auto entry = particle_data->particleDataEntryPtr(id);
    if (!entry->canDecay() || !entry->mayDecay() || !entry->preparePick(id)) return;
    std::vector<int> others;
    double sum = 0.;
    for (int pos = 0; pos < entry->sizeChannels(); ++pos) {
        auto const& channel = entry->channel(pos);
        bool pair = channel.multiplicity() == 2 && particle_data->spinType(channel.product(0)) == 1 && particle_data->spinType(channel.product(1)) == 1;
        if (pair || channel.currentBR() <= 0.) continue;
        others.push_back(pos);
        sum += channel.currentBR();
    }
    if (others.empty()) return;
    double left = sum * rndm->flat();
    int picked = others.back();
    for (int pos : others) {
        left -= entry->channel(pos).currentBR();
        if (left <= 0.) {
            picked = pos;
            break;
        }
    }
    auto const& channel = entry->channel(picked);
    if (channel.multiplicity() != 2) return;
    std::array<int, 2> ids{};
    std::array<double, 2> masses{};
    for (int pos = 0; pos < 2; ++pos) {
        ids[pos] = id < 0 && particle_data->hasAnti(channel.product(pos)) ? -channel.product(pos) : channel.product(pos);
        masses[pos] = particle_data->mSel(ids[pos]);
    }
    if (masses[0] + masses[1] >= m) return;
    auto [k_1, k_2] = rndm->phaseSpace2(m, masses[0], masses[1]);
    for (auto* k : {&k_1, &k_2}) k->bst(products.momenta[1], m);
    products.ids.insert(products.ids.end(), ids.begin(), ids.end());
    products.mothers.insert(products.mothers.end(), {2, 2});
    products.masses.insert(products.masses.end(), masses.begin(), masses.end());
    products.momenta.insert(products.momenta.end(), {k_1, k_2});
}

}
