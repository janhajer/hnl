#include <algorithm>
#include <cmath>
#include <numeric>
#include <optional>
#include <set>

#include "Pythia8/Basics.h"

#include "MultiHadrons.hh"
#include "NeutrinoDecays.hh"
#include "id.hh"
#include "util/io.hh"
#include "util/math.hh"

namespace hnl {

namespace {

// momentum of the products of m -> m_a m_b at rest
double momentum(double m, double m_a, double m_b) {
    return std::sqrt(std::max(0., kallen(sqr(m), sqr(m_a), sqr(m_b)))) / (2. * m);
}

// p-wave Breit-Wigner of V -> P_1 P_2 with the running width, one at s = 0 (HelicityMatrixElement::pBreitWigner)
std::complex<double> breit_wigner(double s, double m, double width, double m_1, double m_2) {
    double running = width * sqr(m) / std::sqrt(s) * cube(momentum(std::sqrt(s), m_1, m_2) / momentum(m, m_1, m_2));
    return sqr(m) / std::complex<double>(sqr(m) - s, - running);
}

}

double lepton_tensor(Pythia8::Vec4 const& h, Pythia8::Vec4 const& k_a, Pythia8::Vec4 const& k_b) {
    return 2. * (k_a * h) * (k_b * h) - (h * h) * (k_a * k_b);
}

double vector_lepton_tensor(Pythia8::Vec4 const& p, Pythia8::Vec4 const& k_a, Pythia8::Vec4 const& k_b) {
    double result = 0.;
    for (auto e : {Pythia8::Vec4(1., 0., 0., 0.), Pythia8::Vec4(0., 1., 0., 0.), Pythia8::Vec4(0., 0., 1., 0.)}) {
        e.bst(p, p.mCalc()); // sum_e e^mu e^nu = -g^mu nu + p^mu p^nu / m^2
        result += lepton_tensor(e, k_a, k_b);
    }
    return result;
}

Pythia8::Vec4 gradient(std::function<double(Pythia8::Vec4 const&)> const& f) {
    return Pythia8::Vec4(-f(Pythia8::Vec4(1., 0., 0., 0.)), -f(Pythia8::Vec4(0., 1., 0., 0.)), -f(Pythia8::Vec4(0., 0., 1., 0.)), f(Pythia8::Vec4(0., 0., 0., 1.)));
}

Pythia8::Vec4 polarisation(Pythia8::Vec4 const& J, Pythia8::Vec4 const& k_N, int L) {
    double J_k = J * k_N;
    if (J_k <= 0.) return Pythia8::Vec4();
    double m_N = k_N.mCalc();
    auto s = double(L) * (m_N / J_k * J - k_N / m_N);
    double length2 = - s.m2Calc(); // at most one, up to rounding
    if (length2 > 1.) s /= std::sqrt(length2);
    return s;
}

bool rotate_with_spin(Pythia8::Rndm& rndm, std::vector<Pythia8::Vec4>& momenta, Pythia8::Vec4 const& s, std::function<double(Pythia8::Vec4 const&)> const& matrix_element) {
    auto generated = momenta;
    for (int tries = 0; tries < 1000; ++tries) {
        double psi = 2. * M_PI * rndm.flat(), theta = std::acos(2. * rndm.flat() - 1.), phi = 2. * M_PI * rndm.flat();
        for (std::size_t pos = 0; pos < generated.size(); ++pos) { // uniform in SO(3): about z, then z -> (theta, phi)
            momenta[pos] = generated[pos];
            momenta[pos].rot(0., psi);
            momenta[pos].rot(theta, phi);
        }
        double plus = matrix_element(s), minus = matrix_element(-1. * s);
        if (plus + minus <= 0. || plus > (plus + minus) * rndm.flat()) return true;
    }
    return false;
}

std::complex<double> vector_form_factor(Pythia8::ParticleData& particle_data, int id, double s, double m_1, double m_2) {
    std::vector<std::tuple<double, double, std::complex<double>>> excitations; // mass, width, weight relative to the V
    if (is_rho(std::abs(id))) excitations = {{1.408, 0.502, -0.167}, {1.700, 0.235, 0.050}}; // HMETau2TwoMesonsViaVector
    if (is_K_star(std::abs(id))) excitations = {{1.414, 0.232, std::polar(0.075, 1.4399)}}; // HMETau2TwoMesonsViaVectorScalar
    // the rho(770) and K*(892) of the fits that give the weights of the excitations, as in Pythia's currents (Kuhn-Santamaria;
    // Belle, arXiv:0706.2231), instead of the particle data
    double m = particle_data.m0(id), width = particle_data.mWidth(id);
    if (is_rho(std::abs(id))) std::tie(m, width) = std::make_pair(0.7746, 0.1490);
    if (is_K_star(std::abs(id))) std::tie(m, width) = std::make_pair(0.89547, 0.04619);
    std::complex<double> sum = breit_wigner(s, m, width, m_1, m_2), norm = 1.;
    for (auto [m_i, width_i, weight] : excitations) {
        sum += weight * breit_wigner(s, m_i, width_i, m_1, m_2);
        norm += weight;
    }
    return sum / norm;
}

double vector_spectral_function(Pythia8::ParticleData& particle_data, int id, double s, double m_1, double m_2) {
    return std::norm(vector_form_factor(particle_data, id, s, m_1, m_2)) * cube(momentum(std::sqrt(s), m_1, m_2)) / std::sqrt(s);
}

std::vector<VectorPair> vector_pairs(Pythia8::ParticleData& particle_data, int id) {
    std::vector<VectorPair> result;
    auto const& entry = *particle_data.particleDataEntryPtr(id);
    for (int pos = 0; pos < entry.sizeChannels(); ++pos) {
        auto const& channel = entry.channel(pos);
        if (channel.multiplicity() != 2 || particle_data.spinType(channel.product(0)) != 1 || particle_data.spinType(channel.product(1)) != 1) continue;
        result.push_back({pos, particle_data.m0(channel.product(0)), particle_data.m0(channel.product(1)), channel.bRatio()});
    }
    return result;
}

Pythia8::Vec4 transverse_current(Pythia8::Vec4 const& p_1, Pythia8::Vec4 const& p_2) {
    auto q = p_1 + p_2;
    return p_1 - p_2 - (p_1.m2Calc() - p_2.m2Calc()) / q.m2Calc() * q;
}

double epsilon(Pythia8::Vec4 const& a, Pythia8::Vec4 const& b, Pythia8::Vec4 const& c, Pythia8::Vec4 const& d) {
    double m[4][4] = {{a.e(), a.px(), a.py(), a.pz()}, {b.e(), b.px(), b.py(), b.pz()}, {c.e(), c.px(), c.py(), c.pz()}, {d.e(), d.px(), d.py(), d.pz()}};
    double det = 0.;
    for (int i = 0; i < 4; ++i) for (int j = 0; j < 4; ++j) if (j != i) for (int k = 0; k < 4; ++k) if (k != i && k != j) {
        int l = 6 - i - j - k;
        int sign = ((i < j) + (i < k) + (i < l) + (j < k) + (j < l) + (k < l)) % 2 == 0 ? 1 : -1; // parity of the permutation
        det += sign * m[0][i] * m[1][j] * m[2][k] * m[3][l];
    }
    return det;
}

Pythia8::Vec4 epsilon(Pythia8::Vec4 const& b, Pythia8::Vec4 const& c, Pythia8::Vec4 const& d) {
    double e = epsilon(Pythia8::Vec4(0., 0., 0., 1.), b, c, d);
    double x = epsilon(Pythia8::Vec4(1., 0., 0., 0.), b, c, d);
    double y = epsilon(Pythia8::Vec4(0., 1., 0., 0.), b, c, d);
    double z = epsilon(Pythia8::Vec4(0., 0., 1., 0.), b, c, d);
    return Pythia8::Vec4(-x, -y, -z, e);
}

bool is_spin_one(Pythia8::ParticleData& particle_data, int id) {
    return std::abs(id) != 22 && particle_data.spinType(id) == 3;
}

VectorDecay vector_decay(Pythia8::ParticleData& particle_data, std::vector<int> const& products) {
    auto scalar = [&](int id) { return particle_data.spinType(id) == 1; };
    if (products.size() == 3 && scalar(products[0]) && scalar(products[1]) && scalar(products[2])) return VectorDecay::three_pseudoscalars;
    if (products.size() != 2) return VectorDecay::unknown;
    int a = products[0], b = products[1];
    if (scalar(a) && scalar(b)) return VectorDecay::two_pseudoscalars;
    if ((a == pdg::photon && scalar(b)) || (b == pdg::photon && scalar(a))) return VectorDecay::pseudoscalar_photon;
    if (a == -b && is_lepton(std::abs(a)) && !is_light_neutrino(std::abs(a))) return VectorDecay::leptons;
    if ((is_spin_one(particle_data, a) && scalar(b)) || (is_spin_one(particle_data, b) && scalar(a))) return VectorDecay::vector_pseudoscalar;
    return VectorDecay::unknown;
}

namespace {

// the three unit polarisation vectors of a particle of momentum p and mass m
std::vector<Pythia8::Vec4> polarisations(Pythia8::Vec4 const& p, double m) {
    std::vector<Pythia8::Vec4> result;
    for (auto e : {Pythia8::Vec4(1., 0., 0., 0.), Pythia8::Vec4(0., 1., 0., 0.), Pythia8::Vec4(0., 0., 1., 0.)}) {
        e.bst(p, m);
        result.push_back(e);
    }
    return result;
}

// two unit vectors orthogonal to the unit three-vector n and to each other
std::pair<Pythia8::Vec4, Pythia8::Vec4> transverse_plane(Pythia8::Vec4 const& n) {
    auto axis = std::abs(n.px()) < 0.6 ? Pythia8::Vec4(1., 0., 0., 0.) : Pythia8::Vec4(0., 1., 0., 0.);
    auto e_1 = Pythia8::cross3(n, axis);
    e_1 /= e_1.pAbs();
    return {e_1, Pythia8::cross3(n, e_1)};
}

}

std::vector<Pythia8::Vec4> currents(Pythia8::ParticleData& particle_data, Products const& products, int node) {
    auto const& p = products.momenta[node];
    double m = products.masses[node];
    std::vector<int> children, ids;
    for (std::size_t pos = 0; pos < products.ids.size(); ++pos) if (pos < products.mothers.size() && products.mothers[pos] == node + 1) {
        children.push_back(pos);
        ids.push_back(products.ids[pos]);
    }
    if (children.empty()) return polarisations(p, m);
    auto at_rest = [&](int child) {
        auto k = products.momenta[child];
        k.bstback(p, m);
        return k;
    };
    auto boosted = [&](Pythia8::Vec4 v) {
        v.bst(p, m);
        return v;
    };
    switch (vector_decay(particle_data, ids)) {
        case VectorDecay::two_pseudoscalars : return {transverse_current(products.momenta[children[0]], products.momenta[children[1]])};
        case VectorDecay::pseudoscalar_photon : { // [eps(V) p_V k eps(gamma)]: m_V |k| times the polarisations transverse to the photon
            int photon = ids[0] == pdg::photon ? children[0] : children[1];
            auto k = at_rest(photon);
            auto [e_1, e_2] = transverse_plane(k / k.pAbs());
            return {boosted(m * k.pAbs() * e_1), boosted(m * k.pAbs() * e_2)};
        }
        case VectorDecay::leptons : { // [ubar gamma^mu v] summed over the spins: E^2 (delta - n n) + m_l^2 n n in the V frame
            auto k = at_rest(children[0]);
            auto n = k / k.pAbs();
            n.e(0.);
            auto [e_1, e_2] = transverse_plane(n);
            return {boosted(k.e() * e_1), boosted(k.e() * e_2), boosted(products.masses[children[0]] * n)};
        }
        case VectorDecay::three_pseudoscalars : // eps(e, p_1, p_2, p_3)
            return {epsilon(products.momenta[children[0]], products.momenta[children[1]], products.momenta[children[2]])};
        case VectorDecay::vector_pseudoscalar : {
            int vector = is_spin_one(particle_data, ids[0]) ? children[0] : children[1];
            std::vector<Pythia8::Vec4> result;
            bool axial = (std::abs(products.ids[node]) / 10000) % 10 == 2; // a_1: S wave, e(a_1) e(V)
            for (auto const& J : currents(particle_data, products, vector)) {
                if (axial) result.push_back(J - (J * p) / (m * m) * p);
                else result.push_back(epsilon(p, products.momenta[vector], J)); // V -> V' P: eps(e, p_V, p_V', e')
            }
            return result;
        }
        default : return polarisations(p, m);
    }
}

NeutrinoChannel neutrino_channel(Pythia8::DecayChannel const& channel) {
    int size = channel.multiplicity(), leptons = 0, neutrinos = 0;
    for (int pos = 0; pos < size; ++pos) {
        int id = std::abs(channel.product(pos));
        if (is_quark(id)) return channel.meMode() == 94 ? NeutrinoChannel::charged_quarks : NeutrinoChannel::neutral_quarks;
        if (is_lepton(id)) ++leptons;
        if (is_light_neutrino(id)) ++neutrinos;
    }
    if (size == 2 && leptons == 1 && !is_lepton(std::abs(channel.product(1)))) { // l or nu, then the meson
        bool vector = std::abs(channel.product(1)) % 10 == 3; // 2 J + 1 = 3, also a_1
        if (neutrinos == 1) return vector ? NeutrinoChannel::neutrino_vector : NeutrinoChannel::neutrino_pseudoscalar;
        return vector ? NeutrinoChannel::lepton_vector : NeutrinoChannel::lepton_pseudoscalar;
    }
    if (size == 3 && leptons == 3) {
        if (channel.meMode() == 94) return NeutrinoChannel::leptons;
        if (neutrinos == 3) return NeutrinoChannel::neutrinos;
        if (neutrinos == 1) return NeutrinoChannel::neutrino_leptons;
    }
    return NeutrinoChannel::unknown;
}

namespace {

// the lightest meson of a quark and an antiquark flavour, as StringFlav::combineToLightest() (pi0 for u ubar and d dbar,
// eta for s sbar); its mass, the same for the antiparticle
double lightest_meson_mass(Pythia8::ParticleData& particle_data, int quark, int antiquark) {
    int high = std::max(std::abs(quark), std::abs(antiquark)), low = std::min(std::abs(quark), std::abs(antiquark));
    return particle_data.m0(high != low ? 100 * high + 10 * low + 1 : high < 3 ? pdg::pi_0 : high == 3 ? pdg::eta : 110 * high + 1);
}

}

double remainder_threshold(int quark, int antiquark) {
    using namespace pdg;
    int q = std::abs(quark), q_bar = std::abs(antiquark);
    if (q == q_bar) return q == strange ? 1.2 : q == charm ? 3.74 : q == bottom ? 10.56 : 1.; // neutral current
    int up_type = is_up_type(q) ? q : q_bar, down_type = is_up_type(q) ? q_bar : q;
    if (up_type == charm) return down_type == down ? 2.01 : down_type == strange ? 2.36 : 6.42;
    return down_type == bottom ? 5.42 : 1.;
}

double two_hadron_threshold(Pythia8::ParticleData& particle_data, int quark, int antiquark) {
    double result = lightest_meson_mass(particle_data, quark, antiquark) + particle_data.m0(pdg::pi_0);
    for (int light : {pdg::down, pdg::up, pdg::strange}) result = std::min(result, lightest_meson_mass(particle_data, quark, light) + lightest_meson_mass(particle_data, light, antiquark));
    return result;
}

double quark_pair_threshold(Pythia8::ParticleData& particle_data, int quark, int antiquark) {
    double result = two_hadron_threshold(particle_data, quark, antiquark);
    bool heavy = std::max(std::abs(quark), std::abs(antiquark)) >= pdg::charm;
    return heavy ? std::max(result, remainder_threshold(quark, antiquark)) : result;
}

std::optional<Current> multi_hadron_current(std::vector<int> const& ids) {
    if (ids.size() != 3) return {};
    if (is_up_down(ids)) return Current::charged;
    int quark = std::abs(ids[1]);
    if (!is_light_neutrino(std::abs(ids[0])) || ids[1] != -ids[2] || quark > pdg::strange) return {};
    return quark == pdg::strange ? Current::strange : Current::light;
}

bool is_up_down(std::vector<int> const& ids) {
    if (ids.size() != 3) return false;
    int a = std::abs(ids[0]), b = std::abs(ids[1]);
    return std::min(a, b) == pdg::down && std::max(a, b) == pdg::up;
}

NeutrinoDecays::NeutrinoDecays(Pythia8::ParticleData* particle_data_, Pythia8::Rndm* rndm_, Pythia8::CoupSM* coup_sm_, Pythia8::HadronWidths* hadron_widths_) : particle_data(particle_data_), rndm(rndm_), coup_sm(coup_sm_), hadron_widths(hadron_widths_) {}

bool NeutrinoDecays::handles(NeutrinoChannel channel) const {
    switch (channel) {
        case NeutrinoChannel::lepton_pseudoscalar : case NeutrinoChannel::neutrino_pseudoscalar : case NeutrinoChannel::lepton_vector :
        case NeutrinoChannel::neutrino_vector : case NeutrinoChannel::leptons : case NeutrinoChannel::neutrino_leptons :
        case NeutrinoChannel::neutrinos : case NeutrinoChannel::charged_quarks : case NeutrinoChannel::neutral_quarks : return true;
        default : return false;
    }
}

bool NeutrinoDecays::decay(int id, Pythia8::DecayChannel const& channel, double m_N, Pythia8::Vec4 const& s, Products& products) {
    auto kind = neutrino_channel(channel);
    if (!handles(kind)) return false;
    products = Products();
    for (int pos = 0; pos < channel.multiplicity(); ++pos) {
        int product = channel.product(pos);
        products.ids.push_back(id < 0 && particle_data->hasAnti(product) ? -product : product); // as Pythia, for an HNL with antiparticle
        products.mothers.push_back(0);
    }
    if (!generate(kind, m_N, products)) return false;
    if (s.pAbs2() <= 0.) return true; // unpolarised
    Pythia8::Vec4 k_N(0., 0., 0., m_N);
    if (!rotate_with_spin(*rndm, products.momenta, s, [&](Pythia8::Vec4 const& spin) { return matrix_element(kind, products, k_N, spin); }))
        warn("NeutrinoDecays: no orientation accepted for", products.ids);
    return true;
}

double NeutrinoDecays::matrix_element(NeutrinoChannel channel, Products const& products, Pythia8::Vec4 const& k_N, Pythia8::Vec4 const& s) const {
    int L = 0; // +1: the HNL decays like a neutrino (N -> l- X+, nu X), -1 like an antineutrino
    for (std::size_t pos = 0; pos < products.ids.size(); ++pos) if (pos >= products.mothers.size() || products.mothers[pos] == 0) L += lepton_number(products.ids[pos]);
    auto k = k_N - double(L) * k_N.mCalc() * s;
    auto const& momenta = products.momenta;
    switch (channel) {
        case NeutrinoChannel::lepton_pseudoscalar : case NeutrinoChannel::neutrino_pseudoscalar : // [ubar_l p_P (1 - gamma_5) u_N]
            return lepton_tensor(momenta[1], momenta[0], k);
        case NeutrinoChannel::lepton_vector : case NeutrinoChannel::neutrino_vector :
            if (pseudoscalars(products) && (is_rho(std::abs(products.ids[1])) || is_K_star(std::abs(products.ids[1])))) // [ubar_l h (1 - gamma_5) u_N] F(s)
                return std::norm(vector_form_factor(*particle_data, products.ids[1], momenta[1].m2Calc(), products.masses[2], products.masses[3]))
                    * lepton_tensor(transverse_current(momenta[2], momenta[3]), momenta[0], k);
            { // [ubar_l J (1 - gamma_5) u_N] with the currents of the V and its products, if any
                double result = 0.;
                for (auto const& J : currents(*particle_data, products, 1)) result += lepton_tensor(J, momenta[0], k);
                return result;
            }
        case NeutrinoChannel::leptons : case NeutrinoChannel::charged_quarks : // l'+ nu_l' l- or Dbar U l-: [ubar_l gamma^mu P_L u_N][ubar_nu gamma_mu P_L v_l'], as muon decay
            return (k * momenta[0]) * (momenta[1] * momenta[2]);
        case NeutrinoChannel::neutrino_leptons : case NeutrinoChannel::neutrinos : case NeutrinoChannel::neutral_quarks : { // nu f fbar: [ubar_nu gamma^mu P_L u_N][ubar_f gamma_mu (C_L P_L + C_R P_R) v_f]
            auto [left, right] = chiral_couplings(channel, products.ids);
            return sqr(left) * (k * momenta[2]) * (momenta[0] * momenta[1]) + sqr(right) * (k * momenta[1]) * (momenta[0] * momenta[2])
                + left * right * sqr(products.masses[1]) * (k * momenta[0]);
        }
        default : warn("NeutrinoDecays: no matrix element for", products.ids);
    }
    return 0.;
}

bool NeutrinoDecays::generate(NeutrinoChannel channel, double m_N, Products& products) {
    switch (channel) {
        case NeutrinoChannel::lepton_pseudoscalar : case NeutrinoChannel::neutrino_pseudoscalar : return two_body(m_N, products);
        case NeutrinoChannel::lepton_vector : case NeutrinoChannel::neutrino_vector : return vector_meson(m_N, products);
        case NeutrinoChannel::leptons : case NeutrinoChannel::neutrino_leptons : case NeutrinoChannel::neutrinos :
        case NeutrinoChannel::charged_quarks : case NeutrinoChannel::neutral_quarks : return three_body(channel, m_N, products);
        default : return false;
    }
}

bool NeutrinoDecays::two_body(double m_N, Products& products) {
    for (int tries = 0; tries < 10; ++tries) {
        double m_1 = particle_data->mSel(products.ids[0]), m_2 = particle_data->mSel(products.ids[1]);
        if (m_N <= m_1 + m_2) continue;
        auto [k_1, k_2] = rndm->phaseSpace2(m_N, m_1, m_2);
        products.masses = {m_1, m_2};
        products.momenta = {k_1, k_2};
        return true;
    }
    return false;
}

// The rho and K* get their mass from the vector current, as in the width of NeutrinoResonance: the s density summed over
// the two-pseudoscalar decays of the V. They pick their channel as Pythia does (onMode; for K* Pythia's HadronWidths makes
// the branching ratios depend on the mass, here they are those of the table) and decay here into two pseudoscalars through
// the current, the pair at that s with its share of the density, so that only pairs above their threshold appear.
// Otherwise (radiative and leptonic decays, 3 or 4 bodies) and for a V that may not decay, the V stays undecayed with
// that mass; decay_vector() decays it later into the channels other than two pseudoscalars, with the correlation to the
// HNL and its spin.
bool NeutrinoDecays::vector_meson(double m_N, Products& products) {
    int id = products.ids[1];
    if (!(is_rho(std::abs(id)) || is_K_star(std::abs(id)))) return two_body(m_N, products);
    auto entry = particle_data->particleDataEntryPtr(id);
    auto pairs = vector_pairs(*particle_data, id);
    double m_l = particle_data->mSel(products.ids[0]), s = 0.;
    std::size_t pair = 0;
    if (entry->canDecay() && entry->mayDecay() && entry->preparePick(id)) {
        auto const& channel = entry->pickChannel();
        if (std::any_of(pairs.begin(), pairs.end(), [&](VectorPair const& each) { return &entry->channel(each.channel) == &channel; })) {
            auto open = pairs;
            for (auto& each : open) each.ratio = entry->channel(each.channel).currentBR(); // onMode
            if (vector_mass(id, m_N, m_l, open, s, pair)) {
                add_products(entry->channel(open[pair].channel), id, products);
                vector_current(m_N, s, products);
                return true;
            }
        } // the other channels: undecayed, decay_vector()
    }
    if (s == 0. && !vector_mass(id, m_N, m_l, pairs, s, pair)) return false;
    auto [k_l, q] = rndm->phaseSpace2(m_N, m_l, std::sqrt(s)); // the V undecayed
    products.masses = {m_l, std::sqrt(s)};
    products.momenta = {k_l, q};
    return true;
}

void NeutrinoDecays::add_products(Pythia8::DecayChannel const& channel, int id, Products& products) const {
    for (int pos = 0; pos < channel.multiplicity(); ++pos) {
        int product = channel.product(pos);
        products.ids.push_back(id < 0 && particle_data->hasAnti(product) ? -product : product);
        products.mothers.push_back(2);
    }
}

bool NeutrinoDecays::pseudoscalars(Products const& products) const {
    return products.ids.size() == 4 && particle_data->spinType(products.ids[2]) == 1 && particle_data->spinType(products.ids[3]) == 1;
}

// |M|^2 = |F(s)|^2 T(h, k_l, k_N) with T = lepton_tensor(), s = q^2, q = p_1 + p_2. Over the directions of P_1 in the V frame
// h^mu h^nu averages to 4/3 p*^2 (q^mu q^nu / s - g^mu nu), so T to 4/3 p*^2 (k_l k_N + 2 (k_l q)(k_N q) / s), and with the
// phase space ds p_l / m_N p* / sqrt(s) the density of s is
//     sum_i w_i |F_i(s)|^2 p_i*^3 / sqrt(s) p_l (k_l k_N + 2 (k_l q)(k_N q) / s)
// over the pairs i of the V with weights w_i (their branching ratios), from the lowest threshold to m_N - m_l, as the pi pi
// spectrum of tau decays that gives g_rho (not cut at mMin and mMax of the V) and as the width of NeutrinoResonance; sampled
// with a Breit-Wigner and rejection. The pair at that s is picked with probability w_i |F_i|^2 p_i*^3 / sum.
bool NeutrinoDecays::vector_mass(int id, double m_N, double m_l, std::vector<VectorPair> const& pairs, double& m2, std::size_t& pair) {
    double m_V = particle_data->m0(id), width = particle_data->mWidth(id), low = sqr(m_N), high = sqr(m_N - m_l);
    for (auto const& each : pairs) if (each.ratio > 0.) low = std::min(low, sqr(each.m_1 + each.m_2));
    if (pairs.empty() || m_N <= m_l || low >= high) return false;
    auto u_low = std::atan((low - sqr(m_V)) / (m_V * width)), u_high = std::atan((high - sqr(m_V)) / (m_V * width));
    auto s_of = [&](double u) { return sqr(m_V) + m_V * width * std::tan(u); };
    std::vector<double> rho(pairs.size());
    auto weight = [&](double s) { // density of s over the Breit-Wigner of the sampling
        double k_l_k_N = (sqr(m_N) + sqr(m_l) - s) / 2., k_l_q = (sqr(m_N) - sqr(m_l) - s) / 2., k_N_q = (sqr(m_N) - sqr(m_l) + s) / 2.;
        double sum = 0.;
        for (std::size_t i = 0; i < pairs.size(); ++i)
            sum += rho[i] = pairs[i].ratio * vector_spectral_function(*particle_data, id, s, pairs[i].m_1, pairs[i].m_2);
        return sum * momentum(m_N, m_l, std::sqrt(s)) * (k_l_k_N + 2. * k_l_q * k_N_q / s) * (sqr(s - sqr(m_V)) + sqr(m_V * width));
    };
    auto key = std::make_tuple(std::abs(id), int(1e6 * pairs.front().ratio), int(1e6 * pairs.back().ratio), int(1e5 * m_l), int(1e5 * m_N));
    if (!max_weight.count(key)) {
        double max = 0.;
        for (int point = 0; point <= 1000; ++point) max = std::max(max, weight(s_of(u_low + (u_high - u_low) * point / 1000.)));
        max_weight[key] = 1.2 * max;
    }
    auto& max = max_weight[key];
    for (int tries = 0; tries < 100000; ++tries) {
        m2 = s_of(u_low + (u_high - u_low) * rndm->flat());
        double now = weight(m2);
        if (now > max) {
            warn("NeutrinoDecays: weight", now, "above maximum", max, "for", id);
            max = 1.2 * now;
        }
        if (now < max * rndm->flat()) continue;
        double pick = rndm->flat() * std::accumulate(rho.begin(), rho.end(), 0.);
        for (pair = 0; pair + 1 < pairs.size() && pick >= rho[pair]; ++pair) pick -= rho[pair];
        return true;
    }
    m2 = 0.;
    return false;
}

// l V P_1 P_2 at m(V)^2 = s: the l V direction isotropic, and in the V frame, where k_l and k_N have the same momentum k,
// T = 4 p*^2 (k_l k_N + 2 k^2 cos^2 theta) with theta the angle of P_1 to the V direction
void NeutrinoDecays::vector_current(double m_N, double s, Products& products) {
    double m_l = particle_data->mSel(products.ids[0]), m_1 = particle_data->mSel(products.ids[2]), m_2 = particle_data->mSel(products.ids[3]);
    double m = std::sqrt(s);
    auto [k_l, q] = rndm->phaseSpace2(m_N, m_l, m);
    double a = (sqr(m_N) + sqr(m_l) - s) / 2., b = 2. * sqr(q.pAbs() * m_N / m); // k_l k_N, 2 k^2
    Pythia8::Vec4 p_1, p_2;
    double cos_theta;
    do { // accepted with probability >= 1/3
        std::tie(p_1, p_2) = rndm->phaseSpace2(m, m_1, m_2);
        cos_theta = (p_1.px() * q.px() + p_1.py() * q.py() + p_1.pz() * q.pz()) / (p_1.pAbs() * q.pAbs());
    } while (a + b * sqr(cos_theta) < (a + b) * rndm->flat());
    p_1.bst(q, m);
    p_2.bst(q, m);
    products.masses = {m_l, m, m_1, m_2};
    products.momenta = {k_l, q, p_1, p_2};
}

// The mass m_ab of a pair of products with the phase-space weight p_c p_ab (c the third product) and isotropic two-body
// decays give flat phase space, then the spin-summed |M|^2. The pair is products 1 and 2, or the quarks of l- U Dbar
// (products 0 and 1), whose mass starts at quark_pair_threshold() for both quark channels. l- u dbar and nu q qbar with light
// quarks: massless quarks times multi_hadron_spectral_function(), as the hadrons of tau decays and e+ e- (MultiHadrons.hh).
bool NeutrinoDecays::three_body(NeutrinoChannel channel, double m_N, Products& products) {
    auto const& ids = products.ids;
    std::vector<double> m{particle_data->mSel(ids[0]), particle_data->mSel(ids[1]), particle_data->mSel(ids[2])};
    bool charged_quarks = channel == NeutrinoChannel::charged_quarks, quarks = charged_quarks || channel == NeutrinoChannel::neutral_quarks;
    auto current = quarks ? multi_hadron_current(ids) : std::nullopt;
    std::size_t a = charged_quarks ? 0 : 1, b = charged_quarks ? 1 : 2, c = charged_quarks ? 2 : 0;
    if (current) m[a] = m[b] = 0.;
    if (m_N <= m[0] + m[1] + m[2]) return false;
    products.masses = m;
    double low = m[a] + m[b], high = m_N - m[c];
    if (quarks) low = std::max(low, quark_pair_threshold(*particle_data, ids[a], ids[b]));
    if (current) low = std::max(low, multi_hadron_threshold(*current));
    if (low >= high) return false;
    double spectral_max = current ? multi_hadron_maximum(high, *current) : 1.;
    double phase_space_max = momentum(m_N, m[c], low) * momentum(high, m[a], m[b]);
    double max = maximum(channel, m_N, products);
    Pythia8::Vec4 k_N(0., 0., 0., m_N);
    products.momenta.resize(3);
    for (int tries = 0; tries < 100000; ++tries) {
        double m_ab = low + (high - low) * rndm->flat();
        if (momentum(m_N, m[c], m_ab) * momentum(m_ab, m[a], m[b]) < phase_space_max * rndm->flat()) continue;
        if (current && multi_hadron_spectral_function(m_ab, *current) < spectral_max * rndm->flat()) continue;
        auto [k_a, k_b] = rndm->phaseSpace2(m_ab, m[a], m[b]);
        auto [k_c, k_ab] = rndm->phaseSpace2(m_N, m[c], m_ab);
        k_a.bst(k_ab, m_ab);
        k_b.bst(k_ab, m_ab);
        products.momenta[a] = k_a;
        products.momenta[b] = k_b;
        products.momenta[c] = k_c;
        double weight = matrix_element(channel, products, k_N, Pythia8::Vec4());
        // the bound is reached inside the Dalitz plot (e.g. 3 nu), so only a weight above it beyond rounding is a problem
        if (weight > max * (1. + 1e-12)) warn("NeutrinoDecays: weight", weight, "above maximum", max, "for", products.ids);
        if (weight >= max * rndm->flat()) return true;
    }
    return false;
}

// (nu_alpha, l_beta, lbar_beta) and (nu_alpha, nu_beta, nubar_beta), or their charge conjugates
std::pair<double, double> NeutrinoDecays::chiral_couplings(NeutrinoChannel channel, std::vector<int> const& ids) const {
    if (channel == NeutrinoChannel::neutrinos) return {std::abs(ids[0]) == std::abs(ids[1]) ? 1. : .5, 0.};
    double sin2 = coup_sm->sin2thetaW();
    if (channel == NeutrinoChannel::neutral_quarks) { // T_3 - Q sin^2, - Q sin^2
        bool up = is_up_type(std::abs(ids[1]));
        double charge = up ? 2. / 3. : - 1. / 3.;
        return {(up ? .5 : -.5) - charge * sin2, - charge * sin2};
    }
    return {- .5 + sin2 + (neutrino_of(std::abs(ids[1])) == std::abs(ids[0]) ? 1. : 0.), sin2};
}

// With x = k_N k_a = m_N E_a at rest, (k_N k_a)(k_b k_c) = x (m_N^2 + m_a^2 - m_b^2 - m_c^2 - 2 x) / 2 <= (m_N^2 + m_a^2 - m_b^2 - m_c^2)^2 / 16,
// and k_N k_a <= m_N^2 / 2 for a massless a
double NeutrinoDecays::maximum(NeutrinoChannel channel, double m_N, Products const& products) const {
    auto const& m = products.masses;
    auto bound = [&](int a, int b, int c) { return sqr(sqr(m_N) + sqr(m[a]) - sqr(m[b]) - sqr(m[c])) / 16.; };
    if (channel == NeutrinoChannel::leptons || channel == NeutrinoChannel::charged_quarks) return bound(0, 1, 2);
    auto [left, right] = chiral_couplings(channel, products.ids);
    return sqr(left) * bound(2, 0, 1) + sqr(right) * bound(1, 0, 2) + std::max(0., left * right) * sqr(m[1] * m_N) / 2.;
}

double NeutrinoDecays::chain_weight(Products const& chain, Pythia8::Vec4 const& k_N, Pythia8::Vec4 const& s) const {
    return matrix_element(NeutrinoChannel::lepton_vector, chain, k_N, s);
}

VectorStatus NeutrinoDecays::decay_vector(Products& chain, int node, double m_N, Pythia8::Vec4 const& s, std::vector<int>& pythia_channels) {
    int id = chain.ids[node];
    double m = chain.masses[node];
    auto const p = chain.momenta[node];
    auto entry = particle_data->particleDataEntryPtr(id);
    pythia_channels.clear();
    if (!entry->preparePick(id, m)) return VectorStatus::pythia;
    auto products_of = [&](Pythia8::DecayChannel const& channel) {
        std::vector<int> result;
        for (int pos = 0; pos < channel.multiplicity(); ++pos) {
            int product = channel.product(pos);
            result.push_back(id < 0 && particle_data->hasAnti(product) ? -product : product);
        }
        return result;
    };
    auto known = [&](Pythia8::DecayChannel const& channel) { return vector_decay(*particle_data, products_of(channel)) != VectorDecay::unknown; };
    bool not_pseudoscalars = chain.mothers[node] == 0 && (is_rho(std::abs(id)) || is_K_star(std::abs(id))); // decay() took those
    // as ParticleDecays: broad hadrons other than rho and f_2 with the mass-dependent widths of HadronWidths
    bool mass_dependent = !not_pseudoscalars && hadron_widths && entry->varWidth() && hadron_widths->hasData(std::abs(id)) && std::abs(id) != pdg::rho_0 && std::abs(id) != pdg::rho_plus && std::abs(id) != pdg::f_2;
    // the a_1 of N -> l a_1 and nu a_1 is the 3 pi of tau decays, to which its width is normalised. Pythia gives the a_1 29 %
    // K* Kbar (about 40 % with the mass-dependent widths), tau decays about 2 %; K Kbar pi is a group of MultiHadrons.hh
    bool pions_only = chain.mothers[node] == 0 && (std::abs(id) == pdg::a_1_plus || std::abs(id) == pdg::a_1_0);
    auto kaons = [](std::vector<int> const& ids) { return std::any_of(ids.begin(), ids.end(), [](int each) { return is_K(std::abs(each)) || is_K_star(std::abs(each)); }); };
    std::vector<int> allowed;
    double sum = 0.;
    for (int pos = 0; pos < entry->sizeChannels(); ++pos) {
        auto const& channel = entry->channel(pos);
        if (channel.currentBR() <= 0. || (not_pseudoscalars && vector_decay(*particle_data, products_of(channel)) == VectorDecay::two_pseudoscalars)) continue;
        if (pions_only && kaons(products_of(channel))) continue;
        allowed.push_back(pos);
        sum += channel.currentBR();
    }
    if (!mass_dependent && sum <= 0.) return VectorStatus::pythia;
    // a channel and the masses of its products, picked as Pythia would; false if they do not fit. With `fixed` the
    // channel is kept and only the masses are picked again (with HadronWidths: picked until it is the same channel).
    auto pick = [&](std::vector<int>& ids, std::vector<double>& masses, bool fixed) {
        if (mass_dependent) {
            for (int tries = 0; tries < 1000; ++tries) {
                int a, b;
                double m_a, m_b;
                if (!hadron_widths->pickDecay(id, m, a, b, m_a, m_b)) return false;
                if (pions_only && kaons({a, b})) continue;
                if (fixed && std::multiset<int>{a, b} != std::multiset<int>(ids.begin(), ids.end())) continue;
                ids = {a, b};
                masses = {m_a, m_b};
                return true;
            }
            return false;
        }
        if (fixed) {
            masses.clear();
            double sum_masses = 0.;
            for (auto product : ids) {
                masses.push_back(particle_data->mSel(product));
                sum_masses += masses.back();
            }
            return sum_masses < m;
        }
        ids.clear();
        masses.clear();
        double left = sum * rndm->flat();
        int picked = allowed.back();
        for (int pos : allowed) {
            left -= entry->channel(pos).currentBR();
            if (left <= 0.) {
                picked = pos;
                break;
            }
        }
        ids = products_of(entry->channel(picked));
        double sum_masses = 0.;
        for (auto product : ids) {
            masses.push_back(particle_data->mSel(product));
            sum_masses += masses.back();
        }
        return sum_masses < m;
    };
    std::vector<int> ids;
    std::vector<double> masses;
    bool fits = false;
    for (int tries = 0; tries < 100 && !fits; ++tries) { // as ParticleDecays: ten tries of the masses, then another channel
        fits = pick(ids, masses, false);
        for (int retry = 1; retry < 10 && !fits && !mass_dependent; ++retry) fits = pick(ids, masses, true);
    }
    if (!fits) return VectorStatus::pythia;
    if (vector_decay(*particle_data, ids) == VectorDecay::unknown) { // Pythia picks again among the allowed channels without known correlation
        for (int pos : allowed) if (!known(entry->channel(pos))) pythia_channels.push_back(pos);
        return VectorStatus::pythia;
    }
    // Known: the channel is kept, its masses picked again for every try (on average a two-body decay is accepted with
    // probability 1/3, independent of the masses)
    auto kind = vector_decay(*particle_data, ids);
    Pythia8::Vec4 k_N(0., 0., 0., m_N);
    double undecayed = chain_weight(chain, k_N, s); // sum over the polarisations of the V
    std::size_t size = chain.ids.size();
    for (int tries = 0; tries < 10000; ++tries) {
        if (tries > 0 && !pick(ids, masses, true)) continue;
        std::vector<Pythia8::Vec4> momenta;
        double bound = 0.; // of sum_j |J_j|^2 for these masses
        if (ids.size() == 2) {
            auto [k_1, k_2] = rndm->phaseSpace2(m, masses[0], masses[1]);
            momenta = {k_1, k_2};
        } else { // flat phase space as Pythia: m_23 with the weight p_1 p_23, isotropic two-body decays
            double low = masses[1] + masses[2], high = m - masses[0];
            double weight_max = momentum(m, masses[0], low) * momentum(high, masses[1], masses[2]);
            double m_23;
            do m_23 = low + (high - low) * rndm->flat();
            while (momentum(m, masses[0], m_23) * momentum(m_23, masses[1], masses[2]) < weight_max * rndm->flat());
            auto [k_2, k_3] = rndm->phaseSpace2(m_23, masses[1], masses[2]);
            auto [k_1, k_23] = rndm->phaseSpace2(m, masses[0], m_23);
            k_2.bst(k_23, m_23);
            k_3.bst(k_23, m_23);
            momenta = {k_1, k_2, k_3};
            double p_max = 0.; // |J|^2 = m^2 |p_1 x p_2|^2
            for (int i = 0; i < 3; ++i) p_max = std::max(p_max, momentum(m, masses[i], masses[(i + 1) % 3] + masses[(i + 2) % 3]));
            bound = sqr(m * sqr(p_max));
        }
        for (std::size_t pos = 0; pos < ids.size(); ++pos) {
            momenta[pos].bst(p, m);
            chain.ids.push_back(ids[pos]);
            chain.mothers.push_back(node + 1);
            chain.masses.push_back(masses[pos]);
            chain.momenta.push_back(momenta[pos]);
        }
        double J2 = 0.;
        for (auto const& J : currents(*particle_data, chain, node)) J2 -= J.m2Calc();
        if (kind != VectorDecay::three_pseudoscalars) bound = J2;
        double weight = chain_weight(chain, k_N, s);
        if (weight > undecayed * bound * (1. + 1e-9)) warn("NeutrinoDecays: weight", weight, "above maximum", undecayed * bound, "for", id);
        if (undecayed <= 0. || weight >= undecayed * bound * rndm->flat()) return VectorStatus::decayed;
        chain.ids.resize(size);
        chain.mothers.resize(size);
        chain.masses.resize(size);
        chain.momenta.resize(size);
    }
    return VectorStatus::pythia; // Pythia decays it, without the correlation
}

}
