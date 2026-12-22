// The quark channels of HNL decays, N -> l- U Dbar and nu q qbar (the remainders of NeutrinoResonance), as MesonDecays
// generates them with the spin of the HNL (NeutrinoDecays::three_body(), MesonDecays::hadronise()): each keeps its
// branching ratio, its quarks fragment into at least two hadrons with a mass above quark_pair_threshold() (for c and b
// quarks where the widths start the remainder) and with the charge and four-momentum of the pair, and no channel goes back
// to Pythia, which decays the HNL again, into a channel picked anew, when it cannot fragment a pair. Also just above the
// mass at which a channel opens, where most pairs of constituent quarks are lighter than two hadrons; there bc02274 lost
// most of l c dbar.

#include <array>
#include <cmath>
#include <functional>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <vector>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "Pythia8/Pythia.h"

#include "MesonDecays.hh"
#include "NeutrinoDecays.hh"
#include "ResonanceWidths.hh"
#include "id.hh"
#include "pythia.hh"

using Catch::Matchers::WithinAbs;

namespace {

using namespace hnl::pdg;

// An HNL at rest, mixing with its own neutrino (|U|^2 = 1e-6), decayed by MesonDecays with its spin; every other particle
// stable, so that the products of the HNL are the final state. channels: the HNL channels left on (all if empty).
struct Gun {
    Gun(int id_, double m_N_, bool majorana, int seed, std::function<bool(Pythia8::DecayChannel const&)> const& channels = {}) :
        id(id_), m_N(m_N_), pythia(hnl::xml_dir(), false) {
        hnl::set_pythia_quiet(pythia);
        pythia.readString("Print:quiet = on");
        pythia.readString("ProcessLevel:all = off");
        pythia.readString("ResonanceWidths:minWidth = 1E-30");
        pythia.readString("Random:setSeed = on");
        pythia.readString("Random:seed = " + std::to_string(seed));
        pythia.addResonancePtr(std::make_shared<hnl::NeutrinoResonance>(pythia, hnl::neutrino_coupling(1e-6), m_N, id, majorana));
        pythia.setDecayPtr(std::make_shared<hnl::MesonDecays>(pythia, std::vector<int>{}));
        REQUIRE(pythia.init());
        for (auto& [code, particle] : pythia.particleData) if (!hnl::is_heavy_neutral_lepton(std::abs(code))) particle->setMayDecay(false);
        if (channels) hnl::for_each(*pythia.particleData.particleDataEntryPtr(id), [&](Pythia8::DecayChannel& channel) { channel.onMode(channels(channel) ? 1 : 0); });
    }
    // the event with the decayed HNL in line 1
    Pythia8::Event const& next() {
        pythia.event.reset();
        pythia.event.append(id, 1, 0, 0, 0., 0., 0., m_N, m_N);
        REQUIRE(pythia.next());
        return pythia.event;
    }
    // how often Pythia has decayed the HNL again because the hadron level failed
    int hadron_level_failures() const {
        int result = 0;
        for (auto const& [message, count] : pythia.logger) if (message.find("hadronLevel failed") != std::string::npos) result += count;
        return result;
    }
    int id;
    double m_N;
    Pythia8::Pythia pythia;
};

bool is_quark_channel(Pythia8::DecayChannel const& channel) {
    auto kind = hnl::neutrino_channel(channel);
    return kind == hnl::NeutrinoChannel::charged_quarks || kind == hnl::NeutrinoChannel::neutral_quarks;
}

// net numbers of the quarks d, u, s, c, b (index 1 to 5) in a hadron, quarks minus antiquarks
std::array<int, 6> quark_numbers(int id) {
    std::array<int, 6> result{};
    int code = std::abs(id), sign = id > 0 ? 1 : -1;
    int q_1 = (code / 1000) % 10, q_2 = (code / 100) % 10, q_3 = (code / 10) % 10;
    if (q_1 > 0) { // baryon
        for (int q : {q_1, q_2, q_3}) result[q] += sign;
        return result;
    }
    if (q_2 == q_3 || code == K_L || code == K_S) return result; // K_S and K_L: of K0 and K0bar
    int heavy = std::max(q_2, q_3), light = std::min(q_2, q_3), quark = heavy % 2 == 0 ? 1 : -1; // up-type: quark in the particle
    result[heavy] += sign * quark;
    result[light] -= sign * quark;
    return result;
}

bool contains_quark(int id, int quark) {
    int code = std::abs(id);
    return (code / 10) % 10 == quark || (code / 100) % 10 == quark || (code / 1000) % 10 == quark;
}

// the class of a quark channel: lepton and the signed quarks of the charged current ({13, 4, -3} for mu- c sbar), or the
// neutrino and q -q with q = 4 (c cbar), 5 (b bbar) or 1 (d dbar, u ubar and s sbar together, not told apart by the hadrons)
std::multiset<int> channel_class(Pythia8::DecayChannel const& channel) {
    std::multiset<int> result;
    for (int i = 0; i < channel.multiplicity(); ++i) {
        int id = channel.product(i);
        result.insert(hnl::is_quark(std::abs(id)) && channel.meMode() != 94 && std::abs(id) < 4 ? (id > 0 ? 1 : -1) : id);
    }
    return result;
}

// the class of the products of an HNL decay into a lepton and hadrons; quarks, antiquarks: the flavours of the charged current
std::multiset<int> decay_class(int lepton, std::vector<int> const& hadrons, int& quark, int& antiquark) {
    std::array<int, 6> net{};
    bool charm = false, beauty = false;
    for (int id : hadrons) {
        auto numbers = quark_numbers(id);
        for (int q = 1; q < 6; ++q) net[q] += numbers[q];
        charm = charm || contains_quark(id, 4);
        beauty = beauty || contains_quark(id, 5);
    }
    quark = antiquark = 0;
    std::multiset<int> result{lepton};
    for (int q = 1; q < 6; ++q) {
        if (net[q] == 1) quark = q;
        if (net[q] == -1) antiquark = q;
        if (net[q] != 0) result.insert(net[q] * q);
    }
    if (result.size() == 1) { // neutral current
        quark = antiquark = charm ? 4 : beauty ? 5 : 1;
        result.insert(quark);
        result.insert(-quark);
    }
    return result;
}

std::string text(std::multiset<int> const& ids) {
    std::string result;
    for (int id : ids) result += std::to_string(id) + " ";
    return result;
}

// Decays of the gun: the quark channels by class, each checked for its products: at least two hadrons, the charge and
// four-momentum of the HNL, a hadronic mass above quark_pair_threshold(), no partons, status 93
std::map<std::multiset<int>, int> quark_decays(Gun& gun, int events, int& all) {
    std::map<std::multiset<int>, int> result;
    auto& data = gun.pythia.particleData;
    for (int event_number = 0; event_number < events; ++event_number) {
        auto const& event = gun.next();
        auto const& hnl = event[1];
        REQUIRE(hnl.daughter1() > 0);
        ++all;
        int lepton = 0;
        std::vector<int> hadrons;
        Pythia8::Vec4 sum, hadronic;
        double charge = 0.;
        for (int daughter : hnl.daughterList()) {
            auto const& particle = event[daughter];
            CHECK(particle.statusAbs() == 93);
            CHECK(particle.colType() == 0);
            sum += particle.p();
            charge += particle.charge();
            if (hnl::is_lepton(particle.idAbs()) && lepton == 0) lepton = particle.id(); // then the products of the quarks
            else {
                hadronic += particle.p();
                if (particle.isHadron()) hadrons.push_back(particle.id());
            }
        }
        if (hadrons.size() < 2) continue; // l P, l V, nu P, nu V, leptons
        CHECK_THAT(charge, WithinAbs(0., 1e-9));
        // strings with massless ends: below 1e-10 in 960000 decays at 5 GeV, but with a tail (2e-9 once)
        CHECK((sum - hnl.p()).pAbs() <= 1e-7 * hnl.m());
        CHECK_THAT(sum.e(), WithinAbs(hnl.e(), 1e-7 * hnl.m()));
        int quark = 0, antiquark = 0;
        auto decay = decay_class(lepton, hadrons, quark, antiquark);
        INFO("HNL -> " << text(decay) << "with " << hadrons.size() << " hadrons of mass " << hadronic.mCalc());
        REQUIRE(quark > 0);
        CHECK(hadronic.mCalc() >= hnl::quark_pair_threshold(data, quark, antiquark) - 1e-9);
        ++result[decay];
    }
    return result;
}

}

TEST_CASE("the lightest two mesons of a quark pair and the mass from which the quarks of a remainder are generated", "[quarks]") {
    Pythia8::Pythia pythia(hnl::xml_dir(), false);
    auto& data = pythia.particleData;
    double m_pi0 = data.m0(pi_0);
    CHECK_THAT(hnl::two_hadron_threshold(data, charm, -strange), WithinAbs(data.m0(D_s) + m_pi0, 1e-12));
    CHECK_THAT(hnl::two_hadron_threshold(data, -strange, charm), WithinAbs(data.m0(D_s) + m_pi0, 1e-12));
    CHECK_THAT(hnl::two_hadron_threshold(data, charm, -down), WithinAbs(data.m0(D_0) + data.m0(pi_plus), 1e-12)); // below D+ pi0
    CHECK_THAT(hnl::two_hadron_threshold(data, up, -down), WithinAbs(data.m0(pi_plus) + m_pi0, 1e-12));
    CHECK_THAT(hnl::two_hadron_threshold(data, up, -strange), WithinAbs(data.m0(K_plus) + m_pi0, 1e-12));
    CHECK_THAT(hnl::two_hadron_threshold(data, up, -bottom), WithinAbs(data.m0(B_plus) + m_pi0, 1e-12));
    CHECK_THAT(hnl::two_hadron_threshold(data, charm, -charm), WithinAbs(data.m0(eta_c) + m_pi0, 1e-12));
    CHECK_THAT(hnl::two_hadron_threshold(data, strange, -strange), WithinAbs(data.m0(eta) + m_pi0, 1e-12));
    CHECK_THAT(hnl::two_hadron_threshold(data, up, -up), WithinAbs(2. * m_pi0, 1e-12));
    // the remainders of the widths start at the open-flavour thresholds of the heavy currents, and so do their quarks
    CHECK(hnl::remainder_threshold(charm, -down) == 2.01);
    CHECK(hnl::remainder_threshold(-strange, charm) == 2.36);
    CHECK(hnl::remainder_threshold(charm, -charm) == 3.74);
    CHECK(hnl::remainder_threshold(up, -bottom) == 5.42);
    CHECK(hnl::remainder_threshold(up, -down) == 1.);
    CHECK(hnl::remainder_threshold(strange, -strange) == 1.2);
    CHECK(hnl::quark_pair_threshold(data, charm, -down) == 2.01);
    CHECK(hnl::quark_pair_threshold(data, charm, -strange) == 2.36);
    CHECK(hnl::quark_pair_threshold(data, charm, -charm) == 3.74);
    CHECK(hnl::quark_pair_threshold(data, up, -bottom) == 5.42);
    // light currents: the lightest two mesons, below the constituent masses
    CHECK(hnl::quark_pair_threshold(data, up, -down) == hnl::two_hadron_threshold(data, up, -down));
    CHECK(hnl::quark_pair_threshold(data, strange, -strange) == hnl::two_hadron_threshold(data, strange, -strange));
    CHECK(hnl::quark_pair_threshold(data, strange, -strange) < 2. * data.m0(strange));
    for (auto [quark, antiquark] : std::vector<std::pair<int, int>>{{charm, -down}, {charm, -strange}, {charm, -charm}, {up, -bottom}, {charm, -bottom}, {bottom, -bottom}})
        CHECK(hnl::quark_pair_threshold(data, quark, antiquark) >= hnl::two_hadron_threshold(data, quark, antiquark));
}

TEST_CASE("the quark channels of HNL decays keep their branching ratios and fragment into two or more hadrons", "[quarks]") {
    // m_N = 3 GeV (mu, Majorana: u dbar, u sbar, c dbar, c sbar and the light neutral currents) and 5 GeV (e, Dirac: also
    // c cbar) with only the quark channels on, so that every event fragments a pair, and every channel on 10 MeV above
    // m_e + 2.01 GeV, where l c dbar opens (bc02274: 2 % of its branching ratio, the rest decayed again by Pythia into other
    // channels); the fractions of the quark channels against their branching ratios, and no decay is lost: Pythia never
    // decays the HNL again (its hadron level would fail on a pair it cannot fragment) and MesonDecays never leaves a quark
    // channel to Pythia (a warning, fatal in ctest)
    struct Case {
        int id;
        double m_N;
        bool majorana, only_quarks;
        int events;
        std::size_t classes;
    };
    Pythia8::Pythia probe(hnl::xml_dir(), false);
    double m_e = probe.particleData.m0(electron);
    for (auto [id, m_N, majorana, only_quarks, events, classes] : std::vector<Case>{{N_mu, 3., true, true, 100000, 10}, {N_e, 5., false, true, 100000, 6}, {N_e, m_e + 2.02, true, false, 200000, 8}}) {
        INFO("HNL " << id << " at m_N = " << m_N << (majorana ? ", Majorana" : ", Dirac") << (only_quarks ? ", quark channels" : ", all channels"));
        Gun gun(id, m_N, majorana, 7, only_quarks ? std::function<bool(Pythia8::DecayChannel const&)>(is_quark_channel) : nullptr);
        std::map<std::multiset<int>, double> expected;
        double sum = 0.;
        hnl::for_each(*gun.pythia.particleData.particleDataEntryPtr(id), [&](Pythia8::DecayChannel const& channel) {
            if (channel.onMode() != 1 || channel.bRatio() <= 0.) return;
            if (is_quark_channel(channel)) expected[channel_class(channel)] += channel.bRatio();
            sum += channel.bRatio();
        });
        int all = 0;
        auto found = quark_decays(gun, events, all);
        CHECK(gun.hadron_level_failures() == 0);
        int quarks = 0;
        for (auto const& [decay, count] : found) quarks += count;
        if (only_quarks) CHECK(quarks == all);
        for (auto const& [decay, ratio] : expected) {
            double fraction = ratio / sum, sigma = std::sqrt(fraction * (1. - fraction) / all);
            INFO("HNL -> " << text(decay) << "fraction " << fraction << ", found " << found[decay] << " of " << all);
            CHECK_THAT(double(found[decay]) / all, WithinAbs(fraction, 5. * sigma));
        }
        for (auto const& [decay, count] : found) {
            INFO("HNL -> " << text(decay) << count << " times");
            CHECK(expected.count(decay) == 1);
        }
        CHECK(expected.size() == classes);
    }
}

TEST_CASE("a quark channel just above the mass at which it opens fragments into two hadrons every time", "[quarks]") {
    // N -> mu- c dbar 10 MeV above m_mu + 2.01 GeV (D pi), mu- c sbar 10 MeV above m_mu + 2.36 GeV (D K) and nu c cbar at
    // 4.33 GeV (from 4.32 GeV), where their remainders open, the only channel on (Dirac): most pairs of constituent quarks
    // (from 1.83, 2.0 and 3.0 GeV) are lighter than two hadrons or than the remainder threshold (bc02274: c dbar left to
    // Pythia, then next() fails; c sbar into D_s pi0, c cbar into eta_c pi0)
    struct Case {
        int id;
        double m_N;
        std::multiset<int> channel;
    };
    Pythia8::Pythia probe(hnl::xml_dir(), false);
    double m_mu = probe.particleData.m0(muon);
    for (auto const& test : std::vector<Case>{{N_mu, m_mu + 2.02, {-down, charm, muon}}, {N_mu, m_mu + 2.37, {-strange, charm, muon}}, {N_mu, 4.33, {nu_mu, charm, -charm}}}) {
        auto const& products = test.channel;
        int id = test.id;
        double m_N = test.m_N;
        INFO("HNL " << id << " at m_N = " << m_N << ", channel " << text(products));
        Gun gun(id, m_N, false, 11, [&](Pythia8::DecayChannel const& channel) {
            std::multiset<int> ids;
            for (int i = 0; i < channel.multiplicity(); ++i) ids.insert(channel.product(i));
            return ids == products;
        });
        double ratio = 0.;
        hnl::for_each(*gun.pythia.particleData.particleDataEntryPtr(id), [&](Pythia8::DecayChannel const& channel) {
            if (channel.onMode() == 1) ratio += channel.bRatio();
        });
        REQUIRE(ratio > 0.);
        int all = 0;
        auto found = quark_decays(gun, 2000, all);
        CHECK(gun.hadron_level_failures() == 0);
        REQUIRE(found.size() == 1);
        CHECK(found.begin()->first == products);
        CHECK(found.begin()->second == all);
    }
}

TEST_CASE("the quark channels of a Dirac Nbar are the charge conjugates of those of N, at their branching ratios", "[quarks]") {
    // Nbar at 5 GeV (e mixing), only the quark channels on: Pythia conjugates the channels of N, NeutrinoDecays generates
    // them with L = -1 and MesonDecays fragments the conjugated quarks with the charge and four-momentum of the HNL
    Gun gun(N_e, 5., false, 9, is_quark_channel);
    std::map<std::multiset<int>, double> expected;
    double sum = 0.;
    hnl::for_each(*gun.pythia.particleData.particleDataEntryPtr(N_e), [&](Pythia8::DecayChannel const& channel) {
        if (channel.onMode() != 1 || channel.bRatio() <= 0.) return;
        std::multiset<int> conjugate;
        for (int id : channel_class(channel)) conjugate.insert(-id);
        expected[conjugate] += channel.bRatio();
        sum += channel.bRatio();
    });
    gun.id = -N_e;
    int all = 0;
    auto found = quark_decays(gun, 50000, all);
    CHECK(gun.hadron_level_failures() == 0);
    for (auto const& [decay, ratio] : expected) {
        double fraction = ratio / sum, sigma = std::sqrt(fraction * (1. - fraction) / all);
        INFO("Nbar -> " << text(decay) << "fraction " << fraction << ", found " << found[decay] << " of " << all);
        CHECK_THAT(double(found[decay]) / all, WithinAbs(fraction, 5. * sigma));
    }
    for (auto const& [decay, count] : found) {
        INFO("Nbar -> " << text(decay) << count << " times");
        CHECK(expected.count(decay) == 1);
    }
}
