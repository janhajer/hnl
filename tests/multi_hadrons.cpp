// The hadrons of N -> l- u dbar and nu q qbar beyond the one-meson channels (MultiHadrons.hh) against tau decays and e+ e- data

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <memory>
#include <numeric>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "Pythia8/Pythia.h"

#include "MesonDecays.hh"
#include "MultiHadrons.hh"
#include "NeutrinoDecays.hh"
#include "ResonanceWidths.hh"
#include "id.hh"
#include "pythia.hh"

using Catch::Matchers::WithinAbs;

namespace {

// pions, kaons, etas and anything else, resonances as what they decay into
std::string content(std::vector<int> const& hadrons) {
    int pi = 0, K = 0, eta = 0, other = 0;
    for (int id : hadrons) switch (std::abs(id)) {
        case hnl::pdg::pi_0 : case hnl::pdg::pi_plus : pi += 1; break;
        case hnl::pdg::rho_0 : case hnl::pdg::rho_plus : pi += 2; break;
        case hnl::pdg::omega : pi += 3; break;
        case hnl::pdg::K_0 : case hnl::pdg::K_plus : case hnl::pdg::K_L : case hnl::pdg::K_S : K += 1; break;
        case hnl::pdg::K_star_0 : case hnl::pdg::K_star_plus : K += 1; pi += 1; break;
        case hnl::pdg::phi : K += 2; break;
        case hnl::pdg::eta : eta += 1; break;
        default : other += 1;
    }
    auto text = [](int n, std::string const& name) { return n > 0 ? std::to_string(n) + name : std::string(); };
    return text(pi, "pi") + text(K, "K") + text(eta, "eta") + text(other, "X");
}

// fractions of the contents of the hadrons of l- u dbar, or of its conjugate from Nbar, or of a neutral current; decays: mass and
// content of each
std::map<std::string, double> composition(int id, double m_N, int events, int sign = 1, hnl::Current current = hnl::Current::charged, std::vector<std::pair<double, std::string>>* decays = nullptr) {
    Pythia8::Pythia pythia(hnl::xml_dir(), false);
    hnl::set_pythia_quiet(pythia);
    for (auto line : {"Print:quiet = on", "ProcessLevel:all = off", "ResonanceWidths:minWidth = 1E-30", "Random:setSeed = on", "Random:seed = 5"}) pythia.readString(line);
    pythia.addResonancePtr(std::make_shared<hnl::NeutrinoResonance>(pythia, hnl::neutrino_coupling(1e-6), m_N, id, false));
    pythia.setDecayPtr(std::make_shared<hnl::MesonDecays>(pythia, std::vector<int>{}));
    REQUIRE(pythia.init());
    for (auto& [code, particle] : pythia.particleData) if (!hnl::is_heavy_neutral_lepton(std::abs(code))) particle->setMayDecay(false);
    hnl::for_each(*pythia.particleData.particleDataEntryPtr(id), [&](Pythia8::DecayChannel& channel) {
        bool on = channel.multiplicity() == 3 && hnl::multi_hadron_current({channel.product(0), channel.product(1), channel.product(2)}) == current;
        channel.onMode(on ? 1 : 0);
    });
    std::map<std::string, double> result;
    for (int event = 0; event < events; ++event) {
        pythia.event.reset();
        pythia.event.append(sign * id, 1, 0, 0, 0., 0., 0., m_N, m_N);
        REQUIRE(pythia.next());
        std::vector<int> hadrons;
        double charge = 0.;
        Pythia8::Vec4 system;
        for (int daughter : pythia.event[1].daughterList()) if (!hnl::is_lepton(pythia.event[daughter].idAbs())) {
            system += pythia.event[daughter].p(); // with photons of the shower
            if (!pythia.event[daughter].isHadron()) continue;
            hadrons.push_back(pythia.event[daughter].id());
            charge += pythia.event[daughter].charge();
        }
        CHECK_THAT(charge, WithinAbs(current == hnl::Current::charged ? sign : 0, 1e-9));
        result[content(hadrons)] += 1. / events;
        if (decays) decays->emplace_back(system.mCalc(), content(hadrons));
    }
    return result;
}

}

TEST_CASE("the hadrons of l u dbar at m_N = m_tau have the composition of tau decays", "[multi_hadrons]") {
    // tau branching ratios [%] of PDG 2025: 4 pi (omega pi 1.95, others 2.74, pi 3 pi0 1.04), K K, K K pi, eta pi pi0, 5 pi
    std::map<std::string, double> const measured{{"4pi", 5.73}, {"2K", 0.149}, {"1pi2K", 0.449}, {"2pi1eta", 0.139}, {"5pi", 0.70}};
    double sum = 0.;
    for (auto const& [state, ratio] : measured) sum += ratio;
    auto found = composition(hnl::pdg::N_e, 1.77693, 40000);
    for (auto const& [state, ratio] : measured) {
        INFO(state << " " << found[state] << ", in tau decays " << ratio / sum);
        CHECK_THAT(found[state], WithinAbs(ratio / sum, 0.015));
    }
}

TEST_CASE("the hadrons of l u dbar contain no state of the one-meson channels or forbidden by G parity", "[multi_hadrons]") {
    for (double m_N : {1.3, 2., 3., 5.}) for (int sign : {1, -1}) {
        INFO("m_N = " << m_N << ", sign " << sign);
        auto found = composition(hnl::pdg::N_mu, m_N, 5000, sign);
        for (auto state : {"1pi", "2pi", "3pi", "1pi1eta", "1pi1X"}) {
            INFO(state);
            CHECK(found.count(state) == 0);
        }
        CHECK(found["4pi"] > 0.05);
    }
}

TEST_CASE("states of a u dbar string that belong to the rest", "[multi_hadrons]") {
    using namespace hnl::pdg;
    using hnl::string_state_allowed;
    CHECK(!string_state_allowed({pi_plus, pi_0}));
    CHECK(!string_state_allowed({rho_plus, pi_0})); // 3 pi
    CHECK(!string_state_allowed({pi_plus, eta}));
    CHECK(!string_state_allowed({pi_plus, eta_prime}));
    CHECK(!string_state_allowed({pi_plus, eta_prime, photon}));
    CHECK(!string_state_allowed({pi_plus, pi_0, electron, -electron, photon})); // photon -> e+ e- of the shower
    CHECK(!string_state_allowed({omega, pi_plus})); // 4 pi
    CHECK(!string_state_allowed({rho_plus, eta}));
    CHECK(!string_state_allowed({K_plus, -K_0}));
    CHECK(!string_state_allowed({K_star_plus, -K_0}));
    CHECK(string_state_allowed({rho_plus, omega})); // 5 pi
    CHECK(string_state_allowed({rho_plus, eta_prime}));
    CHECK(string_state_allowed({K_star_plus, -K_star_0}));
    CHECK(string_state_allowed({proton, -neutron}));
}

TEST_CASE("multi-hadron probabilities and spectral function are continuous and normalised", "[multi_hadrons]") {
    for (double W = 0.8; W < 10.; W += 0.01) {
        INFO("W = " << W);
        auto probabilities = hnl::multi_hadron_probabilities(W);
        CHECK_THAT(std::accumulate(probabilities.begin(), probabilities.end(), 0.), WithinAbs(1., 1e-12));
        CHECK(*std::min_element(probabilities.begin(), probabilities.end()) >= 0.);
        CHECK(hnl::multi_hadron_spectral_function(W) <= hnl::multi_hadron_maximum(W));
        CHECK(hnl::multi_hadron_spectral_function(W) > 0.);
    }
    auto below = hnl::multi_hadron_probabilities(hnl::tau_data_limit - 1e-9), above = hnl::multi_hadron_probabilities(hnl::tau_data_limit + 1e-9);
    for (std::size_t group = 0; group < below.size(); ++group) CHECK_THAT(above[group], WithinAbs(below[group], 1e-6));
}

TEST_CASE("the multi-hadron spectral functions agree with ALEPH and the four pions with e+ e- data", "[multi_hadrons]") {
    // ALEPH 2013 (arXiv:1312.1501), v + a = 1 for free quarks: 4 pi, and v + a without 2 pi, 3 pi and 4 pi
    for (auto [W, four_pions, others] : std::vector<std::array<double, 3>>{{1.299, 0.247, 0.049}, {1.405, 0.410, 0.140}, {1.500, 0.612, 0.278}, {1.581, 0.584, 0.335}, {1.643, 0.546, 0.377}}) {
        double sum = hnl::multi_hadron_spectral_function(W), found = hnl::multi_hadron_probabilities(W)[0] * sum;
        INFO("W = " << W << ": 4 pi " << found << ", others " << sum - found);
        CHECK_THAT(found, WithinAbs(four_pions, 0.25 * four_pions));
        CHECK_THAT(sum - found, WithinAbs(others, 0.3 * others));
    }
    // e+ e- -> 2 pi+ 2 pi- and pi+ pi- 2 pi0 of BaBar by isospin; the normalisation to tau decays is 1.0 - 1.2 times higher
    for (auto [W, four_pions] : std::vector<std::array<double, 2>>{{2., 0.224}, {2.4, 0.132}, {2.8, 0.077}, {3.5, 0.037}, {4.4, 0.014}}) {
        double ratio = hnl::multi_hadron_probabilities(W)[0] * hnl::multi_hadron_spectral_function(W) / four_pions;
        INFO("W = " << W << ": " << ratio);
        CHECK(ratio > 0.8);
        CHECK(ratio < 1.35);
    }
    // the power moves only K Kbar, K Kbar pi and eta pi pi0
    auto slow = hnl::multi_hadron_probabilities(3., 2.), fast = hnl::multi_hadron_probabilities(3., 6.);
    CHECK(slow[0] == fast[0]);
    for (std::size_t group : {1, 2, 3}) CHECK(slow[group] > fast[group]);
}

TEST_CASE("the width of the multi-hadron states is that of tau decays and joins the quarks minus the one-meson channels", "[multi_hadrons]") {
    // massless lepton at m_tau: the PDG branching ratios of 4 pi, K K, K K pi, eta pi pi0 and 5 pi over 3 S_EW |V_ud|^2 BR(e nu nu)
    CHECK_THAT(hnl::multi_hadron_width(1.77693, 0.), WithinAbs(0.0717 / (3. * 1.02 * 0.9743 * 0.9743 * 0.1782), 0.03 * 0.139));
    // N -> l u dbar over N -> l pi: no jump in m_N, e.g. where the quarks minus mesons became negative or had an excess (1.3 GeV)
    for (auto [id, m_l] : std::vector<std::pair<int, double>>{{hnl::pdg::N_e, 0.000511}, {hnl::pdg::N_mu, 0.10566}, {hnl::pdg::N_tau, 1.77693}}) {
        double last = 0.;
        for (double W = 1.05; W < 2.6; W += 0.1) {
            Pythia8::Pythia pythia(hnl::xml_dir(), false);
            hnl::set_pythia_quiet(pythia);
            for (auto line : {"Print:quiet = on", "ProcessLevel:all = off", "ResonanceWidths:minWidth = 1E-30"}) pythia.readString(line);
            double m_N = m_l + W;
            pythia.addResonancePtr(std::make_shared<hnl::NeutrinoResonance>(pythia, hnl::neutrino_coupling(1e-6), m_N, id, false));
            REQUIRE(pythia.init());
            double quarks = 0., pion = 0.;
            hnl::for_each(*pythia.particleData.particleDataEntryPtr(id), [&](Pythia8::DecayChannel const& channel) {
                if (channel.multiplicity() == 3 && hnl::is_up_down({channel.product(0), channel.product(1), channel.product(2)})) quarks += channel.bRatio();
                if (channel.multiplicity() == 2 && (std::abs(channel.product(0)) == hnl::pdg::pi_plus || std::abs(channel.product(1)) == hnl::pdg::pi_plus)) pion += channel.bRatio();
            });
            INFO("HNL " << id << ", m_N = " << m_N << ": " << quarks / pion << " after " << last);
            CHECK(quarks / pion > last);
            last = quarks / pion;
        }
    }
}

TEST_CASE("multi-hadron states conserve four-momentum and are on shell", "[multi_hadrons]") {
    Pythia8::Pythia pythia(hnl::xml_dir(), false);
    pythia.rndm.init(3);
    for (auto current : {hnl::Current::charged, hnl::Current::light, hnl::Current::strange}) for (double W : {1.2, 1.65, 3.}) for (int group = 0; group < 6; ++group) for (int tries = 0; tries < 200; ++tries) {
        INFO("current " << int(current) << ", W = " << W << ", group " << group);
        auto hadrons = hnl::multi_hadrons(pythia.particleData, pythia.rndm, hnl::MultiHadrons(group), W, 1, current);
        REQUIRE((!hadrons.ids.empty() || hnl::multi_hadron_probabilities(W, 4., current)[group] < 1e-3));
        if (hadrons.ids.empty()) continue;
        Pythia8::Vec4 sum;
        double charge = 0.;
        for (int id : hadrons.ids) charge += pythia.particleData.charge(id);
        CHECK_THAT(charge, WithinAbs(current == hnl::Current::charged ? 1. : 0., 1e-9));
        for (std::size_t pos = 0; pos < hadrons.ids.size(); ++pos) {
            sum += hadrons.momenta[pos];
            CHECK_THAT(hadrons.momenta[pos].mCalc(), WithinAbs(hadrons.masses[pos], 1e-6));
        }
        CHECK_THAT(sum.e(), WithinAbs(W, 1e-9));
        CHECK(sum.pAbs() < 1e-9);
    }
}

// the neutral currents

TEST_CASE("the isovector neutral current is that of tau decays rotated in isospin", "[multi_hadrons]") {
    // v and a without 2 pi and 3 pi of ALEPH 2013 (arXiv:1312.1501, 1/2 each for free quarks), with (1 - 2 sin^2)^2 / 2 and 1 / 2
    double const vector = (1. - 2. * 0.2312) * (1. - 2. * 0.2312) / 2.;
    for (auto [W, v, a] : std::vector<std::array<double, 3>>{{1.299, 0.274, 0.023}, {1.405, 0.458, 0.092}, {1.466, 0.666, 0.158}, {1.533, 0.632, 0.223}, {1.643, 0.614, 0.308}}) {
        double found = hnl::multi_hadron_spectral_function(W, hnl::Current::light), measured = vector * v + a / 2.;
        INFO("W = " << W << ": " << found << ", ALEPH " << measured);
        CHECK_THAT(found, WithinAbs(measured, 0.25 * measured));
        // 4 pi are the same states as in tau decays, only through the vector current
        double charged = hnl::multi_hadron_probabilities(W)[0] * hnl::multi_hadron_spectral_function(W);
        CHECK_THAT(hnl::multi_hadron_probabilities(W, 4., hnl::Current::light)[0] * found, WithinAbs(vector * charged, 1e-9));
    }
}

TEST_CASE("the neutral spectral functions are continuous, normalised and go to the free quarks", "[multi_hadrons]") {
    double const sin2 = 0.2312;
    auto free = [&](double T_3, double Q) { return (T_3 - Q * sin2) * (T_3 - Q * sin2) + Q * Q * sin2 * sin2; }; // g_L^2 + g_R^2
    double up = free(.5, 2. / 3.), down = free(-.5, -1. / 3.);
    CHECK_THAT(hnl::multi_hadron_spectral_function(5., hnl::Current::light), WithinAbs(1.1 * (up + down), 0.03 * (up + down))); // isoscalar part left out
    CHECK_THAT(hnl::multi_hadron_spectral_function(5., hnl::Current::strange), WithinAbs(1.1 * down, 0.01 * down));
    for (auto current : {hnl::Current::light, hnl::Current::strange}) for (double W = hnl::multi_hadron_threshold(current) + 0.06; W < 10.; W += 0.01) {
        INFO("current " << int(current) << ", W = " << W);
        auto probabilities = hnl::multi_hadron_probabilities(W, 4., current);
        CHECK_THAT(std::accumulate(probabilities.begin(), probabilities.end(), 0.), WithinAbs(1., 1e-12));
        CHECK(*std::min_element(probabilities.begin(), probabilities.end()) >= 0.);
        CHECK(hnl::multi_hadron_spectral_function(W, current) <= hnl::multi_hadron_maximum(W, current));
        CHECK(hnl::multi_hadron_spectral_function(W, current) > 0.);
    }
}

TEST_CASE("the hadrons of nu q qbar contain no state of the one-meson channels or forbidden by charge conjugation or isospin", "[multi_hadrons]") {
    for (double m_N : {1.5, 2., 3., 5.}) {
        INFO("m_N = " << m_N);
        auto light = composition(hnl::pdg::N_mu, m_N, 5000, 1, hnl::Current::light), strange = composition(hnl::pdg::N_mu, m_N, 5000, 1, hnl::Current::strange);
        for (auto state : {"1pi", "2pi", "3pi", "1pi1eta", "2eta", "1eta", "1pi1X", "1eta1X"}) {
            INFO(state);
            CHECK(light.count(state) == 0);
            CHECK(strange.count(state) == 0);
        }
        CHECK(light["4pi"] > 0.05);
        CHECK(strange["1pi2K"] > 0.1);
        CHECK(strange["4pi"] == 0.);
    }
}

TEST_CASE("states of a neutral string that belong to the rest", "[multi_hadrons]") {
    using namespace hnl::pdg;
    using hnl::string_state_allowed;
    auto const light = hnl::Current::light, strange = hnl::Current::strange;
    CHECK(!string_state_allowed({pi_0, pi_0}, light));
    CHECK(!string_state_allowed({eta, eta_prime}, light));
    CHECK(!string_state_allowed({omega, pi_0}, light)); // 4 pi
    CHECK(!string_state_allowed({omega, eta}, light)); // isospin 0
    CHECK(!string_state_allowed({omega, omega}, light));
    CHECK(string_state_allowed({omega, rho_0}, light));
    CHECK(string_state_allowed({K_star_plus, -K_star_plus}, light));
    CHECK(!string_state_allowed({phi, eta}, strange)); // its own group
    CHECK(!string_state_allowed({phi, pi_0}, strange));
    CHECK(!string_state_allowed({phi, rho_0}, strange)); // isospin 1
    CHECK(!string_state_allowed({K_plus, -K_plus}, strange));
    CHECK(string_state_allowed({phi, pi_plus, -pi_plus}, strange));
    CHECK(string_state_allowed({K_star_plus, -K_plus, pi_0}, strange));
}

TEST_CASE("the width of the neutral remainder opens smoothly and joins the quarks minus the one-meson channels", "[multi_hadrons]") {
    std::map<hnl::Current, double> last{{hnl::Current::light, 0.}, {hnl::Current::strange, 0.}};
    for (double m_N = 1.25; m_N < 2.7; m_N += 0.1) {
        Pythia8::Pythia pythia(hnl::xml_dir(), false);
        hnl::set_pythia_quiet(pythia);
        for (auto line : {"Print:quiet = on", "ProcessLevel:all = off", "ResonanceWidths:minWidth = 1E-30"}) pythia.readString(line);
        pythia.addResonancePtr(std::make_shared<hnl::NeutrinoResonance>(pythia, hnl::neutrino_coupling(1e-6), m_N, hnl::pdg::N_mu, false));
        REQUIRE(pythia.init());
        std::map<hnl::Current, double> widths;
        double pion = 0.;
        hnl::for_each(*pythia.particleData.particleDataEntryPtr(hnl::pdg::N_mu), [&](Pythia8::DecayChannel const& channel) {
            if (channel.multiplicity() == 2 && std::abs(channel.product(1)) == hnl::pdg::pi_0) pion += channel.bRatio();
            if (channel.multiplicity() != 3) return;
            auto current = hnl::multi_hadron_current({channel.product(0), channel.product(1), channel.product(2)});
            if (current && *current != hnl::Current::charged) widths[*current] += channel.bRatio();
        });
        for (auto current : {hnl::Current::light, hnl::Current::strange}) {
            // over nu pi0 in units of its width without phase space, 2 pi^2 f_pi^2 / m_N^2 of G_F^2 m_N^5 / (64 pi^3)
            double x = std::pow(pythia.particleData.m0(hnl::pdg::pi_0) / m_N, 2);
            double width = widths[current] / pion * 2. * std::pow(M_PI * 0.1302 * (1. - x) / m_N, 2);
            INFO("current " << int(current) << ", m_N = " << m_N << ": " << width << " after " << last[current]);
            CHECK(width > last[current]);
            CHECK(width < last[current] + 0.025); // the strange one jumped by 0.14 at 1.5 GeV
            if (m_N < 2.) CHECK_THAT(width, WithinAbs(hnl::multi_hadron_width(m_N, 0., current), 1e-3 * width));
            last[current] = width;
        }
    }
}

TEST_CASE("the generated hadrons of nu q qbar have the mass spectrum and the groups of the spectral functions", "[multi_hadrons]") {
    double const m_N = 2.9;
    for (auto [current, state, group] : std::vector<std::tuple<hnl::Current, std::string, std::size_t>>{{hnl::Current::light, "4pi", 0}, {hnl::Current::strange, "1pi2K", 2}}) {
        std::vector<std::pair<double, std::string>> decays;
        int const events = 40000;
        composition(hnl::pdg::N_mu, m_N, events, 1, current, &decays);
        std::vector<double> const edges{hnl::multi_hadron_threshold(current), 1.3, 1.4, 1.45, 1.55, 1.65, 1.8, 2., 2.3, m_N};
        std::size_t const bins = edges.size() - 1;
        std::vector<double> expected(bins), of_group(bins), found(bins), found_group(bins);
        double sum = 0., step = 1e-3;
        for (std::size_t bin = 0; bin < bins; ++bin) for (double W = edges[bin] + step / 2.; W < edges[bin + 1]; W += step) {
            double x = W * W / (m_N * m_N), weight = (1. - x) * (1. - x) * (1. + 2. * x) * W * hnl::multi_hadron_spectral_function(W, current);
            sum += weight;
            expected[bin] += weight;
            of_group[bin] += weight * hnl::multi_hadron_probabilities(W, 4., current)[group];
        }
        for (auto const& [W, content] : decays) for (std::size_t bin = 0; bin < bins; ++bin) if (W >= edges[bin] && W < edges[bin + 1]) {
            found[bin] += 1.;
            if (content == state) found_group[bin] += 1.;
        }
        for (std::size_t bin = 0; bin < bins; ++bin) {
            INFO("current " << int(current) << ", W = " << edges[bin] << " - " << edges[bin + 1]);
            double all = expected[bin] / sum * events, part = of_group[bin] / sum * events;
            CHECK_THAT(found[bin], WithinAbs(all, 5. * std::sqrt(all) + 0.01 * all));
            CHECK_THAT(found_group[bin], WithinAbs(part, 5. * std::sqrt(part) + 0.01 * part));
        }
    }
}

TEST_CASE("the a_1 of N -> l a_1 and nu a_1 decays into three pions; K Kbar pi is a multi-hadron group", "[multi_hadrons]") {
    // the width of the a_1 channels is that of tau -> 3 pi nu; tau -> K Kbar pi nu is 2.4 % of it (PDG 2025) and is generated
    // by the group two_kaons_pion
    for (auto [m_N, a_1] : std::vector<std::pair<double, int>>{{1.77693, hnl::pdg::a_1_plus}, {3., hnl::pdg::a_1_plus}, {3., hnl::pdg::a_1_0}}) {
        Pythia8::Pythia pythia(hnl::xml_dir(), false);
        hnl::set_pythia_quiet(pythia);
        for (auto line : {"Print:quiet = on", "ProcessLevel:all = off", "ResonanceWidths:minWidth = 1E-30", "Random:setSeed = on", "Random:seed = 7"}) pythia.readString(line);
        pythia.addResonancePtr(std::make_shared<hnl::NeutrinoResonance>(pythia, hnl::neutrino_coupling(1e-6), m_N, hnl::pdg::N_e, true));
        pythia.setDecayPtr(std::make_shared<hnl::MesonDecays>(pythia, std::vector<int>{}));
        REQUIRE(pythia.init());
        for (auto& [code, particle] : pythia.particleData) if (!hnl::is_heavy_neutral_lepton(std::abs(code)) && std::abs(code) != a_1) particle->setMayDecay(false);
        hnl::for_each(*pythia.particleData.particleDataEntryPtr(hnl::pdg::N_e), [&](Pythia8::DecayChannel& channel) {
            channel.onMode(channel.multiplicity() == 2 && std::abs(channel.product(1)) == a_1 ? 1 : 0);
        });
        int decays = 0, kaons = 0;
        for (int event = 0; event < 4000; ++event) {
            pythia.event.reset();
            pythia.event.append(hnl::pdg::N_e, 1, 0, 0, 0., 0., 0., m_N, m_N);
            REQUIRE(pythia.next());
            for (int line = 0; line < pythia.event.size(); ++line) if (pythia.event[line].idAbs() == a_1) {
                ++decays;
                auto products = pythia.event[line].daughterList();
                if (std::any_of(products.begin(), products.end(), [&](int product) { return hnl::is_K(pythia.event[product].idAbs()) || hnl::is_K_star(pythia.event[product].idAbs()); })) ++kaons;
            }
        }
        INFO("m_N = " << m_N << ", a_1 " << a_1 << ": " << kaons << " of " << decays << " decays with kaons");
        REQUIRE(decays > 3000);
        CHECK(kaons == 0);
    }
}
