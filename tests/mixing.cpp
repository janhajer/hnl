// An HNL mixing with several neutrinos (hnl::mixing): each partial width of its decays and of its production in meson,
// Lambda_b and tau decays is the sum over the flavours of |U_alpha|^2 times the width with that flavour alone, and for a
// single flavour the widths are those of hnl::neutrino_coupling.

#include <cmath>
#include <functional>
#include <map>
#include <memory>
#include <utility>
#include <vector>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "Pythia8/Pythia.h"

#include "BaryonDecays.hh"
#include "ResonanceWidths.hh"
#include "TauResonance.hh"
#include "id.hh"
#include "pythia.hh"

using Catch::Matchers::WithinRel;

namespace {

using Widths = std::map<std::vector<int>, double>; // decay products -> partial width [GeV]

// all channels of the HNL id_N (source = id_N), or the channels of source into id_N
Widths widths(int source, std::function<double (int, int)> const& coupling, double m_N, int id_N) {
    Pythia8::Pythia pythia(hnl::xml_dir(), false);
    hnl::set_pythia_branching_ratios(pythia);
    pythia.readString("Print:quiet = on");
    if (source == id_N) pythia.addResonancePtr(std::make_shared<hnl::NeutrinoResonance>(pythia, coupling, m_N, id_N));
    else {
        for (auto hnl : hnl::heavy_neutral_leptons()) hnl::set_pythia_stable(pythia, hnl, m_N);
        if (source == hnl::pdg::tau) pythia.addResonancePtr(std::make_shared<hnl::TauResonance>(pythia, coupling));
        else if (source == hnl::pdg::Lambda_b) pythia.addResonancePtr(std::make_shared<hnl::BaryonResonance>(pythia, coupling, source));
        else pythia.addResonancePtr(std::make_shared<hnl::MesonResonance>(pythia, coupling, source));
    }
    pythia.init();
    Widths result;
    auto const& particle = *pythia.particleData.particleDataEntryPtr(source);
    for (int i = 0; i < particle.sizeChannels(); ++i) {
        auto const& channel = particle.channel(i);
        std::vector<int> products;
        bool hnl = false;
        for (int j = 0; j < channel.multiplicity(); ++j) {
            products.push_back(channel.product(j));
            hnl = hnl || std::abs(channel.product(j)) == id_N;
        }
        if (source == id_N || hnl) result[products] += channel.bRatio() * particle.mWidth();
    }
    return result;
}

// checks the partial widths channel by channel; returns their sum
double check_equal(Widths const& result, Widths const& expected) {
    CHECK(result.size() == expected.size());
    double total = 0.;
    for (auto const& [products, width] : expected) {
        total += width;
        auto found = result.find(products);
        REQUIRE(found != result.end());
        if (width == 0.) CHECK(found->second == 0.);
        else CHECK_THAT(found->second, WithinRel(width, 1e-9));
    }
    return total;
}

int const id_N = hnl::pdg::N_tau;

// (source, m_N [GeV]): HNL decays, production in D_s, B+, B_c, Lambda_b and tau decays
std::vector<std::pair<int, double>> const cases{{id_N, 0.5}, {id_N, 1.5}, {id_N, 3.}, {id_N, 5.}, {hnl::pdg::D_s, 0.5}, {hnl::pdg::B_plus, 1.}, {hnl::pdg::B_plus, 3.}, {hnl::pdg::B_c, 2.}, {hnl::pdg::Lambda_b, 2.}, {hnl::pdg::tau, 1.}};

}

TEST_CASE("HNL widths with several mixings are sums over the flavours", "[mixing]") {
    double const U2[3] = {0.1, 0.3, 0.6};
    for (auto [source, m_N] : cases) {
        INFO("source " << source << ", m_N " << m_N);
        Widths sum;
        for (int flavour = 0; flavour < 3; ++flavour)
            for (auto const& [products, width] : widths(source, hnl::mixing(id_N, flavour == 0, flavour == 1, flavour == 2), m_N, id_N))
                sum[products] += U2[flavour] * width;
        CHECK(check_equal(widths(source, hnl::mixing(id_N, U2[0], U2[1], U2[2]), m_N, id_N), sum) > 0.);
    }
}

TEST_CASE("HNL widths with a single mixing are those of neutrino_coupling", "[mixing]") {
    double const U2 = 0.01;
    std::vector<std::pair<int, int>> const hnls{{0, hnl::pdg::N_e}, {1, hnl::pdg::N_mu}, {2, hnl::pdg::N_tau}};
    for (auto [flavour, id] : hnls) for (auto [source, m_N] : cases) {
        if (source == id_N) source = id;
        INFO("HNL " << id << ", source " << source << ", m_N " << m_N);
        check_equal(widths(source, hnl::mixing(id, U2 * (flavour == 0), U2 * (flavour == 1), U2 * (flavour == 2)), m_N, id),
                    widths(source, hnl::neutrino_coupling(U2), m_N, id));
    }
}
