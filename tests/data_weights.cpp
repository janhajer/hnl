// hnl::data_weight on hand-made event records: the weight of the weakly decaying b hadron a parent comes from, else of
// the c hadron, else 1.

#include <cmath>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "Pythia8/Pythia.h"

#include "DataWeights.hh"
#include "id.hh"
#include "pythia.hh"

using Catch::Matchers::WithinRel;
namespace pdg = hnl::pdg;

TEST_CASE("data weights follow the decay chain to the b or c hadron, with its pT and |y|", "[data weights]") {
    Pythia8::Pythia pythia(hnl::xml_dir(), false);
    Pythia8::Event event;
    event.init("data weights", &pythia.particleData);
    event.reset();
    auto add = [&](int id, int status, int mother, double pT, double y) {
        double m = pythia.particleData.m0(id), mT = std::sqrt(m * m + pT * pT);
        return event.append(id, status, mother, 0, 0, 0, 0, 0, pT, 0., mT * std::sinh(y), mT * std::cosh(y), m);
    };
    // at bin centres the weight is that of the bin: 1 / (Pythia / data)
    auto B_plus = add(pdg::B_plus, -83, 0, 3., 3.25);
    auto D0_from_B = add(pdg::D_0, 91, B_plus, 1., 0.);
    auto B0 = add(pdg::B_0, -83, 0, 3., -3.25);
    auto D_s_from_B = add(pdg::D_s, -91, B0, 1., 0.);
    auto tau_from_B = add(pdg::tau, 91, D_s_from_B, 1., 0.);
    auto D_s = add(pdg::D_s, -83, 0, 2.5, 2.75);
    auto tau_from_D_s = add(pdg::tau, 91, D_s, 1., 0.);
    auto Lambda_b = add(pdg::Lambda_b, 83, 0, 5., 2.75);
    auto B_c = add(pdg::B_c, -83, 0, 1., 4.25);
    auto B_s_from_B_c = add(pdg::B_s, 91, B_c, 1., 0.);
    auto K = add(pdg::K_plus, 83, 0, 1., 0.);
    auto D_star = add(pdg::D_star_plus, -83, 0, 3.5, 3.75);
    auto D_plus_from_D_star = add(pdg::D_plus, 91, D_star, 3.5, 3.75);
    auto B_central = add(pdg::B_plus, 83, 0, 20.5, 0.5);
    auto Lambda_c_central = add(pdg::Lambda_c, 83, 0, 2., 0.1);
    auto Lambda_c_forward = add(pdg::Lambda_c, 83, 0, 2., 3.);

    CHECK_THAT(hnl::data_weight(event, B_plus), WithinRel(1. / 1.41, 1e-12)); // LHCb B+-: Pythia / data 1.41 at 2-4 GeV, 3 < y < 3.5
    CHECK_THAT(hnl::data_weight(event, D0_from_B), WithinRel(1. / 1.41, 1e-12));
    CHECK_THAT(hnl::data_weight(event, tau_from_B), WithinRel(1. / 1.41, 1e-12));
    CHECK_THAT(hnl::data_weight(event, tau_from_D_s), WithinRel(1.110, 1e-12)); // LHCb D_s at 2-3 GeV, 2.5 < y < 3
    CHECK_THAT(hnl::data_weight(event, Lambda_b), WithinRel(1. / 1.57 / 0.044 * (0.0793 + std::exp(-1.022 - 0.107 * 5.)), 1e-12));
    CHECK_THAT(hnl::data_weight(event, B_s_from_B_c), WithinRel(1. / 1.90 * 1.5 / 0.57, 1e-12));
    CHECK(hnl::data_weight(event, K) == 1.);
    CHECK_THAT(hnl::data_weight(event, D_plus_from_D_star), WithinRel(0.653, 1e-12));
    CHECK_THAT(hnl::data_weight(event, B_central), WithinRel(1. / 1.41, 1e-12)); // CMS B+ at 17-24 GeV
    CHECK_THAT(hnl::data_weight(event, Lambda_c_central), WithinRel(7.3, 1e-12));
    CHECK_THAT(hnl::data_weight(event, Lambda_c_forward), WithinRel(1.8, 1e-12));
}

TEST_CASE("data weights are continuous and constant beyond the measured range", "[data weights]") {
    Pythia8::Pythia pythia(hnl::xml_dir(), false);
    Pythia8::Event event;
    event.init("data weights", &pythia.particleData);
    auto weight = [&](int id, double pT, double y) {
        event.reset();
        double m = pythia.particleData.m0(id), mT = std::sqrt(m * m + pT * pT);
        int line = event.append(id, 83, 0, 0, 0, 0, 0, 0, pT, 0., mT * std::sinh(y), mT * std::cosh(y), m);
        return hnl::data_weight(event, line);
    };
    for (double y : {0.3, 1.9, 2.0, 2.5, 3.6, 4.4}) for (double pT : {0.7, 6., 9.9, 10., 16.9, 39.}) {
        INFO("pT " << pT << " y " << y);
        CHECK_THAT(weight(pdg::B_plus, pT * 1.0001, y * 1.0001), WithinRel(weight(pdg::B_plus, pT, y), 1e-3));
        CHECK_THAT(weight(pdg::D_0, pT * 1.0001, y * 1.0001), WithinRel(weight(pdg::D_0, pT, y), 1e-3));
    }
    CHECK(weight(pdg::B_plus, 0.1, 6.) == weight(pdg::B_plus, 0.5, 7.)); // below the first pT centre, above the last |y| centre
    CHECK(weight(pdg::B_plus, 3., 5.) == weight(pdg::B_plus, 3., -5.));
}
