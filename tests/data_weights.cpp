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

TEST_CASE("data weights follow the decay chain to the b or c hadron", "[data weights]") {
    Pythia8::Pythia pythia(hnl::xml_dir(), false);
    Pythia8::Event event;
    event.init("data weights", &pythia.particleData);
    event.reset();
    auto add = [&](int id, int status, int mother, double pT = 1.) {
        return event.append(id, status, mother, 0, 0, 0, 0, 0, pT, 0., 1., std::sqrt(pT * pT + 1. + 25.), 5.);
    };
    auto B_plus = add(pdg::B_plus, -83, 0);
    auto D0_from_B = add(pdg::D_0, 91, B_plus);
    auto B0 = add(pdg::B_0, -83, 0);
    auto D_s_from_B = add(pdg::D_s, -91, B0);
    auto tau_from_B = add(pdg::tau, 91, D_s_from_B);
    auto D_s = add(pdg::D_s, -83, 0);
    auto tau_from_D_s = add(pdg::tau, 91, D_s);
    auto Lambda_b = add(pdg::Lambda_b, 83, 0, 5.);
    auto B_c = add(pdg::B_c, -83, 0);
    auto B_s_from_B_c = add(pdg::B_s, 91, B_c);
    auto K = add(pdg::K_plus, 83, 0);
    auto D_star = add(pdg::D_star_plus, -83, 0);
    auto D_plus_from_D_star = add(pdg::D_plus, 91, D_star);

    CHECK_THAT(hnl::data_weight(event, B_plus), WithinRel(0.57, 1e-12));
    CHECK_THAT(hnl::data_weight(event, D0_from_B), WithinRel(0.57, 1e-12));
    CHECK_THAT(hnl::data_weight(event, tau_from_B), WithinRel(0.57, 1e-12));
    CHECK_THAT(hnl::data_weight(event, tau_from_D_s), WithinRel(0.97, 1e-12));
    CHECK_THAT(hnl::data_weight(event, Lambda_b), WithinRel(0.57 / 0.044 * (0.0793 + std::exp(-1.022 - 0.107 * 5.)), 1e-12));
    CHECK_THAT(hnl::data_weight(event, B_s_from_B_c), WithinRel(1.5, 1e-12));
    CHECK(hnl::data_weight(event, K) == 1.);
    CHECK_THAT(hnl::data_weight(event, D_plus_from_D_star), WithinRel(0.89, 1e-12));
}
