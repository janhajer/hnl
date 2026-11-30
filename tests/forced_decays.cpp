// ForcedDecays in inclusive pp collisions with D mesons as parents (m_N = 1 GeV, |U_mu|^2 = 1): one HNL in each event with
// parents, from the picked parent; the event weight is the sum of the branching ratios of the parents of the event; decay
// vertices agree with the production vertices of the decay products, also for the particles that decayed before the
// forced decays.

#include <algorithm>
#include <cmath>
#include <memory>
#include <vector>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "Pythia8/Pythia.h"

#include "ForcedDecays.hh"
#include "MesonDecays.hh"
#include "ResonanceWidths.hh"
#include "pythia.hh"

using Catch::Matchers::WithinRel;

TEST_CASE("ForcedDecays: one HNL per event, weight and vertices", "[forced]") {
    std::vector<int> const parents{411, 421, 431};
    Pythia8::Pythia pythia(hnl::xml_dir(), false);
    hnl::set_pythia_minimum_bias(pythia, hnl::heavy_neutral_muon, 1.);
    hnl::set_pythia_init_quiet(pythia);
    pythia.readString("Random:setSeed = on");
    pythia.readString("Random:seed = 12345");
    for (auto id : parents) pythia.addResonancePtr(std::make_shared<hnl::MesonResonance>(pythia, hnl::neutrino_coupling(1.), id));
    auto decays = std::make_shared<hnl::MesonDecays>(pythia, parents);
    pythia.setDecayPtr(decays);
    auto forced = std::make_shared<hnl::ForcedDecays>(decays, parents);
    pythia.addUserHooksPtr(forced);
    REQUIRE(pythia.init());

    int with_hnl = 0, bad_weight = 0, bad_hnl = 0, bad_vertex = 0;
    for (int number = 0; number < 400; ++number) {
        if (!pythia.next()) continue;
        auto const& event = pythia.event;
        double sum = 0.;
        int hnls = 0;
        for (int line = 0; line < event.size(); ++line) {
            auto const& particle = event[line];
            if (std::find(parents.begin(), parents.end(), particle.idAbs()) != parents.end()) sum += forced->branching_ratio(particle.id());
            if (particle.idAbs() == hnl::heavy_neutral_muon) {
                ++hnls;
                if (line != forced->hnl() || particle.mother1() != forced->parent()) ++bad_hnl;
            }
            if (particle.statusAbs() == 91) {
                auto const& mother = event[particle.mother1()];
                auto difference = particle.vProd() - mother.vDec();
                double scale = 1. + std::abs(mother.vDec().e());
                if (std::max({std::abs(difference.px()), std::abs(difference.py()), std::abs(difference.pz()), std::abs(difference.e())}) > 1e-9 * scale) ++bad_vertex;
            }
        }
        if (std::abs(pythia.info.weight() - sum) > 1e-12 * (1. + sum)) ++bad_weight;
        if (hnls != (sum > 0. ? 1 : 0)) ++bad_hnl;
        if (hnls > 0) ++with_hnl;
    }
    CHECK(with_hnl > 20);
    CHECK(bad_weight == 0);
    CHECK(bad_hnl == 0);
    CHECK(bad_vertex == 0);
}
