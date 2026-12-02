// The Pythia plugin libHNL (Plugin.cpp), loaded with Init:plugins, against the resonances set up directly.

#include <cmath>
#include <memory>
#include <string>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "Pythia8/Pythia.h"

#include "MesonDecays.hh"
#include "ResonanceWidths.hh"
#include "TauResonance.hh"
#include "id.hh"
#include "pythia.hh"

using Catch::Matchers::WithinRel;

TEST_CASE("the plugin gives B, B_s and tau the HNL channels of MesonResonance and TauResonance", "[plugin]") {
    using namespace hnl::pdg;
    Pythia8::Pythia plugin(hnl::xml_dir(), false);
    plugin.readString(std::string("Init:plugins = {") + HNL_PLUGIN + "::HNL}");
    for (auto setting : {"HNL:mass = 1.", "HNL:Ue2 = 2e-5", "HNL:Umu2 = 1e-4", "HNL:Utau2 = 3e-5", "HNL:parents = {511, 531, 15}",
                         "ProcessLevel:all = off", "Print:quiet = on"})
        plugin.readString(setting);
    REQUIRE(plugin.init());

    Pythia8::Pythia direct(hnl::xml_dir(), false);
    direct.readString("ProcessLevel:all = off");
    direct.readString("Print:quiet = on");
    direct.readString("ResonanceWidths:minWidth = 1E-30");
    auto coupling = hnl::mixing(N_tau, 2e-5, 1e-4, 3e-5);
    direct.addResonancePtr(std::make_shared<hnl::NeutrinoResonance>(direct, coupling, 1., N_tau));
    for (int id : {B_0, B_s}) direct.addResonancePtr(std::make_shared<hnl::MesonResonance>(direct, coupling, id));
    direct.addResonancePtr(std::make_shared<hnl::TauResonance>(direct, coupling));
    direct.setDecayPtr(std::make_shared<hnl::MesonDecays>(direct, std::vector<int>{B_0, B_s, tau}));
    REQUIRE(direct.init());

    for (int id : {B_0, B_s, tau, N_tau}) {
        auto const& a = *plugin.particleData.particleDataEntryPtr(id);
        auto const& b = *direct.particleData.particleDataEntryPtr(id);
        REQUIRE(a.sizeChannels() == b.sizeChannels());
        double hnl = 0.;
        for (int i = 0; i < a.sizeChannels(); ++i) {
            INFO(id << " channel " << i);
            CHECK_THAT(a.channel(i).bRatio(), WithinRel(b.channel(i).bRatio(), 1e-9));
            if (hnl::has_neutrino(a.channel(i)) && id != N_tau) hnl += a.channel(i).bRatio();
        }
        CHECK_THAT(a.mWidth(), WithinRel(b.mWidth(), 1e-9));
        if (id != N_tau) CHECK(hnl > 0.);
    }
}
