// libHNL: HNLs from meson, baryon and tau decays as a Pythia 8.3 plugin. Pythia itself is not changed; the program links
// Pythia as a shared library and loads this one with
//   Init:plugins = {libHNL.so::HNL}
// before the HNL settings, which are (defaults in brackets)
//   HNL:mass [1.]                      mass in GeV
//   HNL:Ue2, HNL:Umu2, HNL:Utau2 [0., 1e-6, 0.]   |U_alpha|^2 of its mixing with nu_e, nu_mu, nu_tau
//   HNL:parents [{511, 521, 531, 541, 5122}]      the hadrons (and 15 for tau leptons) that get HNL channels
//   HNL:majorana [on]                  Majorana or Dirac HNL
// The HNL is nu_Rtau (9900016). The parents get their HNL channels with the widths of MesonResonance, BaryonResonance and
// TauResonance and decay into them with the matrix element (MesonDecays, the decay handler of the plugin); the HNL decays
// with NeutrinoResonance. Inputs of PhysicsInputs.hh (PDG lifetimes and tau branching ratios) are set as in the examples.
// Branching ratios are those of the SM with the HNL channels added; to let every parent of a kind decay into HNLs, use
// e.g. 511:onMode = off and 511:onIfAny = 9900016, and weight the events with BR(511 -> N X).
#include <memory>
#include <vector>

#include "Pythia8/Plugins.h"
#include "Pythia8/Pythia.h"

#include "BaryonDecays.hh"
#include "MesonDecays.hh"
#include "ResonanceWidths.hh"
#include "TauResonance.hh"
#include "id.hh"

namespace hnl {

namespace {

std::vector<int> parents(Pythia8::Settings& settings) {
    auto ids = settings.mvec("HNL:parents");
    return {ids.begin(), ids.end()};
}

}

class HNLPlugin : public MesonDecays {
public:
    HNLPlugin(Pythia8::Pythia* pythia, Pythia8::Settings* settings, Pythia8::Logger*) : MesonDecays(*pythia, parents(*settings)) {
        using namespace pdg;
        auto coupling = mixing(N_tau, settings->parm("HNL:Ue2"), settings->parm("HNL:Umu2"), settings->parm("HNL:Utau2"));
        pythia->readString("ResonanceWidths:minWidth = 1E-30"); // the HNL width is tiny
        pythia->addResonancePtr(std::make_shared<NeutrinoResonance>(*pythia, coupling, settings->parm("HNL:mass"), N_tau, settings->flag("HNL:majorana")));
        for (int id : parents(*settings)) {
            if (id == tau) pythia->addResonancePtr(std::make_shared<TauResonance>(*pythia, coupling));
            else if (id == Lambda_b || id == Lambda_c || id == Xi_b_minus || id == Xi_b_0) pythia->addResonancePtr(std::make_shared<BaryonResonance>(*pythia, coupling, id));
            else pythia->addResonancePtr(std::make_shared<MesonResonance>(*pythia, coupling, id));
        }
    }
};

void register_settings(Pythia8::Settings* settings) {
    settings->addParm("HNL:mass", 1., true, false, 0., 0.);
    settings->addParm("HNL:Ue2", 0., true, true, 0., 1.);
    settings->addParm("HNL:Umu2", 1e-6, true, true, 0., 1.);
    settings->addParm("HNL:Utau2", 0., true, true, 0., 1.);
    settings->addMVec("HNL:parents", {pdg::B_0, pdg::B_plus, pdg::B_s, pdg::B_c, pdg::Lambda_b}, false, false, 0, 0);
    settings->addFlag("HNL:majorana", true);
}

}

// the plugin macros need Pythia's names unqualified and an unqualified class name
using namespace Pythia8;
using HNL = hnl::HNLPlugin;
PYTHIA8_PLUGIN_CLASS(DecayHandler, HNL, true, true, false)
PYTHIA8_PLUGIN_SETTINGS(hnl::register_settings)
PYTHIA8_PLUGIN_VERSIONS(PYTHIA_VERSION_INTEGER)
