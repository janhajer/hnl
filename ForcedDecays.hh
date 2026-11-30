#pragma once

#include <map>
#include <memory>
#include <vector>

#include "Pythia8/UserHooks.h"

namespace hnl {

struct MesonDecays;

// One HNL per event, weighted with its probability.
// The parents (hadrons and tau leptons with HNL channels, handled by MesonDecays) do not decay during the hadron level. At
// its end one parent of the event is picked according to the branching ratios into HNLs, BR_i, and decays into an HNL; all
// other particles handled by MesonDecays decay as in the SM, without the HNL channels. The event weight, Pythia's
// info.weight() and so also the weight of the HepMC output, is multiplied by sum_i BR_i, the probability for an HNL in
// the event to first order in the BR_i; events without parents get weight 0, which Pythia does not count as accepted
// (lowering sigmaGen accordingly). The cross section of HNLs is sigmaGen * sum(weights) / nAccepted, and the weights are
// proportional to |U|^2 as long as the BR_i are small.
// A parent from the decay of another parent is not found, since the latter has not decayed when the choice is made: b
// hadrons and their D mesons, or D_s and their tau leptons, go into separate runs (in a c run the b hadrons decay as in the
// SM and their D mesons are parents).
// The parents decay in a second pass of HadronLevel::next(), with the lifetimes of the other particles kept. Not meant
// for HadronLevel:Rescatter, Bose-Einstein effects or fragmentation weights, which the second pass would apply again;
// Particle::isFinalPartonLevel() refers to the event before the second pass.
// Usage: pythia.addUserHooksPtr(std::make_shared<ForcedDecays>(decays, parents)), with decays the MesonDecays given to
// pythia.setDecayPtr() and parents among its handled particles.
class ForcedDecays : public Pythia8::UserHooks {
public:
    ForcedDecays(std::shared_ptr<MesonDecays> decays_, std::vector<int> const& parents_);
    bool canVetoAfterHadronization() override { return true; }
    // after the fragmentation, before the decays: the parents do not decay; never vetoes
    bool doVetoAfterHadronization(Pythia8::Event const&) override;
    // one parent decays into HNLs, the others as in the SM; sets the event weight
    bool onEndHadronLevel(Pythia8::HadronLevel& hadron_level, Pythia8::Event& event) override;
    // branching ratio into HNLs (open channels; signed id, since channels can be open for the particle or antiparticle only)
    double branching_ratio(int id);
    // last event: lines of the parent that decayed into HNLs and of its HNL (0 if none), sum of the branching ratios
    int parent() const { return parent_line; }
    int hnl() const { return hnl_line; }
    double weight() const { return weight_sum; }
private:
    void init();
    std::shared_ptr<MesonDecays> decays;
    std::vector<int> parents; // |id|
    std::vector<int> held; // |id| of the parents that do not decay during the hadron level
    std::map<int, double> branching_ratios; // signed id
    bool initialised = false;
    bool inside = false; // in the second pass
    long event_counter = -1; // Pythia::next() calls: hadron-level retries within one event start from the same weight
    double base_weight = 1.;
    int parent_line = 0;
    int hnl_line = 0;
    double weight_sum = 0.;
};

}
