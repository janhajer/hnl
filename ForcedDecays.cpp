#include <algorithm>
#include <cmath>

#include "Pythia8/HadronLevel.h"

#include "ForcedDecays.hh"
#include "MesonDecays.hh"
#include "pythia.hh"
#include "io.hh"

namespace hnl {

ForcedDecays::ForcedDecays(std::shared_ptr<MesonDecays> decays_, std::vector<int> const& parents_) : decays(decays_) {
    for (auto id : parents_) parents.push_back(std::abs(id));
}

// the HNL channels exist only after Pythia::init(), so this runs at the first event
void ForcedDecays::init() {
    initialised = true;
    decays->without_hnl = true; // HNLs only from the forced decay
    auto handled = decays->handledParticles();
    for (auto id : parents) {
        if (std::find(handled.begin(), handled.end(), id) == handled.end()) {
            print("ForcedDecays:", id, "is not handled by MesonDecays and is not forced");
            continue;
        }
        if (!particleDataPtr->mayDecay(id) || (branching_ratio(id) <= 0. && branching_ratio(-id) <= 0.)) continue;
        held.push_back(id);
    }
}

double ForcedDecays::branching_ratio(int id) {
    auto found = branching_ratios.find(id);
    if (found != branching_ratios.end()) return found->second;
    double ratio = 0.;
    for_each(*particleDataPtr->particleDataEntryPtr(id), [&](Pythia8::DecayChannel const& channel) {
        int mode = channel.onMode();
        if (has_neutrino(channel) && (mode == 1 || mode == (id > 0 ? 2 : 3))) ratio += channel.bRatio();
    });
    return branching_ratios[id] = ratio;
}

bool ForcedDecays::doVetoAfterHadronization(Pythia8::Event const&) {
    if (inside) return false;
    if (!initialised) init();
    for (auto id : held) particleDataPtr->mayDecay(id, false);
    return false;
}

bool ForcedDecays::onEndHadronLevel(Pythia8::HadronLevel& hadron_level, Pythia8::Event& event) {
    if (inside) return true;
    if (!initialised) init();
    auto& weights = *infoPtr->weightContainerPtr;
    long counter = infoPtr->getCounter(3);
    if (counter != event_counter) {
        event_counter = counter;
        base_weight = weights.weightNominal;
    }

    parent_line = 0;
    hnl_line = 0;
    weight_sum = 0.;
    std::vector<int> lines;
    std::vector<double> cumulative;
    for (int line = 0; line < event.size(); ++line) {
        auto const& particle = event[line];
        if (!particle.isFinal() || std::find(held.begin(), held.end(), particle.idAbs()) == held.end()) continue;
        lines.push_back(line);
        weight_sum += branching_ratio(particle.id());
        cumulative.push_back(weight_sum);
    }
    if (weight_sum > 0.) {
        double pick = weight_sum * rndmPtr->flat();
        for (std::size_t pos = 0; pos < lines.size(); ++pos) if (pick < cumulative[pos]) {
            parent_line = lines[pos];
            break;
        }
    }
    weights.setWeightNominal(base_weight * weight_sum);
    for (auto id : held) particleDataPtr->mayDecay(id, true);
    if (lines.empty()) return true;

    // second pass. HadronLevel::next() draws the lifetimes of all hadrons again: those of the particles not decayed now
    // are restored, so that decay vertices and daughter production vertices stay consistent. A failed pass (e.g.
    // ministring fragmentation of HNL decay products) is retried from the event before it, as in
    // Pythia::forceHadronLevel(); returning false would make Pythia generate a new event and bias the sample
    int size = event.size();
    std::vector<double> lifetimes(size);
    for (int line = 0; line < size; ++line) lifetimes[line] = event[line].tau();
    Pythia8::Event saved = event;
    bool success = false;
    for (int tries = 0; tries < 10 && !success; ++tries) {
        if (tries > 0) event = saved;
        decays->forced = parent_line;
        inside = true;
        success = hadron_level.next(event);
        inside = false;
        decays->forced = 0;
        decays->restore();
    }
    for (int line = 0; line < size; ++line) if (std::find(lines.begin(), lines.end(), line) == lines.end()) event[line].tau(lifetimes[line]);
    if (!success) return false;

    if (parent_line > 0) for (auto line : event[parent_line].daughterList()) if (is_heavy_neutral_lepton(event[line].idAbs())) hnl_line = line;
    return true;
}

}
