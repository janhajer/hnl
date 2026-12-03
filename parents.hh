#pragma once

// The HNL parents and the resonance that gives each of them its HNL channels. write-hepmc, b-mesons and the tests take
// both from here, so that a new parent is a parent everywhere, and tests/invariants.cpp checks every one of them.

#include <functional>
#include <memory>
#include <string>
#include <vector>

#include "Pythia8/Pythia.h"

#include "BaryonDecays.hh"
#include "ResonanceWidths.hh"
#include "TauResonance.hh"
#include "id.hh"

namespace hnl {

// the parents of one flavour: b, c, s or pi; none of them comes from the decay of another (except B_c -> B_s, rare)
inline std::vector<int> parents(std::string const& flavour) {
    using namespace pdg;
    if (flavour == "b") return {B_0, B_plus, B_s, B_c, Lambda_b, Xi_b_minus, Xi_b_0, Upsilon};
    if (flavour == "c") return {D_plus, D_0, D_s, Lambda_c, J_psi};
    if (flavour == "s") return {K_plus, K_L, K_S};
    if (flavour == "pi") return {pi_plus};
    return {};
}

// the parents of all flavours and the tau
inline std::vector<int> all_parents() {
    std::vector<int> result;
    for (auto flavour : {"b", "c", "s", "pi"}) for (int parent : parents(flavour)) result.push_back(parent);
    result.push_back(pdg::tau);
    return result;
}

// the parents whose HNL channels BaryonResonance provides
inline bool is_baryon_parent(int id) {
    using namespace pdg;
    return id == Lambda_b || id == Xi_b_minus || id == Xi_b_0 || id == Lambda_c;
}

// gives the parent its HNL channels: TauResonance, BaryonResonance or MesonResonance
inline void add_hnl_channels(Pythia8::Pythia& pythia, std::function<double (int id_heavy, int id_light)> const& coupling, int parent) {
    if (parent == pdg::tau) pythia.addResonancePtr(std::make_shared<TauResonance>(pythia, coupling));
    else if (is_baryon_parent(parent)) pythia.addResonancePtr(std::make_shared<BaryonResonance>(pythia, coupling, parent));
    else pythia.addResonancePtr(std::make_shared<MesonResonance>(pythia, coupling, parent));
}

}
