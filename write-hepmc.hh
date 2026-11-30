#pragma once

// HNLs from meson decays in inclusive pp collisions (SoftQCD:nonDiffractive) at 14 TeV, written as HepMC3 ascii.
//
// The HNL is nu_Rmu (9900014) with mass m_N, mixing |U_mu|^2 with nu_mu, and stable. The parents are the hadrons of one
// flavour (parents()). In each event one of its parents decays into an HNL (ForcedDecays): it is picked according to the
// branching ratios into HNLs of all parents of the event and decays with the matrix element of MesonDecays; all other
// hadrons decay as in the SM. A parent is only found if no parent decays into it, so the flavours are generated
// separately: b hadrons decay normally in the c run, and their D mesons are parents there. The event weight is the sum of
// these branching ratios, the probability that the event contains an HNL (for small branching ratios). Saved are events
// whose HNL has 1.4 < |eta| < 3.5.
//
// Each saved event carries the cross section [pb] of HNLs in the acceptance so far, sigma_gen * sum(weights) / (accepted
// events; Pythia does not accept events of weight 0, i.e. without parents, and lowers sigma_gen accordingly), with the
// numbers of saved and generated events; the last event has the final value. The weights and the cross
// section are proportional to |U_mu|^2 as long as the branching ratios are small, and so can be rescaled.

#include <cmath>
#include <memory>
#include <string>

#include "BaryonDecays.hh"
#include "ForcedDecays.hh"
#include "MesonDecays.hh"
#include "ResonanceWidths.hh"
#include "hepmc.hh"
#include "string.hh"
#include "pythia.hh"

namespace hnl {

namespace hepmc {

namespace {

constexpr bool debug = false;

}

// the HNL: the other two keep Pythia's mass of 500 GeV and are not produced
constexpr int hnl_id = heavy_neutral_muon;

// the parents of one flavour: b, c, s or pi; none of them comes from the decay of another (except B_c -> B_s, rare)
inline std::vector<int> parents(std::string const& flavour) {
    if (flavour == "b") return {511, 521, 531, 541, 5122, 553};
    if (flavour == "c") return {411, 421, 431, 443};
    if (flavour == "s") return {321, 130, 310};
    if (flavour == "pi") return {211};
    return {};
}

inline void write(Pythia8::Pythia& pythia, ForcedDecays const& forced, double mass, double coupling, std::string const& flavour, int events) {
    auto run_info = std::make_shared<HepMC3::GenRunInfo>();
    run_info->tools().push_back({"Pythia8", std::to_string(pythia.parm("Pythia:versionNumber")), "pp at " + std::to_string(pythia.info.eCM()) + " GeV"});
    run_info->set_weight_names(pythia.info.weightNameVector());
    run_info->add_attribute("hnl_id", std::make_shared<HepMC3::IntAttribute>(hnl_id));
    run_info->add_attribute("hnl_mass_GeV", std::make_shared<HepMC3::DoubleAttribute>(mass));
    run_info->add_attribute("hnl_U2", std::make_shared<HepMC3::DoubleAttribute>(coupling));
    run_info->add_attribute("parent_flavour", std::make_shared<HepMC3::StringAttribute>(flavour));
    run_info->add_attribute("weight", std::make_shared<HepMC3::StringAttribute>("sum of the branching ratios into HNLs of the mesons of the event"));
    HepMC3::WriterAscii file(std::to_string(mass) + "-" + flavour + ".hepmc", run_info);
    HepMC3::Pythia8ToHepMC3 converter;

    long generated = 0; // events with pythia.next() == true
    int saved = 0;
    double sum = 0.; // of the weights of the saved events
    double sum2 = 0.;
    auto cross_section = [&]() -> std::pair<double, double> { // pb
        double sigma = pythia.info.sigmaGen() * 1e9 * sum / pythia.info.nAccepted();
        double error = sum > 0. ? sigma * std::sqrt(sqr(pythia.info.sigmaErr() / pythia.info.sigmaGen()) + sum2 / sqr(sum)) : 0.;
        return {sigma, error};
    };

    while (saved < events) {
        if (!pythia.next()) continue;
        ++generated;
        int line = forced.hnl();
        if (line == 0) {
            if (debug && forced.weight() > 0.) print("no HNL after the forced decay in event", generated);
            continue;
        }
        double weight = pythia.info.weight(); // sum of the branching ratios
        double eta = std::abs(pythia.event[line].eta());
        if (!(1.4 < eta && eta < 3.5)) continue;

        ++saved;
        sum += weight;
        sum2 += sqr(weight);
        if (debug) print("saved event", saved, "of", generated, "HNL from", pythia.event[pythia.event[line].mother1()].id(), "eta", eta, "weight", weight);
        HepMC3::GenEvent event(run_info, HepMC3::Units::GEV, HepMC3::Units::MM);
        converter.fill_next_event(pythia, event); // the weights of pythia.info contain the sum of the branching ratios
        auto [sigma, error] = cross_section();
        auto cross_section_ptr = std::make_shared<HepMC3::GenCrossSection>();
        event.set_cross_section(cross_section_ptr);
        cross_section_ptr->set_cross_section(sigma, error, saved, generated);
        file.write_event(event);
    }
    file.close();

    pythia.stat();
    auto [sigma, error] = cross_section();
    print("Saved", saved, "of", generated, "events; cross section of HNLs in the acceptance", sigma, "+-", error, "pb at |U|^2 =", coupling);
}

// write-hepmc <m_N [GeV]> <|U_mu|^2> <b|c|s|pi> [events] [seed]
inline bool write_hepmc(double mass, double coupling, std::string const& flavour, int events = 1000, int seed = -1) {
    print("Generating events for HNLs with mass", mass, "GeV and |U|^2 =", coupling);
    auto mesons = parents(flavour);
    if (mesons.empty()) {
        print("Unknown parent flavour", flavour);
        return false;
    }
    Pythia8::Pythia pythia(xml_dir(), false);
    set_pythia_minimum_bias(pythia, hnl_id, mass);
    if (seed >= 0) {
        pythia.readString("Random:setSeed = on");
        pythia.readString("Random:seed = " + std::to_string(seed));
    }
    for (auto meson : mesons) {
        if (meson == 5122) pythia.addResonancePtr(std::make_shared<BaryonResonance>(pythia, neutrino_coupling(coupling), meson));
        else pythia.addResonancePtr(std::make_shared<MesonResonance>(pythia, neutrino_coupling(coupling), meson));
    }
    auto decays = std::make_shared<MesonDecays>(pythia, mesons);
    pythia.setDecayPtr(decays);
    auto forced = std::make_shared<ForcedDecays>(decays, mesons);
    pythia.addUserHooksPtr(forced);
    if (!pythia.init()) return false;

    double total = 0.;
    for (auto meson : mesons) {
        print("BR(", meson, "-> N X) =", forced->branching_ratio(meson));
        total += forced->branching_ratio(meson);
    }
    if (total <= 0.) {
        print("No meson decays into HNLs of mass", mass, "GeV");
        return false;
    }
    write(pythia, *forced, mass, coupling, flavour, events);
    return true;
}

}

}
