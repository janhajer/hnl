#include "pythia.hh"

#include "PhysicsInputs.hh"
#include "ResonanceWidths.hh"
#include "ExcitedCharm.hh"
#include "id.hh"
#include "util/io.hh"
#include "util/string.hh"

namespace hnl {

namespace {

const bool debug = false;

// the quark and antiquark flavours of a meson; eta and eta' as u sbar
std::pair<int, int> quarks(int meson) {
    using namespace pdg;
    switch (meson) {
        case pi_plus : return {up, down};
        case K_plus : return {up, strange};
        case D_plus : return {charm, down};
        case D_s : return {charm, strange};
        case B_plus : return {up, bottom};
        case B_c : return {charm, bottom};
        case pi_0 : return {down, down};
        case eta : return {up, strange};
        case eta_prime : return {up, strange};
        case eta_c : return {charm, charm};

        case K_0 : return {down, strange};
        case B_0 : return {down, bottom};
        case D_0 : return {charm, up};
        case rho_0 : return {up, up};
        case B_s : return {bottom, strange};
        case rho_plus : return {up, down};
        case K_L : return {down, strange};
        case K_S : return {down, strange};
        case Upsilon : return {bottom, bottom};
        case K_star_0 : return {strange, down};
        case K_star_plus : return {strange, up};
        case D_star_plus : return {charm, down};
        case D_star_0 : return {charm, up};
        case D_s_star : return {charm, strange};
        case J_psi : return {charm, charm};
        case phi : return {strange, strange};
        case B_star_0 : return {down, bottom};
        case B_s_star : return {bottom, strange};
        case D_0_star_plus : case D_1_prime_plus : case D_1_plus : case D_2_star_plus : return {charm, down};
        case D_0_star_0 : case D_1_prime_0 : case D_1_0 : case D_2_star_0 : return {charm, up};
        case D_s0_star : case D_s1_prime : case D_s1 : case D_s2_star : return {charm, strange};
        default : warn("meson ", meson, " not known", "quarks");
    }
    return {top, top};
}

// the up- and down-type quarks of the charged current that makes a meson
std::pair<int, int> current_of(int meson) {
    using namespace pdg;
    switch (meson) {
        case pi_plus : case rho_plus : case a_1_plus : return {up, down};
        case K_plus : case K_star_plus : return {up, strange};
        case D_plus : case D_star_plus : return {charm, down};
        case D_s : case D_s_star : return {charm, strange};
        case B_plus : return {up, bottom};
        case B_c : return {charm, bottom};
        default : warn("no charged current for meson", meson);
    }
    return {0, 0};
}

}

bool MesonResonance::can_two_body() {
    if (is_vector_quarkonium(idRes)) return true;
    if (idRes == pdg::D_s) return true;
    auto qs = quarks(idRes);
    return (is_down_type(qs.first) && is_up_type(qs.second)) || (is_up_type(qs.first) && is_down_type(qs.second));
}

bool MesonResonance::can_three_body(int meson) {
    using namespace pdg;
    if (meson == J_psi || meson == eta_c) return idRes == B_c;
    if (meson == B_0 || meson == B_star_0 || meson == B_s || meson == B_s_star) return idRes == B_c; // B_c -> B(*)0, B_s(*)0 (c -> d, s)
    if (idRes == B_c) return meson == D_0 || meson == D_star_0; // B_c -> D(*)0 (bbar -> ubar)
    if (idRes == meson) return false;
    if (is_excited_charm(meson)) { // B -> D**, B_s -> D_s** (b -> c)
        auto qs = quarks(meson);
        return (idRes == B_0 && qs.second == down) || (idRes == B_plus && qs.second == up) || (idRes == B_s && qs.second == strange);
    }
    if (is_vector_quarkonium(idRes) || idRes == pi_plus) return false; // pi+ -> pi0 l N: 4.6 MeV of phase space
    if (idRes == K_L || idRes == K_S) return meson == pi_plus; // only K -> pi
    if (idRes == D_plus && (meson == rho_plus || meson == D_0)) return false; // D+ -> D0: 4.8 MeV, no form factors
    if (idRes == D_s && meson == K_star_plus) return false;
    if (idRes == D_s && meson == D_0) return false;
    if (is_eta(meson)) return idRes == D_plus || idRes == D_s || idRes == B_plus; // d dbar, s sbar, u ubar content
    if (meson == omega) return idRes == D_plus || idRes == B_plus; // D+, B+ -> omega
    if (meson == phi) return idRes == D_s; // D_s -> phi
    if (idRes == D_plus && meson == rho_0) return true; // D+ -> rho0 (d dbar)
    if (idRes == B_0 && meson == K_star_0) return false;
    if (idRes == B_plus && meson == K_star_plus) return false;
    if (idRes == B_plus && meson == pi_0) return true;
    if (idRes == K_plus && meson == pi_0) return true;
    if (particleDataPtr->chargeType(idRes) == particleDataPtr->chargeType(meson)) return false;
    if (particleDataPtr->m0(idRes) < particleDataPtr->m0(meson)) return false;
    auto qs_1 = quarks(idRes);
    auto qs_2 = quarks(meson);
    return qs_1.first == qs_2.first || qs_1.first == qs_2.second || qs_1.second == qs_2.second || qs_1.second == qs_2.first;
}

MesonResonance::MesonResonance(Pythia8::Pythia& pythia, std::function<double (int id_heavy, int id_light)> const& neutrino_coupling_, int id_from) :
    neutrino_coupling(neutrino_coupling_) {
    set_physics_inputs(pythia);
    if (debug) print("Meson Resonance for", id_from);
    initBasic(id_from);
    particlePtr = pythia.particleData.particleDataEntryPtr(idRes);
    tau0_sm = particlePtr->tau0();
    width_sm = particlePtr->mWidth();
}

bool MesonResonance::init(Pythia8::Info* infoPtrIn) {
    sum = 0.;
    if (!ResonanceWidths::init(infoPtrIn)) return false;
    // Pythia lists some decays separately for particle and antiparticle (onMode 2 and 3) and init() adds up all channels.
    // Width: SM plus HNL channels. Branching ratios: the channels open for the particle add up to one, as in Pythia.
    double width = (tau0_sm > 0. ? tau_to_Gamma(tau0_sm) : width_sm) + sum;
    particlePtr->rescaleBR(particlePtr->mWidth() / width);
    particlePtr->setMWidth(width, false);
    particlePtr->setTau0(Gamma_to_tau(width));
    return true;
}

bool MesonResonance::initBSM() {
    if (debug) print("initBSM");
    if (idRes == pdg::K_0) warn("do not use", pdg::K_0);
    particlePtr->setTau0(tau0_sm); // the previous init() has changed them
    particlePtr->setMWidth(width_sm);
    if (particlePtr->mWidth() == 0. || particlePtr->tau0() > 0.) particlePtr->setMWidth(tau_to_Gamma(particlePtr->tau0()));
    else if (particlePtr->mWidth() > 0. || particlePtr->tau0() == 0.) particlePtr->setTau0(Gamma_to_tau(particlePtr->mWidth()));
    else warn("that was unexpectet");
    if (debug) print("Particle", idRes, particlePtr->name(), "mass", particlePtr->m0(), "tau", particlePtr->tau0(), particlePtr->mWidth());
    particlePtr->setIsResonance(false);
    particlePtr->setMayDecay(true);
    return true;
}

void MesonResonance::add_two_body() {
    if (!can_two_body()) return;
    // J/psi and Upsilon -> N nubar and N nu through the neutral current (either neutrino line can be the HNL), charged
    // mesons -> N l+
    if (is_vector_quarkonium(idRes)) {
        for (auto neutrino : heavy_neutral_leptons()) for (auto lepton : charge_leptons()) {
            particlePtr->addChannel(1, 0., 0, neutrino, -neutrino_of(lepton));
            particlePtr->addChannel(1, 0., 0, neutrino, neutrino_of(lepton));
        }
        return;
    }
    for (auto neutrino : heavy_neutral_leptons()) for (auto lepton : charge_leptons()) particlePtr->addChannel(1, 0., 0, neutrino, -lepton);
}

void MesonResonance::add_three_body(int meson) {
    if (!can_three_body(meson)) return;
    // positive mesons decay via W+, e.g. B+ -> anti-D0 l+ N; but D_s+ -> K0 l+ N and K*0 l+ N (d sbar), and B_c+ -> B_s0, B0
    // (c -> s, d) and D0 (bbar -> ubar) l+ N
    using namespace pdg;
    if (particleDataPtr->hasAnti(meson) && idRes != B_c && !(idRes == D_s && (meson == K_0 || meson == K_star_0))) meson = -meson;
    for (auto neutrino : heavy_neutral_leptons()) for (auto lepton : charge_leptons()) {
        particlePtr->addChannel(1, 0., 0, neutrino, - lepton, meson);
        // K_L, K_S = (K0 -+ Kbar0) / sqrt(2) decay equally into pi- l+ N and pi+ l- N
        if (!particleDataPtr->hasAnti(idRes)) particlePtr->addChannel(1, 0., 0, neutrino, lepton, particleDataPtr->hasAnti(meson) ? -meson : meson);
    }
}

std::vector<int> MesonResonance::mesons() {
    using namespace pdg;
    return {pi_0, pi_plus, K_0, K_plus, D_plus, D_0, D_s, rho_0, rho_plus, K_star_0, K_star_plus, D_star_plus, D_star_0, D_s_star, eta, eta_c, J_psi, eta_prime, omega, phi, B_0, B_star_0, B_s, B_s_star,
            D_0_star_plus, D_0_star_0, D_1_prime_plus, D_1_prime_0, D_1_plus, D_1_0, D_2_star_plus, D_2_star_0, D_s0_star, D_s1_prime, D_s1, D_s2_star};
}

bool MesonResonance::allowCalc() {
    if (debug) print("allowCalc");
//     particlePtr->clearChannels();
    if (channels_added) return true; // init() runs twice: in the constructor and in pythia.init()
    add_two_body();
    for (auto meson : mesons()) add_three_body(meson);
    channels_added = true;
    return true;
    return false;
}

void MesonResonance::initConstants() {
    if (debug) print("initConstants");
    three_body_width.set_pointers(particleDataPtr);
}

// Decay constants [GeV] in the conventions of 1805.08567 (appendix C, tables 8 and 9): f of the pseudoscalars,
// g_V = f_V m_V [GeV^2] of the vectors; neutral mesons with the normalisation of its eq. (B.32).
double decay_constant(int id) {
    using namespace pdg;
    switch (id) {
        case pi_plus : return 0.1302; // FLAG 2024 (arXiv:2411.04268), eq. (79)
        case K_plus : return 0.1557; // FLAG 2024, eq. (80), N_f = 2+1+1
        case D_plus : return 0.2120; // FLAG 2024, eq. (129)
        case D_s : return 0.2499; // FLAG 2024, eq. (130)
        case B_plus : return 0.1894; // f_B+ of FNAL/MILC 17 in FLAG 2024, table 33; the isospin average is 0.1900
        case B_c : return 0.427; // HPQCD, arXiv:1207.0994, eq. (16); 0.434(15) of arXiv:1503.05762 agrees
        case pi_0 : return 0.1302; // f_pi+
        case eta : return 0.0817; // 1805.08567, eq. (C.11), from the eta-eta' mixing of its refs. [51, 53]
        case eta_prime : return -0.0947; // 1805.08567, eq. (C.12)
        case eta_c : return 0.2815; // f_eta_c = 398.1 MeV (HPQCD, arXiv:2005.01845, eq. (30)) / sqrt(2), as eq. (C.13)
        case rho_plus : return 0.162; // 1805.08567, appendix C.1.3, from BR(tau -> rho nu)
        case D_star_plus : return 0.4493; // f_D* = 223.5 MeV (ETMC, arXiv:1707.04529, eq. (17)) times m_D*+ = 2.01026 GeV
        case D_s_star : return 0.5678; // f_D_s* = 268.8 MeV (ETMC, arXiv:1707.04529, eq. (17)) times m_D_s*+ = 2.1122 GeV
        case rho_0 : return 0.162; // as rho+
        case omega : return 0.153; // 1805.08567, table 9
        case phi : return 0.234; // 1805.08567, table 9
        case J_psi : return 1.29; // 1805.08567, table 9; HPQCD f_J/psi = 410.4 MeV (arXiv:2005.01845) gives 1.271
        // not in 1805.08567; from tau decays with the l V formula (eq. 40) and Pythia's CKM, as g_rho there, with the
        // tau branching ratios of PDG 2025:
        case K_star_plus : return 0.1795; // BR(tau -> K* nu) / BR(tau -> pi nu) = 1.20 / 10.82 %
        case a_1_plus : return 0.2839; // BR(tau -> 3 pi nu, ex. K0) / BR(tau -> pi nu) = (9.02 + 9.26) / 10.82 %, m_a1 = 1.23 GeV
        case a_1_0 : return 0.2839;
        default : warn("decay_constant for meson", id, "not known");
    }
    return 0.;
}

// kappa of <0|J^Z|V> = kappa g_V / sqrt(2) eps (1805.08567): sqrt(2) sum_q c_q (T3_q - 2 Q_q sin^2 theta_W), with the quark
// content c_q of rho0, omega = (u ubar -+ d dbar) / sqrt(2), phi = s sbar, J/psi = c cbar, for which the g_V of 1805.08567
// are the standard decay constants (f m). This gives its kappa for rho0; its table has 2x (omega) and sqrt(2)x (phi, J/psi)
// these values. J/psi -> nu nubar in MesonResonance uses the same (1 - 8/3 sin^2 theta_W) / 2.
double NeutrinoResonance::correction_factor(int id) {
    using namespace pdg;
    switch (id) {
        case rho_0 : return 1 - 2 * coupSMPtr->sin2thetaW();
        case omega : return coupSMPtr->sin2thetaW() * 2 / 3;
        case phi : return (1 - coupSMPtr->sin2thetaW() * 4 / 3) / M_SQRT2;
        case J_psi : return (1 - coupSMPtr->sin2thetaW() * 8 / 3) / M_SQRT2;
        case a_1_0 : return 1; // isovector axial current without electromagnetic part (appendix C of 1805.08567)
        default : warn("correction_factor for meson", id, "not known");
    }
    return 0.;
}

double clebsch_gordan_2(int id_from, int id_to) {
    using namespace pdg;
    if (id_from == K_L || id_from == K_S) return .5; // half the rate in each of the two charge channels
    return id_to == pi_0 || id_to == rho_0 || id_to == omega ? .5 : 1; // eta and eta' have their u ubar content in the form factor
}

double MesonResonance::CKM2(int id) {
    auto [up, down] = current_of(id);
    return coupSMPtr->V2CKMid(up, down);
}

auto get_up_type(std::array<int, 4> const& quarks) {
    std::map<int, int> map;
    for (auto quark : quarks) if (is_up_type(quark)) ++map[quark];
    for (auto pair : map) if (pair.second == 1 || pair.second == 3) return pair.first;
    warn("up type", "do not end up here", quarks);
    return int(pdg::top);
}

auto get_down_type(std::array<int, 4> const& quarks) {
    std::map<int, int> map;
    for (auto quark : quarks) if (is_down_type(quark)) ++map[quark];
    for (auto pair : map) if (pair.second == 1 || pair.second == 3) return pair.first;
    warn("no result for", quarks);
    return int(pdg::top);
}

double MesonResonance::CKM2(int id_1, int id_2) {
    using namespace pdg;
    if (id_1 == D_s && is_eta(id_2)) return coupSMPtr->V2CKMid(charm, strange); // the s sbar content is in the form factor
    if (id_1 == D_plus && (is_eta(id_2) || id_2 == omega)) return coupSMPtr->V2CKMid(charm, down);
    if (id_1 == B_plus && (is_eta(id_2) || id_2 == omega)) return coupSMPtr->V2CKMid(up, bottom);
    auto pair_1 = quarks(id_1);
    auto pair_2 = quarks(id_2);
    auto up_quark = get_up_type({pair_1.first, pair_1.second, pair_2.first, pair_2.second});
    auto down_quark = get_down_type({pair_1.first, pair_1.second, pair_2.first, pair_2.second});

    if (debug) print("In", idRes, id1Abs, id2Abs, id3Abs, "take CKM", up_quark, down_quark);
    return coupSMPtr->V2CKMid(up_quark, down_quark);
}

void MesonResonance::calcPreFac(bool) {
    if (debug) print("calcPreFac");
}

namespace {

double lambda(double a, double b, double c) {
    auto res = sqr(a) + sqr(b) + sqr(c) - 2. * a * b - 2. * a * c - 2. * b * c;
    if (res < 0) warn("lambda is neg");
    return res;
}

}

// branching ratio of the SM channel V -> e+ e-
double electron_branching_ratio(Pythia8::ParticleDataEntry& particle) {
    double result = 0.;
    for_each(particle, [&result](Pythia8::DecayChannel const& channel) {
        if (channel.multiplicity() == 2 && channel.product(0) == pdg::electron && channel.product(1) == -pdg::electron) result = channel.bRatio();
    });
    if (result == 0.) warn("no e+ e- channel for", particle.id());
    return result;
}

void MesonResonance::calcWidth(bool test) {
    if (debug) print("calcWidth", idRes, id1Abs, id2Abs, id3Abs, "with mass", particleDataPtr->m0(id1Abs));
    if (debug) print("multiplicity", mult);
    if (!has_neutrino(particlePtr->channel(iChannel))) { // SM channel, keeps its meMode
        widNow = GammaRes * particlePtr->channel(iChannel).bRatio();
        return;
    }
    auto id_lep = mult == 2 ? id2Abs : id3Abs;
    auto id_light = is_light_neutrino(id_lep) ? id_lep : neutrino_of(id_lep); // the light neutrino of the mixing
    preFac = neutrino_coupling(id1Abs, id_light) * sqr(coupSMPtr->GF()) * Pythia8::pow3(mHat) / 8. / M_PI;
    if (debug) print("preFac", preFac, neutrino_coupling(id1Abs, id_light), sqr(coupSMPtr->GF()), Pythia8::pow3(mHat));
    widNow = 0.;
    if (preFac <= 0.) {
        if (debug) print("zero prefactor", idRes, id1Abs, id2Abs, id3Abs);
        particlePtr->setHasChanged(sum > 0.);
        return;
    }
    if (!is_heavy_neutral_lepton(id1Abs)) {
        print(test, "The first particle should be a neutrino", idRes, id1Abs, id2Abs, id3Abs);
        particlePtr->setHasChanged(sum > 0.);
        return;
    }
    if (mHat < mf1 + mf2 + (mult == 2 ? 0 : mf3)) {
        if (debug) print("no phase space", idRes, "to", id1Abs, id2Abs, id3Abs, "mass", mHat,  mf1, mf2, mf3, "sum", mf1 + mf2 + mf3, mf1 + mf2);
        particlePtr->setHasChanged(sum > 0.);
        return;
    }
    switch (mult) {
        case 2 :
            if (is_heavy_neutral_lepton(id1Abs) && is_lepton(id2Abs)) {
                if (is_vector_quarkonium(idRes)) {
                    // V -> N nubar_alpha and V -> N nu_alpha, each |U_alpha|^2 Gamma(V -> nu_alpha nubar_alpha) times
                    // (1 - x)^2 (1 + x/2), x = m_N^2 / m_V^2, of a vector decaying through V-A into a massive and a massless
                    // fermion. The neutral current gives Gamma(V -> nu nubar) / Gamma(V -> e+ e-) = 9/256 ... per flavour; eq.
                    // (D.1) of 1805.08567 has 27/256, the sum over the three flavours.
                    preFac *= sqr(1. - mr1) * (1. + mr1 / 2.);
                    preFac *= 9. * mHat / 8. / M_PI / sqr(coupSMPtr->alphaEM(sqr(mHat)));
                    auto term = 4. / 3. * coupSMPtr->sin2thetaW();
                    preFac *= idRes == pdg::J_psi ? sqr(1. - 2 * term) / 4. : sqr(1. - term);
                    widNow = preFac * electron_branching_ratio(*particlePtr) * particlePtr->mWidth();
                } else {
                    preFac *= (mr1 + mr2 - sqr(mr2 - mr1)) * std::sqrt(lambda(1., mr1, mr2));
                    preFac *= CKM2(idRes);
                    widNow = preFac * sqr(decay_constant(idRes));
                }
            } else warn("Two-body for", id1Abs, "and", id2Abs, "not implemented");
            break;
        case 3 :
            if (is_heavy_neutral_lepton(id1Abs) && is_lepton(id3Abs) && is_excited_charm(id2Abs)) {
                // Gamma = G_F^2 |V|^2 |U|^2 / (128 pi^3 m^3) times the integral of |M|^2 / (4 G_F^2 |V|^2 |U|^2)
                widNow = preFac / 16. / sqr(M_PI) / Pythia8::pow6(mHat) * CKM2(idRes, id2Abs) * excited_charm_width_integral(id2Abs, mHat, mf2, mf3, mf1);
            } else if (is_heavy_neutral_lepton(id1Abs) && is_lepton(id3Abs) && id2Abs > 20) {
                preFac *= sqr(mHat) / 8. / sqr(M_PI) * clebsch_gordan_2(idRes, id2Abs) * CKM2(idRes, id2Abs);
                if (is_vector_meson(id2Abs)) preFac *= sqr(mHat) / sqr(mf2);
                if (debug) print("preFac", preFac);
                widNow = preFac * three_body_width.get_width(idRes, id1Abs, id2Abs, id3Abs);
            } else warn("Three-body for", id1Abs, ",", id2Abs, ", and", id3Abs, "not implemented");
            break;
        default : warn("multiplicity", mult, "not implemented");
    }
    sum += widNow;
//     particlePtr->setHasChanged(sum > 0.);
    if (debug) print("Calculated", widNow, "for", idRes, "to", id2Abs, "and", id1Abs, "and", id3Abs, "with", preFac, "compare to", tau_to_Gamma(particlePtr->tau0()), particlePtr->mWidth(), sum);
}

Pythia8::ParticleDataEntry & MesonResonance::calculate_widths() {
    if (debug) print("calculate widths");
    initBSM();
    allowCalc();
    initConstants();
    calcPreFac();
    mHat = particlePtr->m0();
    double widTot = 0.;
    for (iChannel = 0; iChannel < particlePtr->sizeChannels(); ++iChannel) {
        mult = particlePtr->channel(iChannel).multiplicity();
        calcWidth();
        print("Current width", widNow, "for", idRes, "to", id2Abs, "and", id1Abs, "and", id3Abs, "<------------");
        widTot += widNow;
        particlePtr->channel(iChannel).bRatio(widNow);
    }
    particlePtr->setMWidth(widTot, false);
    particlePtr->setTau0(Gamma_to_tau(widTot));
    particlePtr->rescaleBR();
    return *particlePtr;
}

NeutrinoResonance::NeutrinoResonance(Pythia8::Pythia& pythia, std::function<double (int id_heavy, int id_light)> const& coupling, double mass, int id, bool majorana_) :
    neutrino_coupling(coupling), majorana(majorana_) {
    set_physics_inputs(pythia);
    if (debug) print("NeutrinoResonance", id);
    initBasic(id);
    particlePtr = pythia.particleData.particleDataEntryPtr(idRes);
    particlePtr->setM0(mass);
    particlePtr->setMMin(mass / 2);
    particlePtr->setMMax(mass * 2);
    if (debug) print("Particle", idRes, particlePtr->name(), "mass", particlePtr->m0(), "tau", particlePtr->tau0(), particlePtr->mWidth());
}

bool NeutrinoResonance::init(Pythia8::Info* infoPtrIn) {
    if (particlePtr->m0() >= MASSMIN) return ResonanceWidths::init(infoPtrIn);
    // the pointers that ResonanceWidths::init() would set before it rejects the mass
    infoPtr = infoPtrIn;
    settingsPtr = infoPtr->settingsPtr;
    particleDataPtr = infoPtr->particleDataPtr;
    loggerPtr = infoPtr->loggerPtr;
    coupSMPtr = infoPtr->coupSMPtr;
    coupSUSYPtr = infoPtr->coupSUSYPtr;
    calculate_widths();
    return true;
}

bool NeutrinoResonance::initBSM() {
    if (debug) print("initBSM");
    particlePtr->setIsResonance(false);
    particlePtr->setMayDecay(true);
    return true;
}

// HNL decays (1805.08567, section 3). Leptons as there. Hadrons (rewritten 24 Nov 2026):
// - one meson at all masses, with the single-meson widths of section 3.2: l- P+ (pi, K, D, D_s, B, B_c),
//   l- V+ (rho, K*, D*, D_s*, a_1), nu P0 (pi0, eta, eta', eta_c), nu V0 (rho0, omega, phi, J/psi, a_1^0);
// - for each quark current, the remainder of the inclusive width (quarks times 1 + Delta_QCD) over the one-meson
//   widths of that current, if positive and if the hadronic system can be heavier than the lightest states the
//   mesons above do not cover. The q qbar' pair is colour connected and fragments in Pythia's hadron level: meMode 94
//   (V-A, products in the order dbar u l-) for the charged current, 93 for the neutral one.
// At m_tau this reproduces tau decays: pi, rho and a_1 give 89% of the non-strange hadronic width, the remainder the rest.

namespace {

const double alpha_s_mZ = 0.118;

bool spin_one(int id) {
    return id % 10 == 3;
}

// the charged mesons with a decay constant
std::vector<int> charged_current_mesons() {
    using namespace pdg;
    return {pi_plus, rho_plus, a_1_plus, K_plus, K_star_plus, D_plus, D_star_plus, D_s, D_s_star, B_plus, B_c};
}

// the charged mesons made by the current of the quarks up and down
std::vector<int> charged_current_mesons(int up, int down) {
    std::vector<int> result;
    for (auto meson : charged_current_mesons()) if (current_of(meson) == std::make_pair(up, down)) result.push_back(meson);
    return result;
}

// neutral-current mesons of a quark flavour; u ubar and d dbar share the light ones (listed under d)
std::vector<int> neutral_current_mesons(int quark) {
    using namespace pdg;
    switch (quark) {
        case down : return {pi_0, eta, eta_prime, rho_0, omega, a_1_0};
        case strange : return {phi};
        case charm : return {eta_c, J_psi};
        default : return {};
    }
}

// all neutral-current mesons
std::vector<int> neutral_current_mesons() {
    std::vector<int> result;
    for (auto quark : {pdg::down, pdg::strange, pdg::charm}) for (auto meson : neutral_current_mesons(quark)) result.push_back(meson);
    return result;
}

// The quark currents of HNL decays, without the top, which does not hadronise: the {up, down} pairs of the charged
// current and the quarks of the neutral one
std::vector<std::pair<int, int>> charged_currents() {
    std::vector<std::pair<int, int>> result;
    for (auto up : {pdg::up, pdg::charm}) for (auto down : {pdg::down, pdg::strange, pdg::bottom}) result.emplace_back(up, down);
    return result;
}

std::vector<int> neutral_currents() {
    using namespace pdg;
    return {down, up, strange, charm, bottom};
}

// Lightest hadronic mass [GeV] of the states that the mesons of a current do not cover. Light currents: tau spectral
// functions are saturated by pi, pi pi and 3 pi below about 1 GeV; s sbar by the phi below about 1.5 GeV; heavy
// currents: D pi, D K, B pi, B_c pi and D Dbar, B Bbar thresholds.
double remainder_threshold(int up, int down) {
    if (up == pdg::charm) return down == pdg::down ? 2.01 : down == pdg::strange ? 2.36 : 6.42;
    return down == pdg::bottom ? 5.42 : 1.;
}

double remainder_threshold(int quark) {
    using namespace pdg;
    switch (quark) {
        case down : case up : return 1.;
        case strange : return 1.5;
        case charm : return 3.74;
        default : return 10.56;
    }
}

}

double L(double x2) {
    if (x2 < 0.000026112) return -21.; // The log becomes complex for electrons; this approximate value is irrelevant as it will be multiplied by a very small number.
    auto sqrt = std::sqrt(1. - 4. * x2);
    return std::log((1. - 3. * x2 - (1. - x2) * sqrt) / x2 / (1. + sqrt));
}

double NeutrinoResonance::coupling(int neutrino) {
    return neutrino_coupling(idRes, neutrino);
}

double NeutrinoResonance::qcd_factor() { // Delta_QCD of 1805.08567 with alpha_s(M_N) at three loops, frozen below m_tau where it is tested
    auto alpha = alpha_strong.alphaS(sqr(std::max(mHat, particleDataPtr->m0(pdg::tau)))) / M_PI;
    return 1. + alpha + 5.2 * sqr(alpha) + 26.4 * cube(alpha);
}

double NeutrinoResonance::width_charged_meson(int lepton, int meson) {
    auto m_l = particleDataPtr->m0(lepton);
    auto m_h = particleDataPtr->m0(meson);
    if (mHat <= m_l + m_h) return 0.;
    auto x_l = sqr(m_l / mHat);
    auto x_h = sqr(m_h / mHat);
    auto [up, down] = current_of(meson);
    auto width = sqr(coupSMPtr->GF() * decay_constant(meson)) * CKM2(up, down) * Pythia8::pow3(mHat) / 16. / M_PI
        * std::sqrt(lambda(1., x_h, x_l)) * coupling(neutrino_of(lepton));
    if (spin_one(meson)) return width / sqr(m_h) * (sqr(1. - x_l) + x_h * (1. + x_l) - 2. * sqr(x_h));
    return width * (sqr(1. - x_l) - x_h * (1. + x_l));
}

double NeutrinoResonance::width_neutral_meson(int neutrino, int meson) {
    auto m_h = particleDataPtr->m0(meson);
    if (mHat <= m_h) return 0.;
    auto x_h = sqr(m_h / mHat);
    auto width = sqr(coupSMPtr->GF() * decay_constant(meson)) * Pythia8::pow3(mHat) / 32. / M_PI * sqr(1. - x_h)
        * coupling(neutrino);
    if (spin_one(meson)) return width * sqr(correction_factor(meson) / m_h) * (1. + 2. * x_h);
    return width;
}

// N -> l_alpha- U Dbar: quarks with N_c |V|^2 and the QCD factor, or leptons U = nu_beta, D = l_beta
double NeutrinoResonance::width_charged_fermions(int lepton, int up, int down) {
    if (mHat <= get_mass(lepton) + get_mass(up) + get_mass(down)) return 0.;
    auto width = sqr(coupSMPtr->GF()) * Pythia8::pow5(mHat) / 192. / Pythia8::pow3(M_PI) * coupling(neutrino_of(lepton))
        * three_body_width.get_width(idRes, lepton, up, down);
    return is_quark(up) ? width * 3. * CKM2(up, down) * qcd_factor() : width;
}

// N -> nu_alpha f fbar through the neutral current, and the charged current for f = l_alpha
double NeutrinoResonance::width_neutral_fermions(int neutrino, int fermion) {
    auto x = sqr(get_mass(fermion) / mHat);
    if (4. * x >= 1.) return 0.;
    auto root = std::sqrt(1. - 4. * x);
    auto term_1 = (1. - 14. * x - 2. * sqr(x) - 12. * cube(x)) * root + 12. * sqr(x) * (sqr(x) - 1.) * L(x);
    auto term_2 = x * (2. + 10. * x - 12 * sqr(x)) * root + 6 * sqr(x) * (1. - 2. * x + 2 * sqr(x)) * L(x);
    auto width = sqr(coupSMPtr->GF()) * Pythia8::pow5(mHat) / 192. / Pythia8::pow3(M_PI) * coupling(neutrino) * NZ(fermion)
        * (Cf1(neutrino, fermion) * term_1 + 4. * Cf2(neutrino, fermion) * term_2);
    return is_quark(fermion) ? width * qcd_factor() : width;
}

// N -> nu_alpha nu_beta nubar_beta, one of the three
double NeutrinoResonance::width_invisible(int neutrino, int neutrino_2) {
    return sqr(coupSMPtr->GF()) * Pythia8::pow5(mHat) / 192. / Pythia8::pow3(M_PI) * coupling(neutrino) / 4.
        * (neutrino == neutrino_2 ? 2. : 1.);
}

double NeutrinoResonance::remainder_charged(int lepton, int up, int down) {
    if (mHat - particleDataPtr->m0(lepton) < remainder_threshold(up, down)) return 0.;
    auto rest = width_charged_fermions(lepton, up, down);
    for (auto meson : charged_current_mesons(up, down)) rest -= width_charged_meson(lepton, meson);
    return std::max(rest, 0.);
}

double NeutrinoResonance::remainder_neutral(int neutrino, int quark) {
    if (mHat < remainder_threshold(quark)) return 0.;
    auto family = quark == pdg::up ? pdg::down : quark;
    auto inclusive = width_neutral_fermions(neutrino, family) + (family == pdg::down ? width_neutral_fermions(neutrino, pdg::up) : 0.);
    auto rest = inclusive;
    for (auto meson : neutral_current_mesons(family)) rest -= width_neutral_meson(neutrino, meson);
    return rest > 0. ? rest * width_neutral_fermions(neutrino, quark) / inclusive : 0.;
}

bool NeutrinoResonance::allowCalc() {
    if (debug) print("allowCalc");
    mHat = particlePtr->m0(); // init() sets it only after allowCalc()
    particlePtr->clearChannels();
    for (auto lepton : charge_leptons()) {
        for (auto lepton_2 : charge_leptons()) if (lepton_2 != lepton) particlePtr->addChannel(1, 0., 94, -lepton_2, neutrino_of(lepton_2), lepton);
        for (auto [up, down] : charged_currents()) {
            for (auto meson : charged_current_mesons(up, down)) particlePtr->addChannel(1, 0., 0, lepton, meson);
            particlePtr->addChannel(1, 0., 94, -down, up, lepton);
        }
    }
    for (auto neutrino : neutral_leptons()) {
        for (auto neutrino_2 : neutral_leptons()) particlePtr->addChannel(1, 0., 0, neutrino, neutrino_2, -neutrino_2);
        for (auto lepton : charge_leptons()) particlePtr->addChannel(1, 0., 0, neutrino, lepton, -lepton);
        for (auto meson : neutral_current_mesons()) particlePtr->addChannel(1, 0., 0, neutrino, meson);
        for (auto quark : neutral_currents()) particlePtr->addChannel(1, 0., 93, neutrino, quark, -quark);
    }
    if (majorana) add_charge_conjugates();
    return true;
}

void NeutrinoResonance::add_charge_conjugates() {
    auto size = particlePtr->sizeChannels();
    for (int pos = 0; pos < size; ++pos) {
        auto const& channel = particlePtr->channel(pos);
        std::array<int, 3> products{};
        for (int i = 0; i < channel.multiplicity(); ++i) {
            auto product = channel.product(i);
            products.at(i) = particleDataPtr->hasAnti(product) ? -product : product;
        }
        particlePtr->addChannel(1, 0., channel.meMode(), products[0], products[1], products[2]);
    }
}

void NeutrinoResonance::initConstants() {
    if (debug) print("initConstants");
    three_body_width.set_pointers(particleDataPtr, settingsPtr);
    alpha_strong.init(alpha_s_mZ, 3, 6, false);
}

double NeutrinoResonance::CKM2(int up, int down) {
    return coupSMPtr->V2CKMid(up, down);
}

double NeutrinoResonance::Cf1(int neutrino, int fermion) {
    double first = is_quark(fermion) ? (is_up_type(fermion) ? 2. : 1.) / 3. : (neutrino_of(fermion) == neutrino ? -1 : 1);
    double second = is_quark(fermion) ? (is_up_type(fermion) ? 4. : 1.) / 9. : 1.;
    return 1. / 4. * (1. - 4. * first * coupSMPtr->sin2thetaW() + 8. * second * sqr(coupSMPtr->sin2thetaW()));
}

double NeutrinoResonance::Cf2(int neutrino, int fermion) {
    double first = is_quark(fermion) ? (is_up_type(fermion) ? 1. : 1. / 2.) / 3. : 1. / 2.;
    double second = is_quark(fermion) ? (is_up_type(fermion) ? 4. : 2.) / 3. : 2.;
    double third = is_quark(fermion) ? 1. : (neutrino_of(fermion) == neutrino ? -1. : 1.);
    return first * coupSMPtr->sin2thetaW() * (second * coupSMPtr->sin2thetaW() - third);
}

double NeutrinoResonance::NZ(int fermion) {
    return is_quark(fermion) ? 3 : 1;
}

void NeutrinoResonance::calcPreFac(bool) {
    if (debug) print("calcPreFac");
}

double NeutrinoResonance::get_mass(int id) {
    using namespace pdg;
    switch (id) {
        case down : return settingsPtr->parm("ParticleData:mdRun");
        case up : return settingsPtr->parm("ParticleData:muRun");
        case strange : return settingsPtr->parm("ParticleData:msRun");
        case charm : return settingsPtr->parm("ParticleData:mcRun");
        case bottom : return settingsPtr->parm("ParticleData:mbRun");
        case top : return settingsPtr->parm("ParticleData:mtRun");
        default : return particleDataPtr->m0(id);
    }
}

void NeutrinoResonance::calcWidth(bool) {
    auto const& channel = particlePtr->channel(iChannel);
    std::array<int, 3> ids{};
    for (int i = 0; i < channel.multiplicity(); ++i) ids.at(i) = std::abs(channel.product(i));
    if (channel.multiplicity() == 2) widNow = is_light_neutrino(ids[0]) ? width_neutral_meson(ids[0], ids[1]) : width_charged_meson(ids[0], ids[1]);
    else if (channel.meMode() == 94) widNow = is_quark(ids[1]) ? remainder_charged(ids[2], ids[1], ids[0]) : width_charged_fermions(ids[2], ids[1], ids[0]);
    else if (is_quark(ids[1])) widNow = remainder_neutral(ids[0], ids[1]);
    else if (is_light_neutrino(ids[1])) widNow = width_invisible(ids[0], ids[1]);
    else widNow = width_neutral_fermions(ids[0], ids[1]);
    if (debug) print("Calculated", widNow, "for", idRes, "to", ids[0], ids[1], ids[2]);
}

Pythia8::ParticleDataEntry & NeutrinoResonance::calculate_widths() {
    if (debug) print("calculate widths");
    initBSM();
    allowCalc();
    initConstants();
    calcPreFac();
    mHat = particlePtr->m0();
    double widTot = 0.;
    for (iChannel = 0; iChannel < particlePtr->sizeChannels(); ++iChannel) {
        mult = particlePtr->channel(iChannel).multiplicity();
        calcWidth();
        widTot += widNow;
        particlePtr->channel(iChannel).bRatio(widNow);
    }
    particlePtr->setMWidth(widTot, false);
    particlePtr->setTau0(Gamma_to_tau(widTot));
    particlePtr->rescaleBR();
    return *particlePtr;
}

}
