#pragma once

#include <cmath>
#include <string>
#include <vector>

#include "util/container.hh"
#include "util/io.hh"

namespace hnl {

// PDG Monte Carlo numbers of the particles used here; the antiparticles are the negatives. An unscoped enum, so the
// names convert to int and work with Pythia, negation and switch.
namespace pdg {
enum : int {
    // quarks
    down = 1, up = 2, strange = 3, charm = 4, bottom = 5, top = 6,
    // leptons (electron, muon and tau are the negatively charged ones)
    electron = 11, nu_e = 12, muon = 13, nu_mu = 14, tau = 15, nu_tau = 16,
    // heavy neutral leptons, as in Pythia's nu_Re, nu_Rmu and nu_Rtau
    N_e = 9900012, N_mu = 9900014, N_tau = 9900016,
    // light pseudoscalar and vector mesons
    pi_0 = 111, pi_plus = 211, eta = 221, eta_prime = 331,
    K_L = 130, K_S = 310, K_0 = 311, K_plus = 321,
    rho_0 = 113, rho_plus = 213, omega = 223, phi = 333, K_star_0 = 313, K_star_plus = 323,
    a_1_0 = 20113, a_1_plus = 20213,
    // charm mesons
    D_plus = 411, D_0 = 421, D_s = 431, D_star_plus = 413, D_star_0 = 423, D_s_star = 433, eta_c = 441, J_psi = 443,
    // P-wave charm mesons: D_0*(2300), D_1(2430) (light j = 1/2), D_1(2420), D_2*(2460) (j = 3/2); D_s0*(2317), D_s1(2460),
    // D_s1(2536), D_s2*(2573)
    D_0_star_plus = 10411, D_0_star_0 = 10421, D_1_prime_plus = 20413, D_1_prime_0 = 20423, D_1_plus = 10413, D_1_0 = 10423,
    D_2_star_plus = 415, D_2_star_0 = 425, D_s0_star = 10431, D_s1_prime = 20433, D_s1 = 10433, D_s2_star = 435,
    // bottom mesons
    B_0 = 511, B_plus = 521, B_s = 531, B_c = 541, B_star_0 = 513, B_star_plus = 523, B_s_star = 533, B_c_star = 543,
    Upsilon = 553,
    // baryons
    proton = 2212, Lambda = 3122,
    Lambda_c = 4122, Xi_c_0 = 4132, Xi_c_plus = 4232, Omega_c = 4332,
    Lambda_b = 5122, Xi_b_minus = 5132, Xi_b_0 = 5232, Omega_b = 5332,
};
}

const int heavy_neutral_lepton = pdg::N_tau; // the default HNL

inline bool is_heavy_neutral_lepton(int id) {
    return id == pdg::N_e || id == pdg::N_mu || id == pdg::N_tau;
}

inline bool is_lepton(int id) {
    return id > 10 && id < 20;
}

inline bool is_light_neutrino(int id) {
    return is_lepton(id) && id % 2 == 0;
}

// the neutrino of the flavour of a charged lepton
inline int neutrino_of(int charged_lepton) {
    return charged_lepton + 1;
}

inline auto neutrino_coupling = [](double factor) {
    return [factor](int id_heavy, int id_light) -> double {
        if (!is_heavy_neutral_lepton(id_heavy)) {
            print(id_heavy, "is not a heavy neutrino");
            return 0;
        }
        if (!is_light_neutrino(id_light)) {
            print(id_light, "is not a light neutrino");
            return 0;
        }
        auto id = id_heavy - (pdg::N_e - pdg::nu_e) - id_light;
        return id == 0 ? factor : 0; // each HNL mixes only with its own flavour
        // all flavours: return id == 0 || std::abs(id) == 2 || std::abs(id) == 4 ? factor : 0;
    };
};

// one HNL (id) mixing with nu_e, nu_mu and nu_tau with |U_e|^2, |U_mu|^2 and |U_tau|^2; the other HNLs do not mix
inline auto mixing(int id, double U_e2, double U_mu2, double U_tau2) {
    return [=](int id_heavy, int id_light) -> double {
        if (id_heavy != id || !is_light_neutrino(std::abs(id_light))) return 0;
        auto light = std::abs(id_light);
        return light == pdg::nu_e ? U_e2 : light == pdg::nu_mu ? U_mu2 : U_tau2;
    };
}

inline std::vector<int> heavy_neutral_leptons() {
    return {pdg::N_e, pdg::N_mu, pdg::N_tau};
}

inline std::string pythia_hnl_name(int hnl) {
    switch (hnl) {
        case pdg::N_e : return "nu_Re";
        case pdg::N_mu : return "nu_Rmu";
        case pdg::N_tau : return "nu_Rtau";
        default : warn("not an hnl");
    }
    return "";
}

inline std::vector<int> light_neutrinos() {
    return {pdg::nu_e, pdg::nu_mu, pdg::nu_tau};
}

inline std::vector<int> neutral_leptons() {
    return light_neutrinos();
}

inline std::vector<int> charge_leptons() {
    return {pdg::electron, pdg::muon, pdg::tau};
}

inline std::vector<int> leptons() {
    return neutral_leptons() + charge_leptons();
}

inline std::vector<int> down_type() {
    return {pdg::down, pdg::strange, pdg::bottom};
}

inline std::vector<int> up_type() {
    return {pdg::up, pdg::charm, pdg::top};
}

inline std::vector<int> quarks() {
    return down_type() + up_type();
}

inline std::vector<int> fermions() {
    return quarks() + leptons();
}

inline bool is_charge_lepton(int id) {
    return is_lepton(id) && id % 2 == 1;
}

inline bool is_quark(int id) {
    return id < 10;
}

inline bool is_up_type(int id) {
    return is_quark(id) && id % 2 == 0;
}

inline bool is_down_type(int id) {
    return is_quark(id) && id % 2 == 1;
}

inline bool is_meson(int id) {
    return id > 100 && id < 1000;
}

inline bool is_vector_meson(int id) {
    using namespace pdg;
    return id == rho_0 || id == rho_plus || id == omega || id == phi || id == K_star_0 || id == K_star_plus || id == D_star_plus || id == D_star_0 || id == D_s_star || id == J_psi || id == B_star_0 || id == B_star_plus || id == B_s_star || id == B_c_star || id == Upsilon;
}

// J/psi and Upsilon, which decay to N nubar through the neutral current
inline bool is_vector_quarkonium(int id) {
    return id == pdg::J_psi || id == pdg::Upsilon;
}

inline bool is_B_c_star(int id) {
    return id == pdg::B_c_star;
}

inline bool is_B_c(int id) {
    return id == pdg::B_c;
}

inline bool is_B_s_star(int id) {
    return id == pdg::B_s_star;
}

inline bool is_B_s(int id) {
    return id == pdg::B_s;
}

inline bool is_B_star(int id) {
    return id == pdg::B_star_0 || id == pdg::B_star_plus;
}

inline bool is_B(int id) {
    return id == pdg::B_0 || id == pdg::B_plus;
}

inline bool is_D_s_star(int id) {
    return id == pdg::D_s_star;
}

inline bool is_D_s(int id) {
    return id == pdg::D_s;
}

inline bool is_D_star(int id) {
    return id == pdg::D_star_plus || id == pdg::D_star_0;
}

inline bool is_D(int id) {
    return id == pdg::D_plus || id == pdg::D_0;
}

inline bool is_K_star(int id) {
    return id == pdg::K_star_0 || id == pdg::K_star_plus;
}

inline bool is_K(int id) {
    return id == pdg::K_L || id == pdg::K_S || id == pdg::K_0 || id == pdg::K_plus;
}

inline bool is_rho(int id) {
    return id == pdg::rho_0 || id == pdg::rho_plus;
}

inline bool is_pi(int id) {
    return id == pdg::pi_0 || id == pdg::pi_plus;
}

inline bool is_eta(int id) {
    return id == pdg::eta || id == pdg::eta_prime;
}

inline bool is_neutral_Kaon(int id) {
    return id == pdg::K_L || id == pdg::K_S || id == pdg::K_0;
}

}
