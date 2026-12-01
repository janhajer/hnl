#pragma once

#include <cmath>
#include <string>
#include <vector>

#include "container.hh"
#include "io.hh"

namespace hnl {

const int heavy_neutral_electron = 9900012;
const int heavy_neutral_muon = 9900014;
const int heavy_neutral_tau = 9900016;
const int heavy_neutral_lepton = heavy_neutral_tau;

inline bool is_heavy_neutral_lepton(int id) {
    return id == heavy_neutral_electron || id == heavy_neutral_muon || id == heavy_neutral_tau;
}

inline bool is_lepton(int id) {
    return id > 10 && id < 20;
}

inline bool is_light_neutrino(int id) {
    return is_lepton(id) && id % 2 == 0;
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
        auto id = id_heavy - 9900000 - id_light;
        return id == 0 ? factor : 0; // each HNL mixes only with its own flavour
        // all flavours: return id == 0 || std::abs(id) == 2 || std::abs(id) == 4 ? factor : 0;
    };
};

// one HNL (id) mixing with nu_e, nu_mu and nu_tau with |U_e|^2, |U_mu|^2 and |U_tau|^2; the other HNLs do not mix
inline auto mixing(int id, double U_e2, double U_mu2, double U_tau2) {
    return [=](int id_heavy, int id_light) -> double {
        if (id_heavy != id || !is_light_neutrino(std::abs(id_light))) return 0;
        auto light = std::abs(id_light);
        return light == 12 ? U_e2 : light == 14 ? U_mu2 : U_tau2;
    };
}

inline std::vector<int> heavy_neutral_leptons() {
    return {heavy_neutral_electron, heavy_neutral_muon, heavy_neutral_tau};
}

inline std::string pythia_hnl_name(int hnl) {
    switch (hnl) {
        case heavy_neutral_electron : return "nu_Re";
        case heavy_neutral_muon : return "nu_Rmu";
        case heavy_neutral_tau : return "nu_Rtau";
        default : print("not an hnl");
    }
    return "";
}

inline std::vector<int> light_neutrinos() {
    return {12, 14, 16};
}

inline std::vector<int> neutral_leptons() {
    return {12, 14, 16};
}

inline std::vector<int> charge_leptons() {
    return {11, 13, 15};
}

inline std::vector<int> leptons() {
    return neutral_leptons() + charge_leptons();
}

inline std::vector<int> down_type() {
    return {1, 3, 5};
}

inline std::vector<int> up_type() {
    return {2, 4, 6};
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

inline bool is_vector(int id) {
    return id == 113 || id == 213 || id == 223 || id == 313 || id == 323 || id == 333 || id == 413 || id == 423 || id == 433 || id == 443 || id == 513 || id == 523 || id == 533 || id == 543 || id == 553;
}

inline bool is_B_c_star(int id) {
    return id == 543;
}

inline bool is_B_c(int id) {
    return id == 541;
}

inline bool is_B_s_star(int id) {
    return id == 533;
}

inline bool is_B_s(int id) {
    return id == 531;
}

inline bool is_B_star(int id) {
    return id == 513 || id == 523;
}

inline bool is_B(int id) {
    return id == 511 || id == 521;
}

inline bool is_D_s_star(int id) {
    return id == 433;
}

inline bool is_D_s(int id) {
    return id == 431;
}

inline bool is_D_star(int id) {
    return id == 413 || id == 423;
}

inline bool is_D(int id) {
    return id == 411 || id == 421;
}

inline bool is_K_star(int id) {
    return id == 313 || id == 323;
}

inline bool is_K(int id) {
    return id == 130 || id == 310 || id == 311 || id == 321;
}

inline bool is_rho(int id) {
    return id == 113 || id == 213;
}

inline bool is_pi(int id) {
    return id == 111 || id == 211;
}

inline bool is_eta(int id) {
    return id == 221 || id == 331;
}

inline bool is_neutral_Kaon(int id) {
    return id == 130 || id == 310 || id == 311;
}

}
