#pragma once

#include <array>
#include "Resonance.hh"
#include "id.hh"

namespace hnl
{

// Lambda_b -> Lambda_c l N and Lambda_c -> Lambda l N with the lattice QCD form factors of Detmold, Lehner, Meinel,
// arXiv:1503.01421, and Meinel, arXiv:1611.09696 (nominal fits, helicity basis, physical limit). The spin-summed |M|^2
// comes from Dirac traces of the hadronic and leptonic currents, so it holds for any masses of l and N.

// {f_+, f_0, f_perp, g_+, g_0, g_perp} at q2 [GeV^2]
std::array<double, 6> lambda_b_form_factors(double q2);
std::array<double, 6> lambda_b_proton_form_factors(double q2);
std::array<double, 6> lambda_c_form_factors(double q2);

// sum over spins of |M|^2 / (G_F^2 |V_cb|^2 |U|^2), averaged over the Lambda_b spin, for
// Lambda_b(p) -> Lambda_c(p_c) l-(k_l) N(k_N), M = G_F / sqrt(2) V_cb U <Lambda_c|J^mu|Lambda_b> [u_l gamma_mu (1 - gamma_5) v_N]
double lambda_b_matrix_element(Pythia8::Vec4 const& p, Pythia8::Vec4 const& p_c, Pythia8::Vec4 const& k_l, Pythia8::Vec4 const& k_N);

// the same / |V_cs|^2 for Lambda_c(p) -> Lambda(p_to) l+(k_l) N(k_N), M = G_F / sqrt(2) V_cs U <Lambda|J^mu|Lambda_c>
// [u_N gamma_mu (1 - gamma_5) v_l]
double lambda_b_proton_matrix_element(Pythia8::Vec4 const& p, Pythia8::Vec4 const& p_to, Pythia8::Vec4 const& k_l, Pythia8::Vec4 const& k_N);
double lambda_c_matrix_element(Pythia8::Vec4 const& p, Pythia8::Vec4 const& p_to, Pythia8::Vec4 const& k_l, Pythia8::Vec4 const& k_N);

// Gamma(Lambda_b -> Lambda_c l N) / (G_F^2 |V_cb|^2 |U|^2) and Gamma(Lambda_c -> Lambda l N) / (G_F^2 |V_cs|^2 |U|^2) [GeV^5]
double lambda_b_width(double m_b, double m_c, double m_l, double m_N);
double lambda_b_proton_width(double m_b, double m_u, double m_l, double m_N);
double lambda_c_width(double m_c, double m_s, double m_l, double m_N);

// Lambda_b -> Lambda_c(2595) (J^P = 1/2-) and Lambda_c(2625) (3/2-) l N in heavy-quark effective theory to O(alpha_s,
// Lambda/m_c,b) of Papucci, Robinson, arXiv:2105.09330 (eqs. (27), (28) of v2; at alpha_s = 0 the currents of Leibovich, Stewart),
// with their inputs (table I). The Isgur-Wise parameters are fitted here, as there, to the twelve points of the quark model of
// Pervin, Roberts, Capstick in their fig. 1 (dGamma/dw for l and tau, 20 % errors): sigma(1) = 0.921(44), sigma' = -1.71(16),
// sigma_1-hat = 0.66(40) GeV, phi_c-hat = 0.35(23) GeV, chi^2 = 0.31, which gives their f(Lambda_c*) = Gamma / Gamma(Lambda_c
// mu nu) and R(Lambda_c*) to 5 %. Their printed eq. (31) values (1.0, -1.8, 0.9, 0.2) give 10-16 % more rate than their own
// figure and f (chi^2 = 6.3; with sigma(1) = 0.99, as they quote for this fit, 2.9). The normalisation is that of a quark model:
// about +-30 % (the measured branching ratios, +-45 %). The lattice QCD form factors of Meinel, Rendon (arXiv:2103.08775,
// 2107.13140) cover only w < 1.05.

// C_S, C_P, C_V1, C_V2, C_V3, C_A1, C_A2, C_A3 of the O(alpha_s) matching of QCD onto HQET at mu^2 = m_b m_c, z = m_c / m_b
// (arXiv:1703.05330, eq. (A1))
std::array<double, 8> heavy_quark_alpha_s_corrections(double w, double z);

// d_V1, d_V2, d_V3, d_A1, d_A2, d_A3, 0, 0 (Lambda_c(2595)) or l_V1 .. l_V4, l_A1 .. l_A4 (Lambda_c(2625)) at w = v.v'
std::array<double, 8> lambda_c_star_form_factors(int id_to, double w);

// the same as lambda_b_matrix_element() for Lambda_b(p) -> Lambda_c*(p_c) l-(k_l) N(k_N), id_to = +-14122 or +-4124 (warns otherwise)
double lambda_c_star_matrix_element(int id_to, Pythia8::Vec4 const& p, Pythia8::Vec4 const& p_c, Pythia8::Vec4 const& k_l, Pythia8::Vec4 const& k_N);

// Gamma(Lambda_b -> Lambda_c* l N) / (G_F^2 |V_cb|^2 |U|^2) [GeV^5]
double lambda_c_star_width(int id_to, double m_b, double m_c, double m_l, double m_N);

// Lambda_b with its HNL channels Lambda_b -> Lambda_c+, p, Lambda_c(2595)+, Lambda_c(2625)+ l- N, Xi_b with Xi_b -> Xi_c l- N,
// or Lambda_c+ with Lambda_c+ -> Lambda l+ N (id_from = pdg::Lambda_c); width SM plus HNL (Resonance)
struct BaryonResonance : public Resonance {
    BaryonResonance(Pythia8::Pythia& pythia, Coupling const& neutrino_coupling_, int id_from = pdg::Lambda_b);
protected:
    void add_channels() override;
    double hnl_width(Pythia8::DecayChannel const& channel) override;
};

}
