#pragma once

#include <array>

#include "Pythia8/Basics.h"

namespace hnl {

// B -> D** l N and B_s -> D_s** l N, the four P-wave charm mesons: D_0*(2300) (0+) and D_1(2430) (1+) with light degrees
// of freedom j = 1/2, D_1(2420) (1+) and D_2*(2460) (2+) with j = 3/2; D_s0*(2317), D_s1(2460), D_s1(2536), D_s2*(2573).
// Form factors: heavy quark expansion to O(Lambda / m_c,b) of Leibovich, Ligeti, Stewart, Wise (hep-ph/9705467) with
// the fit of Bernlochner, Ligeti (arXiv:1606.09300, approximation C, tables III, IV and VII).

bool is_excited_charm(int id);

// g_+, g_- (D_0*); g_A, g_V1, g_V2, g_V3 (D_1(2430)); f_A, f_V1, f_V2, f_V3 (D_1(2420)); k_V, k_A1, k_A2, k_A3 (D_2*)
// of eqs. (4), (5) of 1606.09300, at w = v v'
std::array<double, 4> excited_charm_form_factors(int id_to, double w);

// |M|^2 / (4 G_F^2 |V|^2 |U|^2) of B(p) -> D**(p_to) l(k_l) N(k_N), as MesonDecays::matrix_element
double excited_charm_matrix_element(int id_to, Pythia8::Vec4 const& p, Pythia8::Vec4 const& p_to, Pythia8::Vec4 const& k_l, Pythia8::Vec4 const& k_N);

// integral of the matrix element over q^2 and cos(theta) with the density of MesonDecays::weight (all at rest); the width
// is G_F^2 |V|^2 |U|^2 / (128 pi^3 m_from^3) times it
double excited_charm_width_integral(int id_to, double m_from, double m_to, double m_l, double m_N);

}
