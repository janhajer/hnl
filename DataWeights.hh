#pragma once

#include "Pythia8/Event.h"

namespace hnl {

// Weight that brings the production of an HNL parent in Pythia 8.3 (default Monash tune, SoftQCD:nonDiffractive, 13-14
// TeV) to the measured cross sections; multiply the weight of the HNL by it. `line` is the parent in the event record
// (meson, baryon or tau lepton). The weight is that of the weakly decaying b hadron the parent comes from, if any, else
// that of the weakly decaying c hadron, else 1 (K, pi; tau leptons from D_s take the D_s weight):
// - b hadrons: Pythia's sigma(b) is 1.47 times the measured one (LHCb arXiv:1612.05140 at 7 and 13 TeV, 2 < eta < 5;
//   CMS B+ arXiv:1609.00873, central), with the b-hadron fractions of LHCb: B+, B0 0.57, B_s 0.61 (f_s / (f_u + f_d) =
//   0.122, arXiv:1902.06794, Pythia 0.114), B_c 1.5 (f_c / (f_u + f_d) = 3.78e-3, arXiv:1910.13404, uncertainty 24 % from
//   B(B_c -> J/psi mu nu); Pythia 1.45e-3), Lambda_b 0.57 / 0.044 [0.0793 + exp(-1.022 - 0.107 pT / GeV)] (LHCb's
//   f_Lb / (f_u + f_d) in pT, arXiv:1902.06794, over Pythia's flat 0.044), other b baryons 1 / 1.47.
// - c hadrons, prompt: D0 1.03, D+ 0.89, D_s 0.97, Lambda_c 7.3 (ALICE arXiv:2308.04877, LHCb arXiv:1510.01707), others 1.
// Pythia / data varies by +-25 % between eta bins (2.07 at 2 < eta < 2.5, 1.25 at 4 < eta < 4.5 for LHCb's b hadrons),
// which these averages do not follow.
double data_weight(Pythia8::Event const& event, int line);

}
