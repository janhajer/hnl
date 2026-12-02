#pragma once

#include "Pythia8/Event.h"

namespace hnl {

// Weight that brings the production of an HNL parent in Pythia 8.3 (default Monash tune, SoftQCD:nonDiffractive, 13-14
// TeV) to the measured cross sections; multiply the weight of the HNL by it. `line` is the parent in the event record
// (meson, baryon or tau lepton). The weight is that of the weakly decaying b hadron the parent comes from, if any, else
// that of the weakly decaying c hadron, else 1 (K, pi; tau leptons from D_s take the D_s weight). It depends on the pT
// and |y| of that hadron (bilinear between bin centres, constant beyond the measured range):
// - b hadrons: B+, B0 get data / Pythia of B+- of LHCb (arXiv:1710.04921, 2 < y < 4.5, pT < 40 GeV) and CMS
//   (arXiv:1609.00873, |y| < 2.1, pT > 10 GeV), both at 13 TeV; 0.5-0.8 (Pythia's b hadrons are too hard forward and its
//   B+ fraction is 1.19 times LHCb's). The other b hadrons get it times their fraction relative to B+ over Pythia's (LHCb):
//   B_s 0.61 / 0.57 (f_s / (f_u + f_d) = 0.122, arXiv:1902.06794, Pythia 0.114), B_c 1.5 / 0.57 (f_c / (f_u + f_d) =
//   3.78e-3, arXiv:1910.13404, 24 % uncertainty; Pythia 1.45e-3), Lambda_b [0.0793 + exp(-1.022 - 0.107 pT / GeV)] /
//   0.044 (f_Lb / (f_u + f_d)(pT), arXiv:1902.06794, Pythia flat 0.044), other b baryons 1.19 (b production only).
// - c hadrons, prompt: D0, D+, D_s data / Pythia of LHCb (arXiv:1510.01707, 2 < y < 4.5) and ALICE (arXiv:2308.04877,
//   |y| < 0.5), 0.5-1.6; Lambda_c 7.3 at |y| < 0.5 (ALICE: Lambda_c / D0 = 0.45, Pythia 0.064) to 1.8 at 2 < y < 4.5
//   (LHCb 7 TeV, arXiv:1302.2864), linear in |y| between; others 1.
// Below 10 GeV at |y| < 2 there is no b measurement (the values of 2 < y < 2.5 are used); CMS at 7 TeV and the inclusive
// b-hadron measurement of LHCb (arXiv:1612.05140) differ from these by up to 20-40 %.
double data_weight(Pythia8::Event const& event, int line);

}
