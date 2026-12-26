# Heavy Neutral Leptons in Pythia8

## Dependencies

* Pythia 8.3 (tested with 8.318)
* Boost headers (Range, Math), e.g. `libboost-dev`
* CMake >= 3.15
* HepMC3, optional, only for `write-hepmc`, e.g. `libhepmc3-dev`
* Catch2 v3, only for the tests; downloaded at configure time if not installed (e.g. `catch2`)

## Build

```
mkdir build && cd build
cmake .. -DPYTHIA8_DIR=<pythia prefix>   # default: $PYTHIA8, else ~/Development/pythia
make -j
```

`write-hepmc` is built if CMake finds HepMC3; otherwise add `-DHepMC3_DIR=<prefix>/share/HepMC3/cmake`.

Layout: `src/` is the library `hnl` (headers next to their sources, generic helpers in `src/util/`), `apps/` the executables, `tests/` the tests, `patches/` a fix for Pythia (see [below](#hnl-decays)).

## Tests

`ctest` in `build/` runs `tests/`: `tests/ids.cpp` fails if a particle is written as its PDG number instead of its name in `src/id.hh`; the form factors against values published with their fits, the kinematic constraints at q^2 = 0, and the SM limit of the widths (HNL of negligible mass, |U|^2 = 1) against measured branching ratios and lattice QCD rates, and the B -> D(*) l N widths of a heavy HNL against their zero-recoil limit (unpublished calculation by S. Biondini and J. Hajer), and the data weights on hand-made decay chains. `tests/invariants.cpp` checks properties of every parent (`B_0` to `pi_plus` and the tau) at several HNL masses: every open HNL channel has a width, parents that are their own antiparticle (K_L, K_S, J/psi, Upsilon) decay equally into charge-conjugate final states, the channels open for particle and antiparticle add up to one, Pythia picks the HNL channels as often as the event weights assume, and a Dirac HNL conserves lepton number in production and decay. `tests/quarks.cpp` checks that the quark channels of HNL decays keep their branching ratios and fragment into at least two hadrons above the threshold of the remainder with the charge and four-momentum of the quarks, also where they open. `tests/b_mesons.cmake` runs `b-mesons` in each mode and checks which parents get HNL channels. ctest sets `HNL_FATAL_WARNINGS`, which turns every `hnl::warn()` (a fallback such as missing form factors, a failed integration, a weight above the maximum) into an exception, so that warnings fail the tests instead of only being printed. `-DBUILD_TESTING=OFF` skips them.

The executables read Pythia's data from `<pythia prefix>/share/Pythia8/xmldoc`, fixed at build time; the environment variable `PYTHIA8DATA` overrides it.

## HNLs in HepMC3

`write-hepmc <m_N> <|U_mu|^2> <flavour> [events] [seed]` (`write-hepmc.hh`) writes `<m_N>-<flavour>.hepmc` (HepMC3 ascii) with `events` (default 1000) events in which an HNL (`nu_Rmu`, mixing with nu_mu only, stable) from a parent of the given flavour has 1.4 < |eta| < 3.5:

| flavour | parents |
|---|---|
| `b` | B0, B+, Bs, Bc, Lambda_b, Xi_b, Upsilon |
| `c` | D0, D+, Ds, Lambda_c, J/psi |
| `s` | K+, K_L, K_S |
| `pi` | pi+ |

Events are inclusive pp collisions (`SoftQCD:nonDiffractive`, as in `b-mesons`); as in mode 2 of `b-mesons`, one parent per event decays into an HNL, picked according to the branching ratios, and the event weight is the sum of these branching ratios. Only parents present after `next()` are found, so a parent must not come from the decay of another: the flavours are separate runs, and in the `c` run the b hadrons decay as in the SM and their D mesons are parents. The total is the sum over the flavours.

* Run info: the attributes `hnl_id`, `hnl_mass_GeV`, `hnl_U2` and `parent_flavour`.
* Events: the weight and the cross section [pb] of HNLs in the acceptance so far, sigma_gen sum(weights) / (generated events), with the numbers of saved and generated events; the last event has the final value.

Weights and cross section are proportional to |U|^2 while the branching ratios are small. They use Pythia's meson production: for b hadrons it is about 1.5x above the measured cross section, with too few Lambda_b and B_c. Each event carries the attribute `data_weight` of the HNL's parent (below), which normalises it to the measured cross sections.

## HNL rates normalised to data

`data_weight(event, line)` (`DataWeights.hh`) is the weight that brings the production of the HNL parent in line `line` in Pythia 8.3 (Monash, `SoftQCD:nonDiffractive`, 13-14 TeV) to the measured cross sections: that of the weakly decaying b hadron the parent comes from, else of the c hadron, else 1 (K, pi; a tau from a D_s takes the D_s weight).

| parent | weight | from |
|---|---|---|
| B+, B0 | 1 / (Pythia / data) of B+- in (pT, \|y\|): 0.53-0.71 at 2 < y < 4.5 and pT < 6 GeV, 0.45-0.65 above; 0.71-0.96 at \|y\| < 2.1 and pT > 10 GeV | LHCb arXiv:1710.04921 (2 < y < 4.5, pT < 40 GeV) and CMS arXiv:1609.00873 (\|y\| < 2.1, pT > 10 GeV), 13 TeV; no measurement below 10 GeV at \|y\| < 2 (the values of 2 < y < 2.5) |
| B_s, B_c, other b baryons | that of B+ times 0.61 / 0.57, 1.5 / 0.57, 1.19 | f_s / (f_u + f_d) = 0.122 (LHCb, arXiv:1902.06794), Pythia 0.114; f_c / (f_u + f_d) = 3.78e-3 (LHCb, arXiv:1910.13404, 24 % uncertainty), Pythia 1.45e-3; Pythia's f_u is 1.19 times LHCb's |
| Lambda_b | that of B+ times [0.0793 + exp(-1.022 - 0.107 pT/GeV)] / 0.044 | f_Lb / (f_u + f_d)(pT) of LHCb (arXiv:1902.06794), Pythia flat 0.044 |
| D0, D+, D_s | 1 / (Pythia / data) in (pT, \|y\|): 0.5-1.6, about 1 at pT < 3 GeV | LHCb arXiv:1510.01707 (2 < y < 4.5), ALICE arXiv:2308.04877 (\|y\| < 0.5), 13 TeV |
| Lambda_c | 7.3 at \|y\| < 0.5 to 1.8 at 2 < y < 4.5, linear in \|y\| | ALICE: Lambda_c / D0 = 0.45, Pythia 0.064; LHCb 0.14(5) at 7 TeV (arXiv:1302.2864), 0.11 with B(Lambda_c -> p K pi) of PDG 2025 |

Bilinear between the bin centres, constant beyond the measured range (beyond y = 4.5 an extrapolation). The b measurements differ by up to 20-40 % among themselves (CMS at 7 TeV, arXiv:1101.0131; the inclusive b hadrons of LHCb, arXiv:1612.05140), which these weights do not cover. `b-mesons` writes the weight in the last column of its CSV, `write-hepmc` as an event attribute.

Validation against counting the HNLs of events in which the parents decay as in the SM (with their HNL channels): b (m_N = 1 GeV, |U|^2 = 10), c (1 GeV, 1), s (0.3 GeV, 0.1) and pi (0.02 GeV, 0.1) agree to -2.0, +3.6, -3.3 and -1.3 %, within the statistical uncertainties of 2-4 %.

## HNLs from B mesons

`b-mesons <m_N> <|U|^2> <events> <mode> [seed] [e|mu|tau|x_e:x_mu:x_tau] [majorana|dirac]` (`main-b-mesons.cpp`; mode 0: SM branching ratios, 1: all B into HNLs, 2: one B per event into HNLs, 3: every tau into HNLs with all hadrons decaying as in the SM; the last argument is the neutrino the HNL mixes with, mu by default, or the ratios |U_e|^2 : |U_mu|^2 : |U_tau|^2, e.g. 0:1:1, of an HNL mixing with several neutrinos, |U|^2 being their sum; that HNL is `nu_Rtau`, 9900016; then Majorana, the default, or Dirac) shows the setup. `write-BRs [majorana|dirac]` and `write-lifetime [majorana|dirac]` write the branching ratios and widths of the HNL over its mass.

* `NeutrinoResonance`: HNL mass, widths and decays (Majorana by default; a Dirac HNL has an antiparticle, made where the HNL carries lepton number -1, e.g. anti-B0 -> D+ l- Nbar, Lambda_b -> Lambda_c l- Nbar),
* the mixing, a function of the HNL and the light neutrino passed to all resonances: `neutrino_coupling(|U|^2)` lets each of the three HNLs mix only with its own flavour, `mixing(id, |U_e|^2, |U_mu|^2, |U_tau|^2)` lets the HNL `id` mix with all three. Every partial width is proportional to the |U_alpha|^2 of its lepton flavour, so those of an HNL mixing with several neutrinos are the sums over the flavours (`tests/mixing.cpp`),
* `MesonResonance` for each meson: HNL channels added to its decay table, widths from arXiv:1805.08567 with the inputs below,
* `MesonDecays`: decay handler that generates the HNL channels with the matrix element instead of phase space, and decays the HNLs with the polarisation of their production (below).
* `BaryonResonance`: Lambda_b -> Lambda_c l N and Lambda_c -> Lambda l N with the lattice QCD form factors of arXiv:1503.01421 and arXiv:1611.09696; |M|^2 from Dirac traces, for any lepton and HNL masses. In the SM limit it gives their Gamma / |V_cb|^2 for e, mu and tau (21.5, 21.5, 7.15 ps^-1) and Gamma / |V_cs|^2 for e and mu (0.2007, 0.1945 ps^-1). Lambda_b -> Lambda_c(2595) (1/2-) and Lambda_c(2625) (3/2-) l N in heavy-quark effective theory (arXiv:2105.09330), with the Rarita-Schwinger spin sum for the 3/2-: in the SM limit B(mu nu) = 0.75 % and 1.49 % (PDG 2026: 0.79 +0.40 -0.35 % and 1.3 +0.6 -0.5 %), R(tau / mu) = 0.158 and 0.107.
* `TauResonance`: tau -> N pi, N K, N rho, N K*, N l nubar (mixing with nu_tau) and tau -> nu_tau l N (mixing with nu_e, nu_mu), l = e, mu, widths of arXiv:1805.08567; `MesonDecays` generates the three-body decays with the V-A matrix element. `N rho` and `N K*` are two mesons of the vector current, as `l rho` and `l K*` in the HNL decays (normalised to the narrow width for a massless HNL): open up to m_tau - m_1 - m_2 (1.50 GeV for pi pi0, 1.15 GeV for K pi) instead of m_tau - m_V (1.00, 0.89 GeV); the vector meson decays there into the two mesons, with the correlation to the spin of the tau, and stays in the event record with the mass of the pair. This holds with or without `hnl_spin` (without it the tau is unpolarised). The tau decays as usual otherwise (Pythia's `TauDecays`). Below m_tau this adds the HNLs from taus of D_s and B decays, the main source for mixing with nu_tau.

## HNL decays

Widths of arXiv:1805.08567. Hadronic decays:

* one meson at all masses: `l P` (pi, K, D, D_s, B, B_c), `l V` (rho, K\*, D\*, D_s\*, a_1), `nu P` (pi0, eta, eta', eta_c), `nu V` (rho0, omega, phi, J/psi, a_1). The K\* and a_1 couplings come from tau decays, as g_rho in the paper. The neutral-current factors of omega, phi and J/psi follow from the quark couplings with the paper's decay constants and are smaller than in its table (see `correction_factor`). `l rho`, `nu rho0` and `l K*` are two mesons of the vector current (the paper's N -> l pi pi, app. B.3, with the form factor of Pythia's tau decays), integrated over their mass from the two-meson threshold and normalised to tau -> rho nu and K\* nu like the narrow width: below m_l + m_V they come from the tail of the V (N -> mu pi pi0 is 0.14 times N -> mu pi at 0.8 GeV), at m_N = 1-5 GeV they are 0.94-1.05 (rho) and 0.88-1.07 (K\*, from 1.1 GeV) times the narrow width, more just above m_l + m_V where that starts from zero;
* for each quark current, the remainder of the inclusive width (quarks with the QCD correction, alpha_s at three loops) over its one-meson channels, if positive and above the lightest states those channels do not cover; for `l u dbar` up to m_N - m_l = 2 GeV the width of the multi-hadron states of tau decays instead (spectral function below; quarks minus mesons, which there jumped between zero and up to ten times that, from 2.2 GeV, where the two agree to 4 %), and likewise for `nu u ubar`, `nu d dbar` and `nu s sbar` up to m_N = 2 GeV (where quarks minus mesons gave nothing for u and d up to 2 GeV and made s sbar jump to its full width at 1.5 GeV; at 2.2 GeV the two agree to 10 - 13 %, 1.4 % of the hadronic width). eta and eta' count to the s sbar current, since the axial current of u ubar and d dbar has no isoscalar part. The quark pair is colour connected (meMode 94 with the V-A matrix element for the charged current, 93 for the neutral one) and fragments into at least two hadrons (Spin, below); the hadrons of `l u dbar` and `nu q qbar` with light quarks follow tau decays and e+ e- data (Hadrons of the remainder, below).

At m_N = m_tau the charged-current channels reproduce tau decays (pi : rho : a_1 : rest).

Hadrons of the remainder: Pythia's string fragmentation is tuned at LEP and fails for hadronic systems of a few GeV: it makes states that the current forbids and too few hadrons. For `l u dbar` it gave, at m_N = m_tau, 51 % pi pi0 (already the `l rho` channel), 11 % eta pi (forbidden by G parity) and 10 % four pions, which are four fifths of these tau decays (PDG). arXiv:2609.07189 (app. C) and arXiv:2609.16104 find the same kind of failure. With `hnl_spin` on, the mass W and the composition of the hadrons of `l u dbar` therefore come from data (`MultiHadrons.hh`): up to W = 1.65 GeV four pions, K Kbar, K Kbar pi, eta pi pi0 and five pions with their branching ratios in tau decays; four pions at all W with the shape of e+ e- -> 4 pi (BaBar, by isospin). Above 1.65 GeV the other three fall as W^-4, a model (arXiv:2609.16104) whose power is `MesonDecays::multi_hadron_power`, and the rest is the string without pi pi, 3 pi, eta pi, eta' pi and these groups.

For the neutral current `nu u ubar` and `nu d dbar` have the hadrons of tau decays rotated in isospin, the vector part (4 pi, K Kbar, eta pi pi) with (1 - 2 sin^2 theta_W)^2 and the axial part (5 pi, 83 % of K Kbar pi) with one; the small isoscalar part is neglected. `nu s sbar` has the vector spectral function of e+ e- -> K\* Kbar with isospin 0, phi eta and phi pi pi (BaBar, arXiv:0710.4451, 1103.3001), and in the axial current, for which there are no data, the f_1(1420) as partner of the a_1 with its decay constant times f_phi / f_rho. The rest is again the string, from 1.6 - 1.65 GeV, without the states of the other channels and those that charge conjugation or isospin forbid (pi0 pi0, eta pi0, eta eta, eta omega, ...). Checks and limitations:

* four pions and the sum of the other states agree with the ALEPH spectral functions (arXiv:1312.1501) to about 10 - 20 % at W = 1.3 - 1.65 GeV. Above, only four pions are constrained by data; the other channels, and above all the composition of the rest (still Pythia's string), are a model without a tested accuracy for HNLs;
* the hadrons of a group are distributed as phase space of a few resonances, isotropic in their rest frame, so that only the lepton and the direction of the hadronic system know the spin of the HNL;
* the vector and axial parts for `nu u ubar` and `nu d dbar` agree with those of ALEPH to 10 - 25 % at 1.25 - 1.65 GeV. `nu s sbar` below 2 GeV is mostly the f_1(1420), a model: without it the total width would be 3 % smaller at m_N = 2 GeV (8 % for tau mixing) and the s sbar width far below that of the quarks. That all of the isoscalar K\* Kbar comes from s sbar is an assumption, too. QCD sum rules (arXiv:0705.0692) give 0.217(27) GeV for its decay constant instead of 0.254: -0.8 % of the total width at 2 GeV (tau mixing: -2 %). The f_1(1285), with 7 - 21 % of the s sbar strength for the mixing angles of 15 - 27 degrees in the literature, is left out: these events would have mostly 4 pi and eta pi pi instead of K Kbar pi;
* the vector parts with electric charges instead of the Z couplings, plus 2 pi, 3 pi and isoscalar 5 pi from data, give the measured R of e+ e- (PDG) within 4 - 9 % from 1.2 to 2 GeV and 5 % (KEDR) up to 2.4 GeV. The part of K Kbar pi pi agrees with BaBar (arXiv:1103.3001, 1403.7593, 1704.05009) to 5 - 20 % at 1.85 - 2.2 GeV, but is 40 - 80 % too small at 1.7 - 1.8 GeV and 40 % too large at 2.4 GeV, and has too few K+ K- pi+ pi- (22 % of it, measured 30 - 45 %) and too many K0 K- pi+ pi0;
* the a_1 of `l a_1` and `nu a_1` decays into three pions only (and 1 % pi gamma), since its width is that of tau -> 3 pi nu and K Kbar pi is a group of the remainder. Pythia gives an a_1 29 % K\* Kbar (about 40 % with its mass-dependent widths), which would count these kaons twice: at m_N = m_tau (mu mixing) K Kbar pi was 0.60 of 3 pi and is 0.020 now, 0.025 in tau decays (PDG 2025), and the fraction of HNL decays with a charged kaon falls from 0.096 to 0.044 there, 0.114 to 0.057 at 2 GeV and 0.165 to 0.130 at 3 GeV. An a_1 from other decays (D -> a_1 K) keeps Pythia's channels, and so does every a_1 with `hnl_spin` off. Below m_N - m_l = 1.23 GeV there are no three pions, since the a_1 of the width is narrow and the remainder has none: for mu mixing `l` 3 pi of about 0.5 % of the total width is missing at 1.2 GeV and 2 % at 1.3 GeV (an estimate, with the shape of Pythia's a_1 normalised to tau -> 3 pi nu);
* `l u sbar` is still plain string fragmentation, with the failures above, and so are all currents with `hnl_spin` off;
* uncertainty from these assumptions, over all HNL decays at 1.5 - 5 GeV (one at a time, in quadrature: f_1(1420) decay constant 0.19 - 0.27 GeV, multi_hadron_power 2 - 6, perturbative level 1.0 - 1.2 and where it is reached, 1.8 - 2.3 GeV, opening of the s sbar rest, range in which the widths join, last term of the QCD correction, string flavour, vector-meson, a_Lund, pT and stop-mass parameters): total width 1 % for mu mixing and 3 % for tau mixing (at 2 GeV; 1 % from 2.5 GeV), mean charged multiplicity 1 - 3 %, fraction of decays with four or more charged particles 2 - 4 % (mu) and 4 - 15 % (tau), with a charged kaon 3 - 7 % from 2.5 GeV on (string flavour and multi_hadron_power) but 7 - 20 % (mu) and 10 - 27 % (tau) at 1.5 - 2 GeV, nearly all from the decay constant of the f_1(1420) (0.19 GeV: -18 % and -23 % at 2 GeV) and, at 2 GeV, the range in which the widths join, all relative. Without the data for the remainder (raw string) the multiplicity was up to 19 % and the four-prong fraction 15 - 85 % lower. Not included: the errors of the tau and e+ e- data, of the decay constants of the one-meson channels and the f_1(1285);
* the remainder is 4, 22, 53, 70 and 80 % of the hadronic width at m_N = 1.5, 2, 3, 4 and 5 GeV (mu mixing): multiplicities and exclusive final states depend on this model there; HNL kinematics do not, and widths and lifetimes only through the rates of these currents below m_N - m_l = 2.2 GeV (against quarks minus mesons the total width changes by up to 3 % through `l u dbar` and, through `nu q qbar`, by -5 % at 1.5 GeV and -1 % at 2 GeV for e and mu mixing, -12 % and -2 % for tau mixing, whose charged current is closed there, and at most +0.6 % below 1.5 GeV).

Spin: `MesonDecays` also decays the HNLs (`hnl_spin`, on by default). The polarisation of the HNL follows from its production in the event (mother and the other daughters, for every production of `MesonDecays` and `TauResonance`); an HNL produced otherwise (particle gun, W, ...) has the helicity `pol()` it is given (|pol| <= 1, Pythia's 9: unpolarised). `NeutrinoDecays` generates every channel with the matrix element of a polarised HNL, Dirac or Majorana (lepton-number conserving and violating decays have opposite angular distributions; summed over the charges a Majorana HNL is isotropic): `l P`, `nu P`, `l V`, `nu V`, `l l' nu` (charged current), `nu l l` (W and Z exchange and their interference), `3 nu`, `l U Dbar` (charged current) and `nu q qbar` (Z, with the chiral couplings of the quark). The quarks shower and fragment in a second Pythia with the fragmentation and shower settings of the first; since an external decay cannot give partons colours, the hadrons (undecayed, Pythia decays them) are the products of the HNL in place of the quarks. The pair is generated with the matrix element from the mass on where the widths start the remainder (`quark_pair_threshold()`): for currents with a c or b quark the open-flavour threshold (D pi 2.01, D K 2.36, D Dbar 3.74, B pi 5.42 GeV), below which these currents are the one-meson channels (D, D\*, D_s, D_s\*, eta_c, J/psi, B), so that Pythia does not turn the pair into D_s pi0 or eta_c pi0 (its isospin-violating last resort); for the light currents the sum of Pythia's constituent masses, which lies above their lightest two hadrons. A lighter pair could only form one meson, which Pythia fragments only if another hadron takes the recoil, which an HNL decay does not have. So every quark channel keeps its branching ratio, also where it opens (`tests/quarks.cpp`); a pair that the shower takes below the lightest two hadrons (a photon, g -> q qbar) is generated again. Where a heavy remainder opens its width is finite at once, so its pairs then lie in a narrow window above the threshold (`l c sbar` just above m_l + 2.36 GeV). In `l rho`, `nu rho` and `l K*` the vector meson decays there into two mesons with the vector current (the form factor of Pythia's tau decays: rho, rho(1450), rho(1700); K*, K*(1410)), and stays in the event record with the mass of the pair, distributed as in the widths (a rho or K\* that decays otherwise, or may not decay, keeps a mass from the same current). With `hnl_spin` off Pythia decays the HNL and the vector meson itself, with the mass of its Breit-Wigner above mMin (0.3 GeV for the rho, 0.645 GeV for the K\*), so below m_l + m_V these channels are generated only in part (mu rho at 0.7 GeV: a quarter of its branching ratio, the rest goes into the other HNL channels) and m(P P) does not follow the current at any mass. Its quark pairs start at the sum of the constituent masses (1.83 GeV for c dbar, 2.0 GeV for c sbar, 3.0 GeV for c cbar); a pair too light for two hadrons fails in the fragmentation, and Pythia decays the HNL again (`forceHadronLevel()`; `next()` redoes the parton and hadron level of the event) into a channel picked anew, so that `l c sbar` comes out 9 % below its branching ratio at 3 GeV, 2.4 % at 4 GeV and 1.1 % at 5 GeV (e and mu mixing; 3 % for tau at 5 GeV), `l c dbar` 13, 4 and 1.6 % (tau: 5 % at 5 GeV), `nu c cbar` 3 % at 5 GeV, and the other channels slightly above. Every other spin-one meson from an HNL (D*, D_s*, omega, phi, J/psi, a_1, and the other decays of rho and K*) decays when Pythia reaches it, with the correlation to the lepton and the spin of the HNL along the whole chain (a_1 -> rho pi, rho -> pi pi): into two pseudoscalars, a pseudoscalar and a photon, a lepton pair, three pseudoscalars, or a spin-one meson and a pseudoscalar, with the channel and the masses picked as Pythia would (its mass-dependent widths for the a_1 and K*); the other channels (J/psi -> hadrons, omega -> pi0 e+ e-) go to Pythia, so that the branching ratios stay those of Pythia, except for the a_1 of `l a_1` and `nu a_1`, which decays without kaons (above). For B0 -> D- mu+ N at 1 GeV the helicity of the HNL is -0.74 and the muon of N -> mu- pi+ has <cos theta> = +0.25 along the HNL direction (`tests/spin.cpp`). The tau of tau -> N X is polarised by its production in the event as well, decayed by Pythia (P -> tau nu: helicity -1 for tau+; B, B_s, B_c, Lambda_b -> h tau nu with the form factors of `matrix_element()`, also if the hadron has no HNL channels; the other b hadron -> h tau nu, e.g. B -> a_1, f_2, B_c -> psi(2S) and the partonic Omega_b decays, with Pythia's free-quark matrix element (meMode 22), with which Pythia generates them (an approximation: for the spin-0 hadrons a_0, f_0, eta_c(2S), 3e-4 of the b-hadron taus, the longitudinal polarisation in the tau nu frame is positive, as in B -> D tau nu, against about -0.25 from the free quark); W -> tau nu: helicity -1 for tau- in the W frame, also after QED radiation; unpolarised otherwise, e.g. Z, Upsilon -> tau tau, and without `hnl_spin`), and its decay and the polarisation of its HNL follow that spin (in tau -> N rho, N K* with the current of the two mesons): from D_s -> tau nu, tau -> N pi the HNL is 1.7 % softer in the D_s frame at 1 GeV, with a quarter instead of a half of the HNLs in the upper half of its energy range. The products of HNLs decayed in `MesonDecays` have Pythia's status 93 (external decay) instead of 91.

Decay HNLs with `next()` or `forceHadronLevel()`. `moreDecays()` with its default `allowPartons = false` replaces the quark pair by a random-flavour pair: the charge is not conserved, and below 1.45 GeV `ParticleDecays::pickHadrons` loops forever.

`patches/pythia8318-ParticleDecays.patch` fixes this in Pythia 8.318 (`patch -p1 < .../pythia8318-ParticleDecays.patch` in the Pythia directory, then `make`): `moreDecays(false)` keeps the quark flavours and the flavour loop has a try limit; `next()` is not affected. HNL decays at 0.5-4.5 GeV then conserve the charge and never hang; so do SM decays, where unpatched `moreDecays()` gives the wrong charge in 43% of B+ and 23% of Lambda_b decays. Up to m_N = 2 GeV the multiplicity agrees with `forceHadronLevel()` to 2%; above, `moreDecays()` picks the hadrons by phase space (charged multiplicity +22% at 3 GeV), so `forceHadronLevel()` stays the better choice there.

## Physics inputs

Last checked against the literature: November 2026. Each value is cited again at its place in the code. Inputs that replace Pythia 8.318 defaults are set in `set_physics_inputs()` (`PhysicsInputs.hh`), called by the resonance constructors.

Semileptonic form factors (`FormFactors.cpp`); FLAG 2024 is arXiv:2411.04268, PDG 2025 the 2025 update of the Review of Particle Physics:

| transition | source | notes |
|---|---|---|
| K -> pi | f_+(0) = 0.9698: FLAG 2024 eq. (72); slopes: FlaviaNet, arXiv:1005.2323, table 10 | quadratic f_+, linear f_0; K+ -> pi0 with delta_SU(2) = 0.029 |
| D -> K | FLAG 2024 table 30 (ETM 17D, HPQCD 21A, FNAL/MILC 22) | lattice only |
| D -> pi | FNAL/MILC 22, arXiv:2212.12648, table XIII | FLAG 2024 gives no shape (ETM/FNAL tension) |
| D+ -> eta, eta' | D -> pi above times the d dbar content, as B+ -> eta, eta' below | 0.84 and 0.70 times B(D+ -> eta (eta') e nu) = 1.11(7) e-3 (2.0(4) e-4) (PDG 2025) |
| D_s -> eta, eta' | LCSR, Duplancic, Melic, arXiv:1508.05287 (eta: as in 1805.08567) | normalised to B(D_s -> eta (eta') e nu) = 2.27 % (8.1e-3) (PDG 2025) |
| D_s -> K | Melikhov, Stech, hep-ph/0001113 | normalised to B(D_s -> K0 e nu) = 2.88e-3 (PDG 2025) |
| D -> K* | Melikhov, Stech, hep-ph/0001113 | normalised to B(D+ -> K*0 e nu) = 5.40 % (PDG 2025); no lattice result |
| D -> rho, D+ -> omega | Melikhov, Stech | normalised to B(D+ -> rho0 (omega) e nu) = 1.87e-3 (1.69e-3) (PDG 2025); D0 -> rho- by isospin 1.00 times its measurement |
| D_s -> K*, phi | Melikhov, Stech | normalised to B(D_s -> K*0 (phi) e nu) = 2.05e-3 (2.34 %) (PDG 2025) |
| B -> pi | FLAG 2024 table 50 | lattice and B-factory data; \|V_ub\| of the fit 3.61e-3 |
| B_s -> K | FLAG 2024 table 40 | lattice only |
| B -> D | FLAG 2024 table 52 | lattice and data; \|V_cb\| of the fit 40.0e-3 |
| B_s -> D_s | HPQCD 19, arXiv:1906.00701, table VIII | as FLAG 2024 table 46 |
| B -> D* | FLAG 2024 table 53 (N_f = 2+1) in the BGL form of FNAL/MILC 21, arXiv:2105.14019 | lattice and data; \|V_cb\| of the fit 39.23e-3 |
| B_s -> D_s* | HPQCD 21B, arXiv:2105.11433, table XIII | HPQCD 23 publishes no coefficients |
| B -> rho, B+ -> omega | BSZ, arXiv:1503.05534, table 14 | LCSR; with the global-fit \|V_ub\| 1.31 (rho) and 1.46 (omega) times the measured branching ratios |
| B+ -> eta, eta' | B -> pi above times the u ubar content, mixing angle 39.3 deg of Feldmann, Kroll, Stech, hep-ph/9802409 | 1.08 and 0.75 times B(B+ -> eta (eta') l nu) = 3.5(4) (2.4(7)) e-5 (PDG 2025) |
| B_s -> K* | BSZ, table 15 | LCSR and lattice |
| B -> D\*\*, B_s -> D_s\*\* (D_0\*, D_1(2430), D_1(2420), D_2\*) | Leibovich, Ligeti, Stewart, Wise, hep-ph/9705467, to O(Lambda/m_c,b), with the fit of Bernlochner, Ligeti, arXiv:1606.09300 (approximation C) | B+ -> D\*\* l nu are 1.17 times the averages of its table V (1.61 % together) with the global \|V_cb\|, equal to them with 0.0387; B_s with its Lambda-bar_s (less certain for D_s0\*(2317), D_s1(2460)) |
| B_c -> eta_c | Ivanov, Korner, Santorelli, hep-ph/0007169 | quark model; no lattice result |
| B_c -> J/psi | HPQCD 20, arXiv:2007.06957, table XVI | HPQCD 25 (arXiv:2503.15090) agrees in the total rate |
| B_c -> B_s(*), B(*)0, D(*)0 | Ivanov, Korner, Santorelli, hep-ph/0007169 (B_s(*): fits of table VIII; others: pole through their f(0) and f(q^2_max)) | quark model; Gamma(B_c -> B_s (B0) l nu) is 0.89 (1.08) times the lattice result of HPQCD, arXiv:2003.00914 |
| Lambda_b -> Lambda_c | Detmold, Lehner, Meinel, arXiv:1503.01421 | still the latest lattice result |
| Lambda_b -> p | Detmold, Lehner, Meinel, arXiv:1503.01421 | lattice; Gamma / \|V_ub\|^2 = 25.7 (e, mu), 17.7 (tau) ps^-1 as there |
| Lambda_b -> Lambda_c(2595), Lambda_c(2625) | HQET to O(alpha_s, Lambda/m_c,b) of Papucci, Robinson, arXiv:2105.09330, with the Isgur-Wise parameters fitted as there to the twelve quark-model (Pervin, Roberts, Capstick) points of its fig. 1: sigma(1) = 0.921, sigma' = -1.71, sigma_1-hat = 0.66 GeV, phi_c-hat = 0.35 GeV | its printed eq. (31) values give 10-16 % more rate than its own figure and f(Lambda_c*); these reproduce f and R to 5 %. Quark-model normalisation, about +-30 % (CDF's measured ratios +-45 %); the lattice QCD form factors (Meinel, Rendon, arXiv:2103.08775, 2107.13140) cover only w < 1.05 |
| Xi_b -> Xi_c | Lambda_b -> Lambda_c above (flavour SU(3)) | no lattice result |
| Lambda_c -> Lambda | Meinel, arXiv:1611.09696 | lattice; 1.07 (1.06) times B(Lambda_c -> Lambda e (mu) nu) = 3.56(13) (3.48(17)) % of PDG 2025 |

For vector daughters A_0 is shifted by a constant so that A_0(0) = A_3(0) holds exactly (by at most 2.5 %, for B_s -> K*), see `FormFactors.hh`. The Melikhov-Stech shapes use their sigma_2 with a plus sign, as in their paper (1805.08567 has a minus sign).

Decay constants (`decay_constant()` in `ResonanceWidths.cpp`, conventions of 1805.08567):

| meson | value | source |
|---|---|---|
| pi+, pi0 | 130.2 MeV | FLAG 2024 eq. (79) |
| K+ | 155.7 MeV | FLAG 2024 eq. (80) |
| D+ | 212.0 MeV | FLAG 2024 eq. (129) |
| D_s | 249.9 MeV | FLAG 2024 eq. (130) |
| B+ | 189.4 MeV | FNAL/MILC 17 in FLAG 2024 table 33 |
| B_c | 427 MeV | HPQCD, arXiv:1207.0994 |
| eta, eta' | 81.7, -94.7 MeV | 1805.08567 eqs. (C.11), (C.12) |
| eta_c | 398.1 MeV / sqrt(2) | HPQCD, arXiv:2005.01845 |
| rho | 0.162 GeV^2 | 1805.08567, from tau -> rho nu |
| D*, D_s* | f = 223.5, 268.8 MeV, times the mass | ETMC, arXiv:1707.04529 |
| omega, phi, J/psi | 0.153, 0.234, 1.29 GeV^2 | 1805.08567 table 9 |
| K*, a_1 | 0.1814, 0.2839 GeV^2 | tau branching ratios of PDG 2025 |

Pythia 8.318 defaults replaced in `set_physics_inputs()`:

| quantity | value | source |
|---|---|---|
| \|V_CKM\| | global fit, e.g. V_ub = 3.732e-3, V_cb = 41.83e-3 | PDG 2025 CKM review eq. (12.27) |
| c tau of pi+, K+, K_L, K_S, D, D_s, B, B_s, B_c, Lambda_b, Lambda_c | e.g. B_c 0.15289 mm | PDG 2025 |
| branching ratios into tau of D_s, D+, B+, B0 | D_s -> tau nu 5.39 %, B+ (B0) -> tau nu X 2.52 (2.33) %, of which D tau nu 0.86 (0.80) %, D* tau nu 1.47 (1.37) % | PDG 2025 |

Kept from Pythia: masses, V -> e+ e- branching ratios (within 2 % of PDG 2025), sin^2 theta_W. alpha_s(m_Z) = 0.118 in `ResonanceWidths.cpp`.

The global-fit \|V_cb\| and \|V_ub\| are above the exclusive values of the B -> D(*) and B -> pi fits (inclusive-exclusive tension), so these channels are 7-14 % above the measured branching ratios; with the \|V\| of their fits they agree (`tests/widths.cpp`). Pythia limits V_cb to [0.0418, 0.0426].

## Licence

Copyright (C) 2018-2026 Jan Hajer, Federico Leo Redi

GNU General Public License, version 2 or (at your option) any later version (`LICENSE`), as Pythia 8.
