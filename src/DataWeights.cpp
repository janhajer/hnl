#include <algorithm>
#include <cmath>
#include <vector>

#include "DataWeights.hh"
#include "id.hh"

namespace hnl {

namespace {

bool is_weak_b_hadron(int id) {
    using namespace pdg;
    return id == B_0 || id == B_plus || id == B_s || id == B_c || id == Lambda_b || id == Xi_b_minus || id == Xi_b_0 || id == Omega_b;
}

bool is_weak_c_hadron(int id) {
    using namespace pdg;
    return id == D_plus || id == D_0 || id == D_s || id == Lambda_c || id == Xi_c_0 || id == Xi_c_plus || id == Omega_c;
}

// values on the centres of (pT, |y|) bins, interpolated bilinearly and constant beyond the outer centres
struct Grid {
    std::vector<double> pT, y;              // bin centres [GeV], |y|
    std::vector<std::vector<double>> value; // [pT][y]
    double at(double pT_now, double y_now) const {
        auto locate = [](std::vector<double> const& axis, double x, int& i, double& f) {
            if (x <= axis.front()) { i = 0; f = 0.; return; }
            if (x >= axis.back()) { i = axis.size() - 2; f = 1.; return; }
            i = std::upper_bound(axis.begin(), axis.end(), x) - axis.begin() - 1;
            f = (x - axis[i]) / (axis[i + 1] - axis[i]);
        };
        int i, j;
        double f, g;
        locate(pT, pT_now, i, f);
        locate(y, std::abs(y_now), j, g);
        return (1. - f) * ((1. - g) * value[i][j] + g * value[i][j + 1]) + f * ((1. - g) * value[i + 1][j] + g * value[i + 1][j + 1]);
    }
};

// Pythia / data of B+- (sum of charges), Pythia 8.318 Monash SoftQCD:nonDiffractive (HardQCD:all pT^4-biased above 10 GeV,
// scaled to it at 10-17 GeV) against LHCb arXiv:1710.04921 (13 TeV, d2sigma/dpT dy, 2 < y < 4.5; the five y bins merged
// above 10 GeV, where they agree) and CMS arXiv:1609.00873 (13 TeV, |y| < 1.45 for 10-17 GeV, < 2.1 above). Below 10
// GeV at |y| < 2 there is no measurement: the values of 2 < y < 2.5. pT bins 0-2, 2-4, 4-6, 6-8, 8-10, 10-17, 17-24,
// 24-40, 40-100 GeV (LHCb up to 40); |y| bins |y| < 2.1, 2-2.5, ..., 4-4.5. Statistical and systematic uncertainties
// 5-15 % per bin; CMS at 7 TeV (arXiv:1101.0131) gives 1.5-2.4 at |y| < 2.4, pT 5-30 GeV, so +-20 % between experiments.
Grid const b_ratio{{1., 3., 5., 7., 9., 13.5, 20.5, 32., 70.}, {1.05, 2.25, 2.75, 3.25, 3.75, 4.25}, {
    {1.62, 1.62, 1.52, 1.53, 1.64, 1.90},
    {1.53, 1.53, 1.45, 1.41, 1.46, 1.71},
    {1.63, 1.63, 1.57, 1.60, 1.48, 1.76},
    {2.03, 2.03, 1.69, 1.92, 2.08, 1.97},
    {2.13, 2.13, 1.94, 2.15, 2.14, 2.82},
    {1.21, 2.23, 2.23, 2.23, 2.23, 2.23},
    {1.41, 1.80, 1.80, 1.80, 1.80, 1.80},
    {1.14, 1.54, 1.54, 1.54, 1.54, 1.54},
    {1.04, 1.54, 1.54, 1.54, 1.54, 1.54}}};

// data / Pythia of prompt D0, D+, D_s: LHCb arXiv:1510.01707 (13 TeV, 2 < y < 4.5, pT < 8 or 15 GeV, empty bins from the
// nearest) and ALICE arXiv:2308.04877 (13 TeV, |y| < 0.5, pT < 1 and > 1 GeV). pT bins 0-1, 1-2, 2-3, 3-4, 4-6, 6-8, 8-15
// GeV; |y| bins |y| < 0.5, 2-2.5, ..., 4-4.5
std::vector<double> const c_pT{0.5, 1.5, 2.5, 3.5, 5., 7., 11.5}, c_y{0.25, 2.25, 2.75, 3.25, 3.75, 4.25};
Grid const D0_weight{c_pT, c_y, {
    {1.169, 1.012, 1.168, 1.252, 1.230, 1.111},
    {1.006, 1.084, 1.222, 1.270, 1.254, 1.139},
    {1.006, 0.945, 1.052, 1.061, 1.043, 0.904},
    {1.006, 0.825, 0.901, 0.855, 0.860, 0.751},
    {1.006, 0.735, 0.770, 0.755, 0.720, 0.498},
    {1.006, 0.686, 0.767, 0.733, 0.608, 0.498},
    {1.006, 0.680, 0.766, 0.698, 0.608, 0.498}}};
Grid const D_plus_weight{c_pT, c_y, {
    {1.559, 0.840, 1.280, 0.936, 0.914, 0.753},
    {0.857, 0.840, 0.872, 0.990, 0.957, 0.893},
    {0.857, 0.677, 0.826, 0.816, 0.784, 0.720},
    {0.857, 0.627, 0.732, 0.700, 0.653, 0.561},
    {0.857, 0.594, 0.640, 0.607, 0.567, 0.531},
    {0.857, 0.578, 0.592, 0.551, 0.547, 0.507},
    {0.857, 0.576, 0.553, 0.550, 0.547, 0.507}}};
Grid const D_s_weight{c_pT, c_y, {
    {0.971, 0.611, 1.047, 1.176, 1.178, 1.600},
    {0.956, 0.611, 1.047, 1.176, 1.178, 1.600},
    {0.956, 0.939, 1.110, 1.172, 1.113, 0.834},
    {0.956, 0.822, 0.961, 0.968, 0.901, 0.726},
    {0.956, 0.785, 0.917, 0.790, 0.797, 0.689},
    {0.956, 0.784, 0.742, 0.793, 0.655, 0.571},
    {0.956, 0.784, 0.742, 0.793, 0.655, 0.571}}};

double b_weight(int id, double pT, double y) {
    using namespace pdg;
    double B = 1. / b_ratio.at(pT, y); // B+, B0
    switch (id) {
        case B_0 : case B_plus : return B;
        case B_s : return B * 0.61 / 0.57;
        case B_c : return B * 1.5 / 0.57;
        case Lambda_b : return B / 0.044 * (0.0793 + std::exp(-1.022 - 0.107 * pT));
        default : return B * 1.19; // b production only: Pythia's f_u is 1.19 times LHCb's
    }
}

double c_weight(int id, double pT, double y) {
    using namespace pdg;
    switch (id) {
        case D_0 : return D0_weight.at(pT, y);
        case D_plus : return D_plus_weight.at(pT, y);
        case D_s : return D_s_weight.at(pT, y);
        case Lambda_c : { // ALICE 7.3 at |y| < 0.5, LHCb 1.8 at 2 < y < 4.5 (7 TeV), linear in |y| between
            double a = std::clamp((std::abs(y) - 0.25) / 2., 0., 1.);
            return 7.3 * (1. - a) + 1.8 * a;
        }
        default : return 1.;
    }
}

}

double data_weight(Pythia8::Event const& event, int line) {
    int b_line = 0, c_line = 0;
    // up the decay chain: decay products have status 91-99 and their mother is the decayed particle
    for (int now = line; now > 0; now = event[now].mother1()) {
        auto id = event[now].idAbs();
        if (is_weak_b_hadron(id)) b_line = now;
        if (is_weak_c_hadron(id)) c_line = now;
        if (event[now].statusAbs() < 91 || event[now].statusAbs() > 99) break;
    }
    if (b_line > 0) return b_weight(event[b_line].idAbs(), event[b_line].pT(), event[b_line].y());
    if (c_line > 0) return c_weight(event[c_line].idAbs(), event[c_line].pT(), event[c_line].y());
    return 1.;
}

}
