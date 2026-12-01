#include <cmath>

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

double b_weight(int id, double pT) {
    using namespace pdg;
    double const sigma = 1. / 1.47;
    switch (id) {
        case B_0 : case B_plus : return 0.57;
        case B_s : return 0.61;
        case B_c : return 1.5;
        case Lambda_b : return 0.57 / 0.044 * (0.0793 + std::exp(-1.022 - 0.107 * pT));
        default : return sigma;
    }
}

double c_weight(int id) {
    using namespace pdg;
    switch (id) {
        case D_0 : return 1.03;
        case D_plus : return 0.89;
        case D_s : return 0.97;
        case Lambda_c : return 7.3;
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
    if (b_line > 0) return b_weight(event[b_line].idAbs(), event[b_line].pT());
    if (c_line > 0) return c_weight(event[c_line].idAbs());
    return 1.;
}

}
