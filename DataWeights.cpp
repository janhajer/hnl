#include <cmath>

#include "DataWeights.hh"

namespace hnl {

namespace {

bool is_weak_b_hadron(int id) {
    return id == 511 || id == 521 || id == 531 || id == 541 || id == 5122 || id == 5132 || id == 5232 || id == 5332;
}

bool is_weak_c_hadron(int id) {
    return id == 411 || id == 421 || id == 431 || id == 4122 || id == 4132 || id == 4232 || id == 4332;
}

double b_weight(int id, double pT) {
    double const sigma = 1. / 1.47;
    switch (id) {
        case 511 : case 521 : return 0.57;
        case 531 : return 0.61;
        case 541 : return 1.5;
        case 5122 : return 0.57 / 0.044 * (0.0793 + std::exp(-1.022 - 0.107 * pT));
        default : return sigma;
    }
}

double c_weight(int id) {
    switch (id) {
        case 421 : return 1.03;
        case 411 : return 0.89;
        case 431 : return 0.97;
        case 4122 : return 7.3;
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
