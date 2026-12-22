// Form factors against values published with the fits, and the kinematic constraints at q^2 = 0.

#include <cmath>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "FormFactors.hh"
#include "id.hh"
#include "util/math.hh"

using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;
using hnl::sqr;

namespace {

auto f_plus(int from, int to, double q2) {
    return hnl::pseudoscalar_form_factors(from, to, q2, 0., 0.)[0];
}

auto f_0(int from, int to, double q2) {
    return hnl::pseudoscalar_form_factors(from, to, q2, 0., 0.)[1];
}

}

TEST_CASE("D -> pi reproduces FNAL/MILC 22, table XIV", "[form factors]") {
    using namespace hnl::pdg;
    auto q2_max = sqr(1.86483 - 0.1349768);
    CHECK_THAT(f_plus(D_0, pi_plus, 0.), WithinRel(0.6300, 1e-4));
    CHECK_THAT(f_plus(D_0, pi_plus, q2_max), WithinRel(3.119, 5e-3));
    CHECK_THAT(f_0(D_0, pi_plus, q2_max), WithinRel(1.2783, 5e-3));
}

TEST_CASE("D -> K reproduces the FLAG 2024 f_+(0), eq. (138)", "[form factors]") {
    using namespace hnl::pdg;
    CHECK_THAT(f_plus(D_0, K_plus, 0.), WithinRel(0.7430, 3e-3)); // within its uncertainty 0.0027
}

TEST_CASE("B_s -> D_s reproduces HPQCD 19, appendix A", "[form factors]") {
    using namespace hnl::pdg;
    auto q2_max = sqr(5.3669 - 1.9683);
    CHECK_THAT(f_plus(B_s, D_s, 0.), WithinRel(0.666, 1e-4));
    CHECK_THAT(f_plus(B_s, D_s, q2_max), WithinRel(1.209, 1e-2));
    CHECK_THAT(f_0(B_s, D_s, q2_max), WithinRel(0.917, 1e-2));
}

TEST_CASE("pseudoscalar form factors satisfy f_+(0) = f_0(0)", "[form factors]") {
    using namespace hnl::pdg;
    for (auto [from, to] : {std::pair{K_L, pi_plus}, {K_plus, pi_0}, {D_plus, K_0}, {D_0, K_plus}, {D_plus, pi_0}, {D_0, pi_plus}, {D_s, eta},
                            {B_0, pi_plus}, {B_plus, pi_0}, {B_s, K_plus}, {B_0, D_plus}, {B_plus, D_0}, {B_s, D_s}}) {
        INFO(from << " -> " << to);
        CHECK_THAT(f_plus(from, to, 0.), WithinRel(f_0(from, to, 0.), 1e-10));
    }
}

TEST_CASE("B -> pi f_0 has no B* pole", "[form factors]") {
    using namespace hnl::pdg;
    // the BCL fit of FLAG 2024 (appendix B.3.2) has no pole in f_0; with the former pole f_0(q2_max) was 5.7
    auto q2_max = sqr(5.27934 - 0.1349768);
    CHECK(f_0(B_0, pi_plus, q2_max) < 1.5);
}

TEST_CASE("B -> D* reproduces F(1) of FNAL/MILC 21, eq. (216) of FLAG 2024", "[form factors]") {
    using namespace hnl::pdg;
    auto m_B = 5.280, m_V = 2.010, r = m_V / m_B; // the masses of the BGL fit
    auto A_1 = hnl::vector_form_factors(B_0, D_star_plus, sqr(m_B - m_V), m_B, m_V)[2];
    auto h_A1 = A_1 * (1. + r) / (2. * std::sqrt(r)); // A_1(w = 1) = R* h_A1(1), R* = 2 sqrt(r) / (1 + r)
    CHECK_THAT(h_A1, WithinRel(0.909, 2e-2)); // within its uncertainty 0.017
}

TEST_CASE("vector form factors satisfy A_0(0) = A_3(0) with a small shift", "[form factors]") {
    using namespace hnl::pdg;
    struct Transition {
        int from, to;
        double m_from, m_to;
    };
    for (auto t : {Transition{D_plus, K_star_0, 1.86966, 0.89555}, {B_0, D_star_plus, 5.27966, 2.01026}, {B_0, rho_plus, 5.27966, 0.77526}, {B_plus, omega, 5.27934, 0.78266},
                   {B_s, D_s_star, 5.36692, 2.1122}, {B_s, K_star_plus, 5.36692, 0.89167}, {B_c, J_psi, 6.27447, 3.0969}, {D_plus, rho_0, 1.86966, 0.77526},
                   {D_0, rho_plus, 1.86484, 0.77526}, {D_plus, omega, 1.86966, 0.78266}, {D_s, K_star_0, 1.96835, 0.89555}, {D_s, phi, 1.96835, 1.019461},
                   {B_c, B_s_star, 6.27447, 5.4154}, {B_c, B_star_0, 6.27447, 5.32471}, {B_c, D_star_0, 6.27447, 2.00685}}) {
        INFO(t.from << " -> " << t.to);
        auto ff = hnl::vector_form_factors(t.from, t.to, 0., t.m_from, t.m_to);
        auto A_3 = ((t.m_from + t.m_to) * ff[2] - (t.m_from - t.m_to) * ff[3]) / (2. * t.m_to);
        CHECK_THAT(ff[1], WithinRel(A_3, 1e-10));
        // the fits satisfy the constraint to their precision: the shift is a few % of A_0 at most
        CHECK(std::abs(hnl::A_0_shift(t.from, t.to, t.m_from, t.m_to)) < 0.04 * std::abs(ff[1])); // A_0 < 0 in the c-quark decays of B_c
    }
}

TEST_CASE("BSZ and BGL A_2 are finite and smooth across the fit zero-recoil point", "[form factors]") {
    struct Fit {
        int from, to;
        double m_B, m_V;
    };
    for (auto fit : {Fit{hnl::pdg::B_0, hnl::pdg::rho_plus, 5.27963, 0.77526}, Fit{hnl::pdg::B_plus, hnl::pdg::omega, 5.27963, 0.78266},
                     Fit{hnl::pdg::B_s, hnl::pdg::K_star_plus, 5.36689, 0.89167}, Fit{hnl::pdg::B_plus, hnl::pdg::D_star_0, 5.280, 2.010}}) {
        INFO(fit.from << " -> " << fit.to);
        auto t_minus = sqr(fit.m_B - fit.m_V);
        auto a2 = [&](double q2) { return hnl::vector_form_factors(fit.from, fit.to, q2, fit.m_B, fit.m_V)[3]; };
        for (double dq2 : {-2e-3, -1e-4, 0., 1e-4, 2e-3}) {
            auto val = a2(t_minus + dq2);
            CHECK(std::isfinite(val));
            CHECK(val > 0.);
        }
        CHECK(std::abs(a2(t_minus + 1e-4) - a2(t_minus - 1e-4)) < 1e-2 * a2(t_minus));
        CHECK_THAT(a2(t_minus - 1.001e-3), WithinRel(a2(t_minus - 0.999e-3), 1e-3));
        CHECK_THAT(a2(t_minus + 1.001e-3), WithinRel(a2(t_minus + 0.999e-3), 1e-3));
    }
}
