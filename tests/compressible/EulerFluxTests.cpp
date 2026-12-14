#include "../support/TestUtils.hpp"
#include "cfd/compressible/fluxes/EulerFlux.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace
{
using cfd::test::require;
using cfd::test::require_near;
using cfd::test::require_throws;
constexpr double tolerance{1.0e-12};
constexpr cfd::ConservativeState left{2.0, 6.0, 8.0, 35.0};  // ux=3, ur=4, p=10 at gamma=2.
constexpr cfd::ConservativeState right{1.0, -1.0, 2.0, 6.5}; // ux=-1, ur=2, p=4.
constexpr std::array interior_fluxes{cfd::EulerNumericalFlux::Rusanov, cfd::EulerNumericalFlux::Hllc,
                                     cfd::EulerNumericalFlux::Hlle, cfd::EulerNumericalFlux::Slau2,
                                     cfd::EulerNumericalFlux::AusmPlusUp};

cfd::EulerBoundFlux bind(const cfd::EulerNumericalFlux method)
{
    cfd::EulerFluxOptions options{method};
    if (method == cfd::EulerNumericalFlux::AusmPlusUp)
        options.ausm_plus_up = cfd::EulerAusmPlusUpOptions{.1};
    return cfd::select_euler_flux(options);
}

void require_flux(const cfd::EulerFlux &actual, const cfd::EulerFlux &expected)
{
    require_near(actual.mass, expected.mass, tolerance, "Incorrect mass flux.");
    require_near(actual.momentum_x, expected.momentum_x, tolerance, "Incorrect x momentum flux.");
    require_near(actual.momentum_r, expected.momentum_r, tolerance, "Incorrect r momentum flux.");
    require_near(actual.energy, expected.energy, tolerance, "Incorrect energy flux.");
}

void test_analytical_physical_fluxes()
{
    const cfd::CaloricallyPerfectGas gas{2.0, 3.0};
    require_flux(cfd::compute_physical_euler_flux(left, {1.0, 0.0}, gas), {6.0, 28.0, 24.0, 135.0});
    require_flux(cfd::compute_physical_euler_flux(left, {0.0, 1.0}, gas), {8.0, 24.0, 42.0, 180.0});
    require_flux(cfd::compute_physical_euler_flux(left, {0.6, 0.8}, gas), {10.0, 36.0, 48.0, 225.0});
    require_flux(cfd::compute_physical_euler_flux(left, {-0.6, -0.8}, gas), {-10.0, -36.0, -48.0, -225.0});
    const cfd::CaloricallyPerfectGas other_gas{1.4, 17.0};
    require_flux(cfd::compute_physical_euler_flux(left, {1.0, 0.0}, other_gas), {6.0, 22.0, 24.0, 117.0});
    require_flux(cfd::compute_physical_euler_flux({2.0, 0.0, 0.0, 10.0}, {0.6, 0.8}, gas), {0.0, 6.0, 8.0, 0.0});
}

void test_uniform_state_consistency_and_wave_speed()
{
    const cfd::CaloricallyPerfectGas gas{2.0, 3.0};
    const auto x{cfd::compute_rusanov_flux(left, left, {1.0, 0.0}, gas)};
    require_flux(x.flux, {6.0, 28.0, 24.0, 135.0});
    require_near(x.maximum_wave_speed, 3.0 + std::sqrt(10.0), tolerance, "Incorrect x signal speed.");
    const auto r{cfd::compute_rusanov_flux(left, left, {0.0, 1.0}, gas)};
    require_flux(r.flux, {8.0, 24.0, 42.0, 180.0});
    require_near(r.maximum_wave_speed, 4.0 + std::sqrt(10.0), tolerance, "Incorrect r signal speed.");
    const auto oblique{cfd::compute_rusanov_flux(left, left, {0.6, 0.8}, gas)};
    require_flux(oblique.flux, {10.0, 36.0, 48.0, 225.0});
    require_near(oblique.maximum_wave_speed, 5.0 + std::sqrt(10.0), tolerance, "Incorrect oblique signal speed.");
    require_flux(oblique.flux, cfd::compute_physical_euler_flux(left, {0.6, 0.8}, gas));
}

void test_different_states_with_independent_reference()
{
    const cfd::CaloricallyPerfectGas gas{2.0, 3.0};
    const double speed{3.0 + std::sqrt(10.0)};
    const auto result{cfd::compute_rusanov_flux(left, right, {1.0, 0.0}, gas)};
    // FnL=[6,28,24,135], FnR=[-1,5,-2,-10.5], deltaU=[-1,-7,-6,-28.5].
    require_flux(result.flux, {2.5 + 0.5 * speed, 16.5 + 3.5 * speed, 11.0 + 3.0 * speed, 62.25 + 14.25 * speed});
    require_near(result.maximum_wave_speed, speed, tolerance, "Left signal speed must dominate.");

    const double oblique_speed{5.0 + std::sqrt(10.0)};
    const auto oblique{cfd::compute_rusanov_flux(left, right, {0.6, 0.8}, gas)};
    require_flux(oblique.flux, {5.5 + 0.5 * oblique_speed, 18.7 + 3.5 * oblique_speed, 26.6 + 3.0 * oblique_speed,
                                117.75 + 14.25 * oblique_speed});
    const cfd::ConservativeState fast_right{1.0, 20.0, 0.0, 204.0};
    const double right_speed{20.0 + std::sqrt(8.0)};
    const auto right_dominant{cfd::compute_rusanov_flux(left, fast_right, {1.0, 0.0}, gas)};
    require_near(right_dominant.maximum_wave_speed, right_speed, tolerance, "Right signal speed must dominate.");
    require_flux(right_dominant.flux, {13.0 + 0.5 * right_speed, 216.0 - 7.0 * right_speed, 12.0 + 4.0 * right_speed,
                                       2147.5 - 84.5 * right_speed});
}

void test_interior_flux_contract()
{
    using namespace cfd;
    const cfd::CaloricallyPerfectGas gas{2.0, 3.0};
    const auto a{gas.to_conservative({1.0, 0.7, 0.3, 1.0})};
    const auto b{gas.to_conservative({0.5, -0.2, 0.4, 0.5})};
    constexpr Vector2 axial{1.0, 0.0};
    for (const auto method : interior_fluxes)
    {
        const auto kernel{bind(method)};
        const auto axial_flux{kernel(a, b, axial, gas)};
        for (const Vector2 normal : {axial, Vector2{0.0, 1.0}, Vector2{0.6, 0.8}, Vector2{-0.6, 0.8}})
        {
            const auto rotate = [&](const ConservativeState &u) {
                return ConservativeState{u.density, normal.x * u.momentum_x - normal.y * u.momentum_r,
                                         normal.y * u.momentum_x + normal.x * u.momentum_r, u.total_energy_density};
            };
            const auto l{rotate(a)}, r{rotate(b)};
            require_flux(kernel(l, l, normal, gas).flux, compute_physical_euler_flux(l, normal, gas));
            const auto forward{kernel(l, r, normal, gas)};
            const auto reverse{kernel(r, l, {-normal.x, -normal.y}, gas)};
            const auto &f{axial_flux.flux};
            require_flux(forward.flux, {f.mass, normal.x * f.momentum_x - normal.y * f.momentum_r,
                                        normal.y * f.momentum_x + normal.x * f.momentum_r, f.energy});
            require_flux(reverse.flux, {-forward.flux.mass, -forward.flux.momentum_x, -forward.flux.momentum_r,
                                        -forward.flux.energy});
            const double bound{0.7 + std::sqrt(2.0)}; // Both sound speeds are sqrt(2).
            require(std::isfinite(forward.maximum_wave_speed) && forward.maximum_wave_speed >= bound - tolerance,
                    "The CFL bound must cover the input acoustic spectra on this fixture.");
            require_near(forward.maximum_wave_speed, axial_flux.maximum_wave_speed, tolerance, "Rotate the CFL bound.");
            require_near(forward.maximum_wave_speed, reverse.maximum_wave_speed, tolerance, "Reverse the CFL bound.");
            require(forward.fallback_reason == EulerHllcFailure::None, "The default kernels never rescue silently.");
        }
    }
}

void test_stationary_contact_is_diffusive()
{
    const cfd::CaloricallyPerfectGas gas{2.0, 3.0};
    // Equal p=2 and zero velocity, different density. Rusanov intentionally
    // diffuses the contact: lambda=2, mass flux=-lambda*(4-1)/2=-3.
    const auto result{cfd::compute_rusanov_flux({1.0, 0.0, 0.0, 2.0}, {4.0, 0.0, 0.0, 2.0}, {1.0, 0.0}, gas)};
    require_flux(result.flux, {-3.0, 2.0, 0.0, 0.0});
    require_near(result.maximum_wave_speed, 2.0, tolerance, "Incorrect stationary contact speed.");
}

void test_slau2_limits_and_arithmetic()
{
    using namespace cfd;
    const CaloricallyPerfectGas gas{2, 1};
    constexpr Vector2 n{1, 0};
    const auto state = [&](double rho, double ux, double ur, double p) {
        return gas.to_conservative({rho, ux, ur, p});
    };
    const auto still{state(1, 0, 0, .5)};
    require_flux(compute_slau2_flux(still, state(4, 0, 0, .5), n, gas).flux, {0, .5, 0, 0});
    require_flux(compute_slau2_flux(state(1, 0, 3, .5), state(2, 0, -4, .5), n, gas).flux, {0, .5, 0, 0});
    // At rest chi=1 and both pressure weights equal one half. Wave speed is
    // the larger input sound speed, distinct from the mean used by SLAU2.
    const auto jump{compute_slau2_flux(still, state(1, 0, 0, 2), n, gas)};
    require_flux(jump.flux, {-.5, 1.25, 0, -2});
    require_near(jump.maximum_wave_speed, 2, tolerance, "SLAU2 uses the input acoustic envelope.");

    // Opposing supersonic traces in expansion: g=1, chi=0, m=0.
    // The pressure correction is negative. This is no intermediate gas state.
    EulerSlau2Interface expansion;
    require_flux(compute_slau2_flux(state(1, -3, 0, .5), state(1, 2, 0, .5), n, gas, &expansion).flux,
                 {0, .5 - std::sqrt(6.5), 0, 0});
    require(expansion.expansion == 1 && expansion.chi == 0 && expansion.pressure < 0,
            "Strong expansion must retain the unmodified signed pressure flux.");
    const double delta{std::ldexp(1.0, -32)};
    const auto near_expansion{compute_slau2_flux(state(1, -1 + delta, 0, .5), state(1, 1 - 2 * delta, 0, .5), n, gas)};
    const double tiny_mass{-.5 * delta * delta * (3 - 2 * delta)};
    require(std::abs(near_expansion.flux.mass / tiny_mass - 1) < 1e-6,
            "The nonzero mass rate near the fully outgoing sonic limit must survive cancellation.");
    const auto fast{state(1, 2, .5, .5)};
    // Both traces supersonic in the same direction. Pressure and transported
    // state are upwind, but mass uses the density-weighted normal speed.
    const auto coflow{compute_slau2_flux(fast, state(3, 4, -.5, .5), n, gas)};
    require_flux(coflow.flux, {3.5, 7.5, 1.75, 3.5 * 3.125});
    const auto huge_ratio{compute_slau2_flux(still, state(1e-80, 0, 0, 1e-80), n, gas)};
    require(std::isfinite(huge_ratio.flux.energy), "Dilute but representable trace must be usable.");
    const auto huge{state(1e306, 12, 0, 1e304)};
    EulerSlau2Interface untouched;
    untouched.pressure = 1234;
    require_throws<EulerSlau2ModelError>([&] { (void)compute_slau2_flux(huge, huge, n, gas, &untouched); },
                                         "Unrepresentable SLAU2 energy flux must be diagnosed.");
    require(untouched.pressure == 1234, "A failed SLAU2 flux must not publish diagnostics.");
    require_throws<std::invalid_argument>(
        [] { (void)select_euler_flux({EulerNumericalFlux::Slau2, EulerHllcFallback::Hlle}); },
        "SLAU2 does not accept a fallback.");
}

void test_ausm_plus_up_parameters_and_limits()
{
    using namespace cfd;
    const CaloricallyPerfectGas gas{2, 1};
    constexpr Vector2 n{1, 0};
    const EulerAusmPlusUp kernel{{.25}};
    const auto state = [&](double rho, double ux, double ur, double p) {
        return gas.to_conservative({rho, ux, ur, p});
    };
    const auto still{state(1, 0, 0, .5)}, high{state(1, 0, 0, 2)};
    require_flux(kernel(still, state(4, 0, 0, .5), n, gas).flux, {0, .5, 0, 0});
    require_flux(kernel(state(1, 0, 3, .5), state(2, 0, -4, .5), n, gas).flux, {0, .5, 0, 0});
    EulerAusmPlusUpInterface interface;
    const double sound{std::sqrt(2. / 3)}, fa{7. / 16}, mass{-.25 * 1.5 / (fa * sound)};
    const auto response{kernel(still, high, n, gas, &interface)};
    require_flux(response.flux, {mass, 1.25, 0, 4 * mass});
    require_near(static_cast<double>(interface.sound_speed), sound, tolerance, "Directional critical speed at rest.");
    require_near(static_cast<double>(interface.speed_scale), fa, tolerance, "Scale at rest must use reference Mach.");
    require_near(response.maximum_wave_speed, 2, tolerance, "CFL must use physical sound speed.");
    require_flux(EulerAusmPlusUp{{.25, 0}}(still, high, n, gas).flux, {0, 1.25, 0, 0});

    const auto moving{state(1, .2, 0, .5)};
    (void)kernel(still, moving, n, gas, &interface);
    require(interface.velocity_correction < 0 && interface.pressure_correction == 0,
            "An expanding velocity jump at uniform pressure must reduce the pressure term.");
    (void)EulerAusmPlusUp{{.25, .25, 0}}(still, moving, n, gas, &interface);
    require(interface.velocity_correction == 0, "Ku=0 disables the velocity correction.");

    const auto fast{state(1, 3, .5, .5)}, faster{state(2, 4, -.5, .5)};
    require_flux(kernel(fast, faster, n, gas).flux, compute_physical_euler_flux(fast, n, gas));
    require_flux(kernel(faster, fast, {-1, 0}, gas).flux, compute_physical_euler_flux(fast, {-1, 0}, gas));
    const auto divergent{kernel(state(1, -.1, 2, .001), state(1, .1, 2, .001), n, gas, &interface)};
    require(divergent.flux.mass == 0 && interface.pressure < 0,
            "Numerical pressure is signed and cannot be tested as a thermodynamic state.");

    const auto large{state(1e306, 12, 0, 1e304)};
    interface.pressure = 1234;
    require_throws<EulerAusmPlusUpModelError>([&] { (void)kernel(large, large, n, gas, &interface); },
                                              "Unrepresentable energy flux must fail.");
    require(interface.pressure == 1234, "Failed evaluation must leave optional diagnostics unchanged.");
    const ConservativeState tiny{1e-250, 1e-300, 1e-300, 1e-250};
    require_throws<EulerAusmPlusUpModelError>([&] { (void)kernel(tiny, tiny, n, gas); },
                                              "A nonzero tangential momentum flux underflow must be diagnosed.");
    for (const auto invalid : {EulerAusmPlusUpOptions{}, EulerAusmPlusUpOptions{-1},
                               EulerAusmPlusUpOptions{std::numeric_limits<double>::infinity()},
                               EulerAusmPlusUpOptions{1, -.1}, EulerAusmPlusUpOptions{1, .25, 1.01}})
        require_throws<std::invalid_argument>([&] { (void)EulerAusmPlusUp{invalid}; }, "Invalid AUSM+-up context.");
    require_throws<std::invalid_argument>([] { (void)select_euler_flux({EulerNumericalFlux::AusmPlusUp}); },
                                          "AUSM+-up has no default reference Mach.");
    require_throws<std::invalid_argument>(
        [] {
            (void)select_euler_flux(
                {EulerNumericalFlux::AusmPlusUp, EulerHllcFallback::Hlle, EulerAusmPlusUpOptions{1}});
        },
        "AUSM+-up has no fallback.");
    require_throws<std::invalid_argument>(
        [] {
            (void)select_euler_flux({EulerNumericalFlux::Slau2, EulerHllcFallback::Reject, EulerAusmPlusUpOptions{1}});
        },
        "Historical fluxes must reject irrelevant AUSM+-up parameters.");
}

void test_invalid_normals_and_states()
{
    const cfd::CaloricallyPerfectGas gas{2.0, 3.0};
    for (const cfd::Vector2 normal :
         {cfd::Vector2{0.0, 0.0}, cfd::Vector2{2.0, 0.0}, cfd::Vector2{0.6, 0.6}, cfd::Vector2{1.0e-200, 0.0},
          cfd::Vector2{std::numeric_limits<double>::quiet_NaN(), 1.0},
          cfd::Vector2{0.0, std::numeric_limits<double>::infinity()}})
    {
        require_throws<std::invalid_argument>(
            [&] { static_cast<void>(cfd::compute_physical_euler_flux(left, normal, gas)); },
            "Invalid physical-flux normal accepted.");
        for (const auto method : interior_fluxes)
            require_throws<std::invalid_argument>([&] { (void)bind(method)(left, right, normal, gas); },
                                                  "Invalid numerical flux normal accepted.");
    }
    for (const cfd::ConservativeState invalid :
         {cfd::ConservativeState{}, cfd::ConservativeState{-1.0, 0.0, 0.0, 2.0},
          cfd::ConservativeState{1.0, 2.0, 0.0, 1.0},
          cfd::ConservativeState{1.0, 0.0, 0.0, std::numeric_limits<double>::quiet_NaN()},
          cfd::ConservativeState{1.0, std::numeric_limits<double>::infinity(), 0.0, 2.0}})
    {
        require_throws<std::runtime_error>(
            [&] { static_cast<void>(cfd::compute_physical_euler_flux(invalid, {1.0, 0.0}, gas)); },
            "Invalid physical state accepted.");
        for (const auto method : interior_fluxes)
        {
            const auto kernel{bind(method)};
            require_throws<cfd::EulerStateAdmissibilityError>([&] { (void)kernel(invalid, right, {1.0, 0.0}, gas); },
                                                              "Invalid left state accepted.");
            require_throws<cfd::EulerStateAdmissibilityError>([&] { (void)kernel(left, invalid, {1.0, 0.0}, gas); },
                                                              "Invalid right state accepted.");
        }
    }
}

void test_flux_ranges_and_avoidable_intermediate_overflow()
{
    const cfd::CaloricallyPerfectGas gas{2.0, 3.0};
    const cfd::ConservativeState huge{1.0e308, 1.0e208, 0.0, 1.0e308};
    const auto flux{cfd::compute_rusanov_flux(huge, huge, {1.0, 0.0}, gas).flux};
    // rhoE+p would overflow double, but its product with un=1e-100 fits.
    require_near(flux.energy / 1.0e208, 2.0, tolerance, "Avoidable enthalpy-sum overflow.");
    require_near(flux.mass / 1.0e208, 1.0, tolerance, "Large mass flux mismatch.");
    const double scale{1.0e-200};
    const cfd::ConservativeState tiny{2.0 * scale, 6.0 * scale, 8.0 * scale, 35.0 * scale};
    const auto tiny_flux{cfd::compute_rusanov_flux(tiny, tiny, {1.0, 0.0}, gas).flux};
    require_flux(
        {tiny_flux.mass / scale, tiny_flux.momentum_x / scale, tiny_flux.momentum_r / scale, tiny_flux.energy / scale},
        {6.0, 28.0, 24.0, 135.0});
    const cfd::ConservativeState overflow{1.0, 1.0e110, 0.0, 1.0e220};
    require_throws<std::runtime_error>(
        [&] { static_cast<void>(cfd::compute_physical_euler_flux(overflow, {1.0, 0.0}, gas)); },
        "Unrepresentable physical flux accepted.");
    require_throws<std::runtime_error>(
        [&] { static_cast<void>(cfd::compute_rusanov_flux(overflow, overflow, {1.0, 0.0}, gas)); },
        "Unrepresentable numerical flux accepted.");
}

void test_inputs_unchanged()
{
    const cfd::CaloricallyPerfectGas gas{2.0, 3.0};
    cfd::ConservativeState l{left}, r{right};
    cfd::Vector2 normal{0.6, 0.8};
    static_cast<void>(cfd::compute_physical_euler_flux(l, normal, gas));
    for (const auto method : interior_fluxes)
        (void)bind(method)(l, r, normal, gas);
    require(l.density == left.density && l.momentum_x == left.momentum_x && l.momentum_r == left.momentum_r &&
                l.total_energy_density == left.total_energy_density,
            "Left state changed.");
    require(r.density == right.density && r.momentum_x == right.momentum_x && r.momentum_r == right.momentum_r &&
                r.total_energy_density == right.total_energy_density,
            "Right state changed.");
    require(normal.x == 0.6 && normal.y == 0.8, "Normal changed.");
}

void test_hllc_contacts_and_orientation()
{
    const cfd::CaloricallyPerfectGas gas{2.0, 3.0};
    using cfd::compute_hllc_flux;
    constexpr cfd::Vector2 normal{0.6, 0.8};
    require_flux(compute_hllc_flux(left, left, normal, gas).flux, {10., 36., 48., 225.});
    const auto shear{compute_hllc_flux({1., 0., 4., 9.}, {1., 0., -4., 9.}, {1., 0.}, gas)};
    require_flux(shear.flux, {0., 1., 0., 0.});
    require_near(shear.maximum_wave_speed, std::sqrt(10.), tolerance,
                 "The Roe sound speed must account for the jump of tangential velocity.");
    for (const double u : {-0.5, 0., 0.5})
    {
        // Two densities and two tangential velocities, with the same p=2 and normal speed.
        const cfd::ConservativeState a{1., u, 1., 2. + .5 * (u * u + 1.)};
        const cfd::ConservativeState b{2., 2. * u, -4., 2. + u * u + 4.};
        const auto upwind{u >= 0. ? a : b};
        const cfd::EulerFlux expected{upwind.density * u, upwind.momentum_x * u + 2., upwind.momentum_r * u,
                                      (upwind.total_energy_density + 2.) * u};
        const auto axial{compute_hllc_flux(a, b, {1., 0.}, gas)};
        require_flux(axial.flux, expected);
        const auto rotate = [&](const cfd::ConservativeState &s) {
            return cfd::ConservativeState{s.density, normal.x * s.momentum_x - normal.y * s.momentum_r,
                                          normal.y * s.momentum_x + normal.x * s.momentum_r, s.total_energy_density};
        };
        const auto oblique{compute_hllc_flux(rotate(a), rotate(b), normal, gas)};
        const cfd::EulerFlux rotated{expected.mass, normal.x * expected.momentum_x - normal.y * expected.momentum_r,
                                     normal.y * expected.momentum_x + normal.x * expected.momentum_r, expected.energy};
        require_flux(oblique.flux, rotated);
        const auto reverse{compute_hllc_flux(rotate(b), rotate(a), {-normal.x, -normal.y}, gas)};
        require_flux(reverse.flux, {-rotated.mass, -rotated.momentum_x, -rotated.momentum_r, -rotated.energy});
        require_near(reverse.maximum_wave_speed, axial.maximum_wave_speed, tolerance,
                     "HLLC wave speed is not invariant.");
    }
}

void test_hllc_shock_and_compression()
{
    const cfd::CaloricallyPerfectGas gas{1.4, 1.};
    constexpr double mach{3.};
    constexpr double gamma{1.4};
    const double upstream{mach * std::sqrt(gamma)};
    const double density_ratio{(gamma + 1.) * mach * mach / ((gamma - 1.) * mach * mach + 2.)};
    const double pressure_ratio{1. + 2. * gamma / (gamma + 1.) * (mach * mach - 1.)};
    // Galilean shift of a Rankine–Hugoniot normal shock. The shock and both wave bounds go right.
    const double u{upstream + 5.};
    const cfd::ConservativeState a{1., u, 0., 1. / (gamma - 1.) + .5 * u * u};
    const auto b{gas.to_conservative({density_ratio, upstream / density_ratio + 5., 0., pressure_ratio})};
    const cfd::EulerFlux expected{u, u * u + 1., 0., (a.total_energy_density + 1.) * u};
    const auto rightgoing{cfd::compute_hllc_flux(a, b, {1., 0.}, gas)};
    const auto leftgoing{cfd::compute_hllc_flux(b, a, {-1., 0.}, gas)};
    require_flux(rightgoing.flux, expected);
    require_flux(leftgoing.flux, {-expected.mass, -expected.momentum_x, 0., -expected.energy});
    require(rightgoing.maximum_wave_speed >= u + std::sqrt(gamma) - tolerance, "HLLC acoustic envelope too small.");
    const auto c{gas.to_conservative({1., 1., 0., 1.})};
    const auto d{gas.to_conservative({1., -1., 0., 1.})};
    // Symmetric compression has SM=0 and the outer Davis speeds dominate the Roe speeds.
    require_flux(cfd::compute_hllc_flux(c, d, {1., 0.}, gas).flux, {0., 3. + std::sqrt(gamma), 0., 0.});
}

void test_hllc_failure_policies_and_scales()
{
    const cfd::CaloricallyPerfectGas gas{1.4, 1.};
    using cfd::compute_hllc_flux;
    using cfd::EulerHllcFailure;
    using cfd::EulerHllcFallback;
    const auto a{gas.to_conservative({1., -2.5, 0., .4})}, b{gas.to_conservative({1., 2.5, 0., .4})};
    require_throws<cfd::EulerHllcModelError>([&] { (void)compute_hllc_flux(a, b, {1., 0.}, gas); },
                                             "Strict HLLC accepted a negative model pressure.");
    const auto fallback{compute_hllc_flux(a, b, {1., 0.}, gas, EulerHllcFallback::Rusanov)};
    const auto rusanov{cfd::compute_rusanov_flux(a, b, {1., 0.}, gas)};
    require(fallback.fallback_reason == EulerHllcFailure::StarPressure, "Missing model-pressure failure.");
    require_flux(fallback.flux, rusanov.flux);
    require(fallback.maximum_wave_speed == rusanov.maximum_wave_speed, "Fallback used an unrelated wave speed.");
    const auto cold{gas.to_conservative({1., 0., 0., 1.e-80})};
    const auto dilute{gas.to_conservative({1.e-100, -2., 0., 1.e-101})};
    require(compute_hllc_flux(cold, dilute, {1., 0.}, gas, EulerHllcFallback::Rusanov).fallback_reason ==
                EulerHllcFailure::WaveFan,
            "An unresolved wave fan must be reported before dividing by its width.");
    for (const double scale : {1.e-150, 1.e150})
    {
        const auto l{gas.to_conservative({scale, .5, 1., scale})};
        const auto r{gas.to_conservative({.5 * scale, .5, -1., scale})};
        const auto f{compute_hllc_flux(l, r, {1., 0.}, gas).flux};
        require_flux({f.mass / scale, f.momentum_x / scale, f.momentum_r / scale, f.energy / scale},
                     {.5, 1.25, .5, .5 * (gas.gamma() / (gas.gamma() - 1.) + .625)});
    }
    for (const auto invalid : {cfd::ConservativeState{}, cfd::ConservativeState{1., 2., 0., 1.},
                               cfd::ConservativeState{1., 0., 0., std::numeric_limits<double>::quiet_NaN()}})
        require_throws<cfd::EulerStateAdmissibilityError>(
            [&] { (void)compute_hllc_flux(invalid, b, {1., 0.}, gas, EulerHllcFallback::Rusanov); },
            "HLLC fallback was allowed to hide an invalid input trace.");
    require_throws<std::invalid_argument>([&] { (void)compute_hllc_flux(a, b, {0., 0.}, gas); },
                                          "HLLC accepted an invalid normal.");
    require_throws<std::invalid_argument>(
        [&] { (void)cfd::select_euler_flux({cfd::EulerNumericalFlux::Rusanov, EulerHllcFallback::Rusanov}); },
        "Rusanov accepted an HLLC fallback option.");
}

using WideVector = std::array<long double, 4>;

WideVector conservative_components(const cfd::ConservativeState &u)
{
    return {u.density, u.momentum_x, u.momentum_r, u.total_energy_density};
}

WideVector flux_components(const cfd::EulerFlux &f)
{
    return {f.mass, f.momentum_x, f.momentum_r, f.energy};
}

struct ExactTrace
{
    WideVector u, flux;
    long double ux, ur, un, sound, enthalpy;
};

ExactTrace independent_trace(const cfd::ConservativeState &state, const cfd::Vector2 n, const long double gamma)
{
    const auto u{conservative_components(state)};
    const long double ux{u[1] / u[0]}, ur{u[2] / u[0]}, w{ux * n.x + ur * n.y};
    const auto p{(gamma - 1) * (u[3] - u[0] * (ux * ux + ur * ur) / 2)};
    return {u,
            {u[0] * w, u[1] * w + p * n.x, u[2] * w + p * n.y, (u[3] + p) * w},
            ux,
            ur,
            w,
            std::sqrt(gamma * p / u[0]),
            (u[3] + p) / u[0]};
}

WideVector independent_hll(const ExactTrace &l, const ExactTrace &r, const long double sl, const long double sr)
{
    if (sl >= 0)
        return l.flux;
    if (sr <= 0)
        return r.flux;
    WideVector flux{};
    for (std::size_t k = 0; k < flux.size(); ++k)
        flux.at(k) = (sr * l.flux.at(k) - sl * r.flux.at(k) + sl * sr * (r.u.at(k) - l.u.at(k))) / (sr - sl);
    return flux;
}

void relative_match(const long double actual, const long double expected, const long double scale, const char *why)
{
    require(std::abs(actual - expected) <= 5e-12L * std::max(std::abs(expected), scale), why);
}

void compare_hlle(const cfd::ConservativeState &a, const cfd::ConservativeState &b, const cfd::Vector2 normal,
                  const cfd::CaloricallyPerfectGas &gas)
{
    const long double gamma{gas.gamma()};
    const auto l{independent_trace(a, normal, gamma)}, r{independent_trace(b, normal, gamma)};
    const auto wl{std::sqrt(l.u[0])}, wr{std::sqrt(r.u[0])};
    const auto average = [&](long double x, long double y) { return (wl * x + wr * y) / (wl + wr); };
    const auto ux{average(l.ux, r.ux)}, ur{average(l.ur, r.ur)}, un{ux * normal.x + ur * normal.y};
    const auto sound{std::sqrt((gamma - 1) * (average(l.enthalpy, r.enthalpy) - (ux * ux + ur * ur) / 2))};
    const auto sl{std::min(l.un - l.sound, un - sound)}, sr{std::max(r.un + r.sound, un + sound)};
    const auto lambda{std::max(std::abs(l.un) + l.sound, std::abs(r.un) + r.sound)};
    const auto cfl_bound{std::max({std::abs(sl), std::abs(sr), lambda})};
    cfd::EulerHlleFan fan, reverse_fan;
    const auto result{cfd::compute_hlle_flux(a, b, normal, gas, &fan)};
    const auto reverse{cfd::compute_hlle_flux(b, a, {-normal.x, -normal.y}, gas, &reverse_fan)};
    relative_match(fan.left_speed, sl, cfl_bound, "HLLE left Einfeldt speed");
    relative_match(fan.right_speed, sr, cfl_bound, "HLLE right Einfeldt speed");
    relative_match(result.maximum_wave_speed, cfl_bound, cfl_bound, "HLLE conservative CFL bound");
    relative_match(reverse_fan.left_speed, -sr, cfl_bound, "HLLE reversal exchanges signed speeds");
    relative_match(reverse_fan.right_speed, -sl, cfl_bound, "HLLE reversal exchanges signed speeds");

    const auto found{flux_components(result.flux)}, other{flux_components(reverse.flux)};
    const auto reference{independent_hll(l, r, sl, sr)};
    const auto symmetric{independent_hll(l, r, -lambda, lambda)};
    const auto rusanov{flux_components(cfd::compute_rusanov_flux(a, b, normal, gas).flux)};
    for (std::size_t k = 0; k < reference.size(); ++k)
    {
        const auto scale{
            std::max({std::abs(l.flux.at(k)), std::abs(r.flux.at(k)), lambda * std::abs(r.u.at(k) - l.u.at(k))})};
        relative_match(found.at(k), reference.at(k), scale, "HLLE independent flux");
        relative_match(other.at(k), -found.at(k), scale, "HLLE normal and state reversal");
        relative_match(rusanov.at(k), symmetric.at(k), scale, "HLL with symmetric speeds is Rusanov");
    }
    require(fan.intermediate.has_value() == (sl < 0 && sr > 0), "HLLE fan diagnostic belongs to the mixed branch");
    if (fan.intermediate)
    {
        const auto middle{conservative_components(*fan.intermediate)};
        for (std::size_t k = 0; k < middle.size(); ++k)
        {
            const auto v{(sr * r.u.at(k) - sl * l.u.at(k) - (r.flux.at(k) - l.flux.at(k))) / (sr - sl)};
            const auto scale{std::max(std::abs(r.u.at(k)), std::abs(l.u.at(k)))};
            relative_match(middle.at(k), v, scale, "Independent HLL intermediate conservative state");
        }
        require(gas.evaluate(*fan.intermediate).primitive.pressure > 0, "HLL intermediate pressure is admissible");
    }
}

void test_hlle_reference_and_rotation()
{
    using namespace cfd;
    const CaloricallyPerfectGas gas{1.4, 1};
    constexpr Vector2 n{1, 0};

    struct Pair
    {
        PrimitiveState l, r;
    };

    const auto compression{(gas.gamma() + 1) * 4 / ((gas.gamma() - 1) * 4 + 2)};
    const auto upstream{2 * std::sqrt(gas.gamma())};
    const std::array cases{
        Pair{{1., .2, .3, 1.}, {1., .2, .3, 1.}},                                     // Consistency.
        Pair{{1., 5., .2, 1.}, {.5, 6., -.3, 1.}},                                    // Supersonic right.
        Pair{{1., -5., .2, 1.}, {.5, -6., -.3, 1.}},                                  // Supersonic left.
        Pair{{1., 0., 0., 1.}, {.125, 0., 0., .1}},                                   // Sod.
        Pair{{1., 0., 0., 1.}, {.125, 0., 0., 1.}},                                   // Stationary contact.
        Pair{{1., 0., .5, 1.}, {1., 0., -.5, 1.}},                                    // Tangential discontinuity.
        Pair{{1., upstream, 0., 1.}, {compression, upstream / compression, 0., 4.5}}, // Mach 2.
        Pair{{1., -2.5, 0., .4}, {1., 2.5, 0., .4}},                                  // Double rarefaction.
        Pair{{1., -3.74, 0., .4}, {1., 3.74, 0., .4}},              // Just below exact vacuum threshold.
        Pair{{1., 0., 0., 1000.}, {1., 0., 0., .01}},               // Pressure ratio 10^5.
        Pair{{1e-160, .1, 0., 1e-163}, {1., 0., .1, .2}},           // Large density ratio.
        Pair{{1e-240, -.4, .1, 1e-241}, {2e-240, .5, -.2, 2e-241}}, // Small absolute scales.
        Pair{{1., .2, 1e5, 1.}, {1., -.1, -1e5, 2.}},               // Tangential kinetic energy.
    };
    for (const auto &fixture : cases)
        compare_hlle(gas.to_conservative(fixture.l), gas.to_conservative(fixture.r), n, gas);

    const auto l{gas.to_conservative({1, .7, .3, 1})}, r{gas.to_conservative({.5, -.2, .4, .5})};
    const auto rotate = [](double x, double y) { return Vector2{.6 * x - .8 * y, .8 * x + .6 * y}; };
    const auto rotated_state = [&](ConservativeState a) {
        const auto m{rotate(a.momentum_x, a.momentum_r)};
        return ConservativeState{a.density, m.x, m.y, a.total_energy_density};
    };
    const auto flux{compute_hlle_flux(l, r, n, gas)},
        rotated{compute_hlle_flux(rotated_state(l), rotated_state(r), rotate(n.x, n.y), gas)};
    const auto m{rotate(flux.flux.momentum_x, flux.flux.momentum_r)};
    require_flux(rotated.flux, {flux.flux.mass, m.x, m.y, flux.flux.energy});
    require_near(rotated.maximum_wave_speed, flux.maximum_wave_speed, tolerance, "Rotate the CFL bound");
    compare_hlle(rotated_state(l), rotated_state(r), rotate(n.x, n.y), gas);

    const auto a{gas.to_conservative({1., -2.5, 0., .4})}, b{gas.to_conservative({1., 2.5, 0., .4})};
    const auto hll{compute_hlle_flux(a, b, n, gas)}, llf{compute_rusanov_flux(a, b, n, gas)};
    require_flux(hll.flux, llf.flux);
    require(hll.maximum_wave_speed == llf.maximum_wave_speed, "The historical symmetric expansion has equal bounds");
    const auto contact{
        compute_hlle_flux(gas.to_conservative({1, 0, 0, 1}), gas.to_conservative({.125, 0, 0, 1}), n, gas)};
    require(contact.flux.mass > 0, "HLLE diffuses a stationary density contact");
}

void test_hlle_invalid_data()
{
    using namespace cfd;
    const CaloricallyPerfectGas gas{1.4, 1};
    const auto energetic{gas.to_conservative({1e298, 4e4, 0, 1e306})};
    require_throws<EulerHlleModelError>([&] { (void)compute_hlle_flux(energetic, right, {1, 0}, gas); },
                                        "HLLE must report unrepresentable physical fluxes explicitly.");
    require_throws<std::invalid_argument>(
        [] { (void)select_euler_flux({EulerNumericalFlux::Hlle, EulerHllcFallback::Rusanov}); },
        "HLLE must not accept an HLLC fallback policy.");
}

void test_hllc_hlle_fallback()
{
    using namespace cfd;
    const CaloricallyPerfectGas gas{1.4, 1};
    constexpr Vector2 n{1, 0};
    constexpr auto hlle{EulerHllcFallback::Hlle};
    const auto a{gas.to_conservative({1, -2.5, 0, .4})}, b{gas.to_conservative({1, 2.5, 0, .4})};
    const auto backup{compute_hllc_flux(a, b, n, gas, hlle)};
    const auto primary{compute_hlle_flux(a, b, n, gas)};
    require(backup.fallback_reason == EulerHllcFailure::StarPressure &&
                backup.fallback_flux == EulerNumericalFlux::Hlle,
            "The star-pressure failure must be attributed to the actual rescue flux.");
    require_flux(backup.flux, primary.flux);
    require(backup.maximum_wave_speed == primary.maximum_wave_speed, "The rescued point must use the HLLE CFL bound.");
    const auto unequal{gas.to_conservative({.7, 1.9, 0, .3})};
    const auto asymmetric{compute_hllc_flux(a, unequal, n, gas, hlle)};
    const auto asymmetric_hlle{compute_hlle_flux(a, unequal, n, gas)};
    const auto asymmetric_rusanov{compute_rusanov_flux(a, unequal, n, gas)};
    require(asymmetric.fallback_reason == EulerHllcFailure::StarPressure &&
                asymmetric.fallback_flux == EulerNumericalFlux::Hlle &&
                flux_components(asymmetric.flux) == flux_components(asymmetric_hlle.flux) &&
                flux_components(asymmetric.flux) != flux_components(asymmetric_rusanov.flux),
            "The asymmetric rescue must evaluate HLLE where its flux differs from Rusanov.");

    const auto strict{compute_hllc_flux(left, right, n, gas)};
    const auto dormant{compute_hllc_flux(left, right, n, gas, hlle)};
    require(flux_components(strict.flux) == flux_components(dormant.flux) &&
                strict.maximum_wave_speed == dormant.maximum_wave_speed &&
                dormant.fallback_reason == EulerHllcFailure::None,
            "A dormant fallback must reproduce strict HLLC.");

    const auto cold{gas.to_conservative({1, 0, 0, 1e-80})}, dilute{gas.to_conservative({1e-100, -2, 0, 1e-101})};
    require_throws<EulerHllcModelError>([&] { (void)compute_hllc_flux(cold, dilute, n, gas, hlle); },
                                        "An unresolved HLLC fan is ineligible for model-star fallback.");
    require_throws<EulerStateAdmissibilityError>(
        [&] { (void)compute_hllc_flux(ConservativeState{}, right, n, gas, hlle); },
        "HLLE must never rescue an inadmissible input.");
    require_throws<std::invalid_argument>([&] { (void)compute_hllc_flux(a, b, {}, gas, hlle); },
                                          "HLLE must never rescue invalid normals.");
    const auto huge_left{gas.to_conservative({1.6e307, -2.5, 0, 6.4e306})};
    const auto huge_right{gas.to_conservative({1.6e307, 2.5, 0, 6.4e306})};
    cfd::test::require_throws_with_message<EulerHlleModelError>(
        [&] { (void)compute_hllc_flux(huge_left, huge_right, n, gas, hlle); }, "HLLE fallback failed",
        "Failure of the selected rescue flux must remain explicit.");
}
} // namespace

int main()
{
    int failures{};
    failures += cfd::test::run_test("analytical physical Euler fluxes", test_analytical_physical_fluxes);
    failures += cfd::test::run_test("uniform Rusanov flux and speed", test_uniform_state_consistency_and_wave_speed);
    failures += cfd::test::run_test("unequal Rusanov states", test_different_states_with_independent_reference);
    failures += cfd::test::run_test("Interior Euler flux contract", test_interior_flux_contract);
    failures += cfd::test::run_test("diffusive stationary contact", test_stationary_contact_is_diffusive);
    failures += cfd::test::run_test("invalid Euler normals and states", test_invalid_normals_and_states);
    failures +=
        cfd::test::run_test("Euler flux numerical ranges", test_flux_ranges_and_avoidable_intermediate_overflow);
    failures += cfd::test::run_test("Euler inputs unchanged", test_inputs_unchanged);
    failures += cfd::test::run_test("HLLC contacts and orientation", test_hllc_contacts_and_orientation);
    failures += cfd::test::run_test("HLLC shock and compression", test_hllc_shock_and_compression);
    failures += cfd::test::run_test("HLLC failure policies and scales", test_hllc_failure_policies_and_scales);
    failures +=
        cfd::test::run_test("Independent HLLE waves, intermediate state and flux", test_hlle_reference_and_rotation);
    failures +=
        cfd::test::run_test("HLLE rejects unrepresentable models and unsupported policies", test_hlle_invalid_data);
    failures += cfd::test::run_test("HLLC with HLLE model-star fallback", test_hllc_hlle_fallback);
    failures += cfd::test::run_test("SLAU2 limits, pressure and arithmetic", test_slau2_limits_and_arithmetic);
    failures += cfd::test::run_test("AUSM+-up parameters and limits", test_ausm_plus_up_parameters_and_limits);
    return cfd::test::finish_tests(failures, "Euler flux");
}
