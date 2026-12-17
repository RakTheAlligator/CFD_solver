#include "../support/TestUtils.hpp"
#include "cfd/compressible/transport/ConstantMolecularTransport.hpp"
#include "cfd/compressible/viscous/AxisymmetricViscousConstitutiveLaws.hpp"

#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace
{
using namespace cfd;
using cfd::test::require;
using cfd::test::require_near;
using cfd::test::require_throws;
using Vector3 = std::array<double, 3>;
using Matrix = std::array<Vector3, 3>;

double dot3(const Vector3 &a, const Vector3 &b)
{
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

struct CartesianState
{
    Vector3 velocity;
    double temperature;
};

CartesianState lift(const Vector3 &p)
{
    const auto [x, y, z]{p};
    const double s{y * y + z * z}, b{std::exp(0.5 * s) + x * x};
    return {{std::sin(x) + std::cos(s), y * b, z * b}, 3 + std::cos(x) * std::exp(s)};
}

struct CartesianDerivatives
{
    Matrix velocity;
    Vector3 temperature;
};

CartesianDerivatives cartesian_reference(const Vector3 &point)
{
    constexpr double h{0x1p-16};
    CartesianDerivatives result{};
    for (std::size_t j = 0; j < point.size(); ++j)
    {
        auto plus{point}, minus{point};
        plus.at(j) += h;
        minus.at(j) -= h;
        const auto vp{lift(plus)}, vm{lift(minus)};
        result.temperature.at(j) = (vp.temperature - vm.temperature) / (2 * h);
        for (std::size_t i = 0; i < point.size(); ++i)
            result.velocity.at(i).at(j) = (vp.velocity.at(i) - vm.velocity.at(i)) / (2 * h);
    }
    return result;
}

Vector3 matrix_vector(const Matrix &m, const Vector3 &v)
{
    return {dot3(m[0], v), dot3(m[1], v), dot3(m[2], v)};
}

void test_cartesian_lift()
{
    constexpr double x{0.4}, angle{0.65}, tolerance{2e-8};
    const Vector3 axial{1, 0, 0}, radial{0, std::cos(angle), std::sin(angle)}, hoop{0, -radial[2], radial[1]};
    for (const double r : {0.0, 1e-12, 0.3, 0.85})
    {
        const double s{r * r}, b{std::exp(0.5 * s) + x * x};
        const AxisymmetricVelocityDerivatives u{
            {std::cos(x), -2 * r * std::sin(s)}, {2 * x * r, b + s * std::exp(0.5 * s)}, b};
        const Vector2 temperature{-std::sin(x) * std::exp(s), 2 * r * std::cos(x) * std::exp(s)};
        const auto cart{cartesian_reference({x, r * radial[1], r * radial[2]})};
        const double divergence{cart.velocity[0][0] + cart.velocity[1][1] + cart.velocity[2][2]};
        Matrix stress{};
        double strain_work{};
        for (std::size_t i = 0; i < axial.size(); ++i)
            for (std::size_t j = 0; j < axial.size(); ++j)
            {
                auto &entry{stress.at(i).at(j)};
                entry = cart.velocity.at(i).at(j) + cart.velocity.at(j).at(i);
                if (i == j)
                    entry -= 2 * divergence / 3;
                strain_work += entry * cart.velocity.at(i).at(j);
            }
        for (const double scale : {1e-120, 0.2, 1e120})
        {
            const ConstantMolecularTransport transport{scale, 2 * scale};
            const auto tau{stokes_stress(u, transport)};
            require_near(tau.axial_normal / scale, dot3(axial, matrix_vector(stress, axial)), tolerance,
                         "Cartesian axial stress.");
            require_near(tau.radial_normal / scale, dot3(radial, matrix_vector(stress, radial)), tolerance,
                         "Cartesian radial stress.");
            require_near(tau.hoop_normal / scale, dot3(hoop, matrix_vector(stress, hoop)), tolerance,
                         "Cartesian hoop stress.");
            require_near(tau.axial_radial / scale, dot3(axial, matrix_vector(stress, radial)), tolerance,
                         "Cartesian shear.");
            require_near(dot3(radial, matrix_vector(stress, axial)), dot3(axial, matrix_vector(stress, radial)),
                         tolerance, "Stress symmetry.");
            require_near((tau.axial_normal + tau.radial_normal + tau.hoop_normal) / scale, 0, tolerance,
                         "Deviatoric trace.");
            require_near(viscous_dissipation(u, transport) / scale, strain_work, tolerance, "Cartesian dissipation.");
            const auto heat{fourier_heat_flux(temperature, transport)};
            const double n_x{0.6}, n_r{-0.8};
            const Vector3 normal{n_x, n_r * radial[1], n_r * radial[2]};
            require_near((heat.x * n_x + heat.y * n_r) / (2 * scale), -dot3(cart.temperature, normal), tolerance,
                         "Fourier normal projection.");
            const double entropy_flux_term{-(heat.x * temperature.x + heat.y * temperature.y)};
            const double temp{lift({x, r * radial[1], r * radial[2]}).temperature};
            require_near(entropy_flux_term / (2 * scale * temp * temp),
                         dot3(cart.temperature, cart.temperature) / (temp * temp), tolerance,
                         "Fourier entropy production.");
            if (r == 0)
                require(tau.radial_normal == tau.hoop_normal && tau.axial_radial == 0 && heat.y == 0, "Axis limits.");
        }
    }
}

void test_closed_form_limits()
{
    const ConstantMolecularTransport transport{3, 2}, disabled{0, 0};
    for (const auto u : {AxisymmetricVelocityDerivatives{}, AxisymmetricVelocityDerivatives{{2, 0}, {0, 2}, 2}})
    {
        const auto tau{stokes_stress(u, transport)};
        require(tau.axial_normal == 0 && tau.radial_normal == 0 && tau.hoop_normal == 0 && tau.axial_radial == 0,
                "Uniform translation or isotropic dilation must be stress-free.");
        require(viscous_dissipation(u, transport) == 0, "Isotropic dilation has no dissipation under Stokes.");
    }
    const AxisymmetricVelocityDerivatives shear{{0, 4}, {0, 0}, 0};
    require(stokes_stress(shear, transport).axial_radial == 12, "Simple shear stress.");
    require(viscous_dissipation(shear, transport) == 48, "Simple shear dissipation.");
    require(stokes_stress(shear, disabled).axial_radial == 0 && viscous_dissipation(shear, disabled) == 0,
            "Zero viscosity must disable the constitutive response.");
    const auto axial{stokes_stress({{3, 0}, {0, 0}, 0}, transport)};
    require(axial.axial_normal == 12 && axial.radial_normal == -6 && axial.hoop_normal == -6,
            "Axial extension stress.");
    const auto radial{stokes_stress({{0, 0}, {0, 3}, 3}, transport)};
    require(radial.axial_normal == -12 && radial.radial_normal == 6 && radial.hoop_normal == 6,
            "Radial expansion stress.");
    const auto insulated{fourier_heat_flux({1, -3}, disabled)}, uniform{fourier_heat_flux({}, transport)};
    require(insulated.x == 0 && insulated.y == 0 && uniform.x == 0 && uniform.y == 0, "Zero Fourier flux.");
}

void test_invalid_constitutive_values()
{
    const double infinity{std::numeric_limits<double>::infinity()}, nan{std::numeric_limits<double>::quiet_NaN()};
    const double maximum{std::numeric_limits<double>::max()};
    const ConstantMolecularTransport transport{maximum, maximum}, disabled{0, 0};
    require_throws<std::invalid_argument>([&] { (void)stokes_stress({{nan, 0}, {}, 0}, disabled); },
                                          "Nonfinite velocity gradient accepted.");
    require_throws<std::invalid_argument>([&] { (void)fourier_heat_flux({1, infinity}, disabled); },
                                          "Nonfinite temperature gradient accepted.");
    require_throws<std::range_error>([&] { (void)stokes_stress({{0, 2}, {}, 0}, transport); },
                                     "Unrepresentable stress accepted.");
    require_throws<std::range_error>([&] { (void)fourier_heat_flux({2, 1}, transport); },
                                     "Unrepresentable heat flux accepted.");
}
} // namespace

int main()
{
    int failures{};
    failures += cfd::test::run_test("Cartesian lift at an oblique azimuth and axis", test_cartesian_lift);
    failures += cfd::test::run_test("closed-form deviatoric stress and heat limits", test_closed_form_limits);
    failures += cfd::test::run_test("invalid constitutive values", test_invalid_constitutive_values);
    return cfd::test::finish_tests(failures, "axisymmetric viscous constitutive laws");
}
