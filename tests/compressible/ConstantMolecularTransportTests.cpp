#include "../support/TestUtils.hpp"
#include "cfd/compressible/transport/ConstantMolecularTransport.hpp"

#include <limits>
#include <stdexcept>

namespace
{
using cfd::ConstantMolecularTransport;
using cfd::test::require;
using cfd::test::require_throws;

void test_constant_coefficients_and_varying_density()
{
    const ConstantMolecularTransport transport{0x1p-16, 0x1p-5};
    const ConstantMolecularTransport other{0x1p-15, 0x1p-6};
    constexpr double cp{1024.0};
    for (const double density : {0.5, 2.0})
    {
        // The units and scales are chosen so the reference values are exact in binary64.
        const double expected_nu{density < 1.0 ? 0x1p-15 : 0x1p-17};
        const double expected_alpha{density < 1.0 ? 0x1p-14 : 0x1p-16};
        require(transport.kinematic_viscosity(density) == expected_nu, "Incorrect density scaling for nu.");
        require(transport.thermal_diffusivity(density, cp) == expected_alpha, "Incorrect density scaling for alpha.");
        require(transport.prandtl_number(cp) == 0.5, "Incorrect Prandtl number.");
        require(transport.dynamic_viscosity() == 0x1p-16 && transport.thermal_conductivity() == 0x1p-5,
                "Transport coefficients must be independent of state.");
        require(other.prandtl_number(cp) == 2.0, "Two instances must retain independent coefficients.");
    }
}

void test_degenerate_transport()
{
    const ConstantMolecularTransport thermal_only{0.0, 3.0};
    const ConstantMolecularTransport viscous_only{0.5, 0.0};
    const ConstantMolecularTransport disabled{0.0, 0.0};
    for (const double density : {1.0, 2.0})
    {
        require(thermal_only.kinematic_viscosity(density) == 0.0 && thermal_only.prandtl_number(3.0) == 0.0,
                "Pure conduction has zero kinematic viscosity and zero Pr.");
        require(viscous_only.thermal_diffusivity(density, 3.0) == 0.0 && !viscous_only.prandtl_number(3.0),
                "Zero conductivity has zero thermal diffusivity and no finite Pr.");
        require(disabled.kinematic_viscosity(density) == 0.0 && disabled.thermal_diffusivity(density, 3.0) == 0.0 &&
                    !disabled.prandtl_number(3.0),
                "Disabled transport must return zero diffusivities and no Pr.");
    }
}

void test_invalid_transport_inputs()
{
    const ConstantMolecularTransport model{0.5, 0.0};
    for (const double invalid : {-1.0, std::numeric_limits<double>::quiet_NaN(),
                                 std::numeric_limits<double>::infinity(), -std::numeric_limits<double>::infinity()})
    {
        require_throws<std::invalid_argument>([&] { const ConstantMolecularTransport invalid_model{invalid, 0.5}; },
                                              "Invalid dynamic viscosity accepted.");
        require_throws<std::invalid_argument>([&] { const ConstantMolecularTransport invalid_model{0.5, invalid}; },
                                              "Invalid thermal conductivity accepted.");
    }
    for (const double invalid : {0.0, -1.0, std::numeric_limits<double>::quiet_NaN(),
                                 std::numeric_limits<double>::infinity(), -std::numeric_limits<double>::infinity()})
    {
        require_throws<std::invalid_argument>([&] { static_cast<void>(model.kinematic_viscosity(invalid)); },
                                              "Invalid density accepted for nu.");
        require_throws<std::invalid_argument>([&] { static_cast<void>(model.thermal_diffusivity(invalid, 1.0)); },
                                              "Invalid density accepted for alpha.");
        require_throws<std::invalid_argument>([&] { static_cast<void>(model.thermal_diffusivity(1.0, invalid)); },
                                              "Invalid c_p accepted for alpha.");
        require_throws<std::invalid_argument>([&] { static_cast<void>(model.prandtl_number(invalid)); },
                                              "Invalid c_p accepted for Pr.");
    }
}

void test_transport_range()
{
    const double minimum{std::numeric_limits<double>::denorm_min()};
    const double maximum{std::numeric_limits<double>::max()};
    const ConstantMolecularTransport tiny{minimum, minimum};
    const ConstantMolecularTransport large{0x1p700, 0x1p700};
    const ConstantMolecularTransport small{0x1p-700, 0x1p-700};
    require(tiny.kinematic_viscosity(1.0) == minimum && tiny.thermal_diffusivity(1.0, 1.0) == minimum &&
                tiny.prandtl_number(1.0) == 1.0,
            "Representable subnormals must not be clipped.");
    require(large.thermal_diffusivity(0x1p700, 0x1p700) == 0x1p-700 && large.prandtl_number(0x1p700) == 0x1p700 &&
                small.thermal_diffusivity(0x1p-700, 0x1p-700) == 0x1p700 && small.prandtl_number(0x1p-700) == 0x1p-700,
            "Intermediate overflow or underflow changed a representable result.");

    const ConstantMolecularTransport wide{maximum, minimum};
    const ConstantMolecularTransport narrow{minimum, maximum};
    require_throws<std::range_error>([&] { static_cast<void>(wide.kinematic_viscosity(0.5)); },
                                     "Overflowing nu accepted.");
    require_throws<std::range_error>([&] { static_cast<void>(tiny.kinematic_viscosity(4.0)); },
                                     "Positive nu underflow accepted.");
    require_throws<std::range_error>([&] { static_cast<void>(narrow.thermal_diffusivity(0.5, 1.0)); },
                                     "Overflowing alpha accepted.");
    require_throws<std::range_error>([&] { static_cast<void>(tiny.thermal_diffusivity(2.0, 2.0)); },
                                     "Positive alpha underflow accepted.");
    require_throws<std::range_error>([&] { static_cast<void>(wide.prandtl_number(1.0)); }, "Overflowing Pr accepted.");
    require_throws<std::range_error>([&] { static_cast<void>(narrow.prandtl_number(1.0)); },
                                     "Positive Pr underflow accepted.");
}
} // namespace

int main()
{
    int failures{};
    failures += cfd::test::run_test("constant molecular coefficients and varying density",
                                    test_constant_coefficients_and_varying_density);
    failures += cfd::test::run_test("degenerate molecular transport", test_degenerate_transport);
    failures += cfd::test::run_test("invalid molecular transport inputs", test_invalid_transport_inputs);
    failures += cfd::test::run_test("molecular transport representability", test_transport_range);
    return cfd::test::finish_tests(failures, "constant molecular transport");
}
