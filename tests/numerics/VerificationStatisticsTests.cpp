#include "common/VerificationStatistics.hpp"

#include "../support/TestUtils.hpp"

#include <cmath>
#include <limits>

namespace
{

using cfd::test::require;
using cfd::test::require_near;
using cfd::test::test_tolerance;

void test_accumulates_signed_errors()
{
    cfd::verification::ErrorAccumulator accumulator;
    accumulator.add(1.0, 2.0);
    accumulator.add(3.0, -5.0);

    const cfd::verification::ErrorStatistics statistics{accumulator.finish()};

    require(statistics.cell_count == 2, "Error statistics contain an incorrect cell count.");
    require_near(statistics.total_area, 4.0, test_tolerance, "Error statistics contain an incorrect total area.");
    require_near(statistics.area_weighted_squared_error, 79.0, test_tolerance,
                 "Error statistics contain an incorrect area-weighted squared error.");
    require_near(statistics.area_weighted_rms_error, std::sqrt(79.0 / 4.0), test_tolerance,
                 "Error statistics contain an incorrect area-weighted RMS error.");
    require_near(statistics.linf_error, 5.0, test_tolerance,
                 "Error statistics do not use the absolute error for the L-infinity norm.");
}

void test_invalid_cell_does_not_pollute_norm()
{
    cfd::verification::ErrorAccumulator accumulator;
    accumulator.add(1, 2);
    cfd::test::require_throws<std::invalid_argument>([&] { accumulator.add(-.25, 1); },
                                                     "Negative cell area could be masked by the positive total.");
    cfd::test::require_throws<std::invalid_argument>(
        [&] { accumulator.add(1, std::numeric_limits<double>::quiet_NaN()); }, "Invalid pointwise error.");
    const auto result{accumulator.finish()};
    require(result.cell_count == 1 && result.area_weighted_rms_error == 2, "Invalid cells changed the norm.");
}

void test_representable_norm_and_order_with_extreme_intermediates()
{
    cfd::verification::ErrorAccumulator accumulator;
    accumulator.add(1e-200, 1e200);
    require_near(accumulator.finish().area_weighted_rms_error, 1e200, test_tolerance,
                 "Finite RMS with unrepresentable mean square.");
    const auto order{cfd::verification::observed_order(1e200, 1e-200, 1e100, 1e-100)};
    if (!order)
        cfd::test::fail("Nonzero errors give a defined order.");
    require_near(*order, 2.0, test_tolerance, "Finite order with unrepresentable error ratio.");
}

} // namespace

int main()
{
    int failure_count{};

    failure_count += cfd::test::run_test("verification statistics signed errors", test_accumulates_signed_errors);

    failure_count += cfd::test::run_test("reject invalid error samples", test_invalid_cell_does_not_pollute_norm);
    failure_count +=
        cfd::test::run_test("extreme finite norm/order", test_representable_norm_and_order_with_extreme_intermediates);
    return cfd::test::finish_tests(failure_count, "verification statistics");
}
