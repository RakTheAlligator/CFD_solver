#include "../support/TestUtils.hpp"
#include "cfd/numerics/limiters/ReconstructionLimiter.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>

namespace
{
using cfd::nishikawa_r3;
using cfd::test::require;
using cfd::test::require_near;
using cfd::test::require_throws;
constexpr double tolerance{2e-15};

void published_values()
{
    require_near(nishikawa_r3(.5, 1), 17. / 35, tolerance, "R3 at y=1/2");
    require_near(nishikawa_r3(1, -1), 5. / 6, tolerance, "R3 at y=1");
    require_near(nishikawa_r3(1.5, 1), 75. / 77, tolerance, "R3 at y=3/2");
    require_near(nishikawa_r3(1, 1, 1), 6. / 7, tolerance, "Regularized R3 for unit inputs");
    require(nishikawa_r3(0, 0) == 1 && nishikawa_r3(0, 2) == 0 && nishikawa_r3(2, 1) == 1 && nishikawa_r3(8, -1) == 1,
            "Zero inputs and exact saturation");
    const double gap{1e-5};
    require((1 - nishikawa_r3(2 - gap, 1)) / gap < gap, "The slope at saturation must tend to zero");
    const double diagonal_increment{(1 + 1 / std::sqrt(3.)) / 2};
    require_near(nishikawa_r3(1, diagonal_increment), .929912842657831, tolerance,
                 "An affine diagonal gradient with face-neighbor bounds is below saturation");
    require(nishikawa_r3(2, diagonal_increment) == 1, "The diagonal neighbor saturates the affine gradient");
}

void analytic_properties()
{
    double previous{};
    for (int i = 0; i <= 256; ++i)
    {
        const double ratio{i / 128.};
        const auto plain{nishikawa_r3(ratio, 1)};
        const auto smooth{nishikawa_r3(ratio, 1, .2)};
        require(plain >= previous && plain >= 0 && plain <= 1 && plain <= ratio && smooth >= plain && smooth <= 1,
                "R3 is monotone in allowance, bounded, and regularization relaxes it");
        previous = plain;
    }
    require_near(nishikawa_r3(0, 1, 1), .2, tolerance, "Regularized R3 can exceed a zero allowance");
    for (const double h : {.125, .0625, .03125})
    {
        const auto epsilon{std::pow(h, 4. / 3.)};
        require(nishikawa_r3(0, h * h, epsilon) > nishikawa_r3(0, h, epsilon),
                "R3 attenuates a smooth extremum less than an unresolved first-order excursion");
    }
}

void scales_and_contract()
{
    const auto tiny{std::numeric_limits<double>::denorm_min()};
    const auto huge{std::numeric_limits<double>::max()};
    for (const auto scale : {tiny, 1e-200, 1e200, huge})
        require_near(nishikawa_r3(scale, -scale, scale), 6. / 7, tolerance,
                     "Uniform rescaling must not affect regularized R3");
    require(nishikawa_r3(huge, tiny) == 1 && nishikawa_r3(tiny, huge) <= 1, "Extreme ratios must remain finite");
    const auto nan{std::numeric_limits<double>::quiet_NaN()};
    const auto infinity{std::numeric_limits<double>::infinity()};
    require_throws<std::invalid_argument>([&] { (void)nishikawa_r3(nan, 0); },
                                          "Nonfinite allowance with zero increment");
    require_throws<std::invalid_argument>([&] { (void)nishikawa_r3(0, infinity); }, "Nonfinite increment");
    require_throws<std::invalid_argument>([&] { (void)nishikawa_r3(2, 1, infinity); },
                                          "Nonfinite epsilon at saturation");
    require_throws<std::invalid_argument>([] { (void)nishikawa_r3(-1, 1); }, "Impossible negative allowance");
    require_throws<std::invalid_argument>([] { (void)nishikawa_r3(0, 0, -1); }, "Negative regularization");
}

void venkatakrishnan_contract()
{
    using cfd::capped_venkatakrishnan;
    using cfd::venkatakrishnan;
    require(venkatakrishnan(0, 0) == 1 && venkatakrishnan(0, -1) == 0 && venkatakrishnan(2, 1) == 1,
            "Zero-field and transition values");
    require_near(venkatakrishnan(1, -1), 3. / 4, tolerance, "Y=1 curve, with signed increment");
    require_near(venkatakrishnan(1, 1, 1), 4. / 5, tolerance, "Unit regularization");
    require_near(venkatakrishnan(3, 1), 15. / 14, tolerance, "Raw curve amplifies");
    require(capped_venkatakrishnan(3, 1) == 1, "The slope contraction explicitly caps amplification");
    require_near(venkatakrishnan(0, 1, 1), 1. / 3, tolerance, "Epsilon relaxes a zero allowance");
    for (const auto scale :
         {std::numeric_limits<long double>::denorm_min(), 1.L, std::numeric_limits<long double>::max()})
        require_near(capped_venkatakrishnan(scale, -scale, scale), 4. / 5, tolerance,
                     "Uniform rescaling must preserve the coefficient");
    const auto near{std::nextafter(2.0L, 0.0L)};
    require(capped_venkatakrishnan(near, 1) <= 1 && capped_venkatakrishnan(2 + 1e-8L, 1) == 1,
            "No amplification across the one-sided transition");
    const auto infinity{std::numeric_limits<long double>::infinity()};
    require_throws<std::invalid_argument>([&] { (void)capped_venkatakrishnan(1, 0, infinity); }, "Nonfinite epsilon");
    require_throws<std::invalid_argument>([&] { (void)venkatakrishnan(1, infinity); }, "Nonfinite increment");
    require_throws<std::invalid_argument>([] { (void)venkatakrishnan(-1, 0); }, "Negative allowance");
    require_throws<std::invalid_argument>([] { (void)capped_venkatakrishnan(0, 0, -1); }, "Negative epsilon");
}
} // namespace

int main()
{
    using cfd::test::finish_tests;
    using cfd::test::run_test;
    const auto values{run_test("Published R3 values", published_values)};
    const auto properties{run_test("Analytical R3 properties", analytic_properties)};
    const auto contract{run_test("R3 scales and error contract", scales_and_contract)};
    const auto venkat{run_test("Venkatakrishnan analytic values and scale contract", venkatakrishnan_contract)};
    return finish_tests(values + properties + contract + venkat, "Reconstruction limiter");
}
