#include "cfd/compressible/positivity/detail/AxisymmetricEulerPositivity.hpp"

#include "../state/detail/EulerInternalEnergy.hpp"
#include "cfd/compressible/reconstruction/detail/AxisymmetricEulerQuadrature.hpp"
#include "cfd/compressible/state/CaloricallyPerfectGas.hpp"
#include "cfd/mesh/Mesh.hpp"

#include <cmath>
#include <limits>
#include <numeric>
#include <string>

namespace cfd::detail
{
namespace
{
constexpr std::array components{&ConservativeState::density, &ConservativeState::momentum_x,
                                &ConservativeState::momentum_r, &ConservativeState::total_energy_density};

struct Admissibility
{
    long double density{}, internal{};

    [[nodiscard]] bool satisfies(const Admissibility bound = {0, 0}) const noexcept
    {
        return std::isfinite(density) && std::isfinite(internal) && density > bound.density &&
               internal > bound.internal;
    }
};

Admissibility margins(const ConservativeState &u)
{
    const long double rho{u.density};
    return {rho, rho > 0 ? internal_energy_density(u, u.momentum_x / rho, u.momentum_r / rho) : 0};
}

ConservativeGradient interpolate(const ConservativeGradient &anchor, const ConservativeGradient &target,
                                 const double theta)
{
    ConservativeGradient out;
    for (const auto member : components)
    {
        out.dx.*member = std::lerp(anchor.dx.*member, target.dx.*member, theta);
        out.dr.*member = std::lerp(anchor.dr.*member, target.dr.*member, theta);
    }
    return out;
}

template <typename Visitor>
void control_points(const Mesh &mesh, const AxisymmetricEulerQuadrature &quadrature, const Index cell, Visitor visit)
{
    const auto offsets{mesh.cell_node_offsets()};
    for (const auto face : mesh.cell_faces().subspan(offsets[cell], offsets[cell + 1] - offsets[cell]))
        for (const auto &sample : quadrature.face_points(face))
            visit(sample.point, false);
    for (const auto &sample : quadrature.source_points(cell))
        visit(sample.point, true);
}
} // namespace

EulerPositivityDiagnostics AxisymmetricEulerPositivity::apply(const Mesh &mesh,
                                                              const AxisymmetricEulerReconstruction &fit,
                                                              const AxisymmetricEulerQuadrature &quadrature,
                                                              const ConservativeField &means,
                                                              const std::span<ConservativeGradient> gradients)
{
    if (means.size() != mesh.cell_count() || gradients.size() != means.size() ||
        fit.geometry_.volume_centers().size() != means.size() || quadrature.cell_count() != means.size() ||
        quadrature.face_count() != mesh.face_count() || !fit.axis_cells_.empty())
        throw std::invalid_argument("Positivity requires matching mesh data and a linear or polynomial parity fit.");

    EulerPositivityDiagnostics diagnostics;
    // Keep repaired traces away from the simultaneous small-density and
    // small-internal-energy limits of the conservative-to-primitive map.
    const long double fraction{std::sqrt(std::sqrt(static_cast<long double>(std::numeric_limits<double>::epsilon())))};
    for (Index cell = 0; cell < means.size(); ++cell)
    {
        const auto mean{means.state(cell)};
        if (!margins(mean).satisfies())
            throw EulerStateAdmissibilityError("Inadmissible conservative mean before positivity in cell " +
                                               std::to_string(cell) + ".");
        const auto sample = [&](const ConservativeGradient &polynomial, const Point2 p) {
            try
            {
                return margins(fit.evaluate(cell, mean, polynomial, p));
            }
            catch (const EulerStateAdmissibilityError &)
            {
                // A finite polynomial can overflow at this point for a large
                // coefficient. It is an infeasible end of the bracket.
                return Admissibility{};
            }
        };
        auto &target{gradients[cell]};
        bool needs_correction{};
        control_points(mesh, quadrature, cell, [&](const Point2 p, const bool source) {
            if (!sample(target, p).satisfies())
            {
                needs_correction = true;
                ++(source ? diagnostics.invalid_source_traces : diagnostics.invalid_face_traces);
            }
        });
        if (!needs_correction)
            continue;

        ConservativeGradient anchor{};
        const auto admissible_reference = [&] {
            bool valid{true};
            control_points(mesh, quadrature, cell,
                           [&](const Point2 p, bool) { valid = valid && sample(anchor, p).satisfies(); });
            return valid;
        };
        if (!fit.parity_.empty() && !admissible_reference())
        {
            // Redistribute total energy in proportion to the radial kinetic
            // energy of m_r = r * mean(m_r)/mean(r). The centered r^2 term
            // has zero physical volume mean.
            const auto &m{fit.parity_[cell]};
            const long double rate{static_cast<long double>(mean.momentum_r) * m.inverse_mean_radius};
            const long double slope{rate * (rate / mean.density) * (0.5L * m.even_scale)};
            if (std::isfinite(slope) && slope <= std::numeric_limits<double>::max())
                anchor.dr.total_energy_density = static_cast<double>(slope);
            if (!admissible_reference())
                throw EulerPositivityReferenceError("Neither conservative parity reference is admissible at Euler "
                                                    "control points in cell " +
                                                    std::to_string(cell) + ".");
        }

        double theta{1};
        const auto bound = [&](const Point2 p) {
            const auto ref{sample(anchor, p)};
            return Admissibility{fraction * ref.density, fraction * ref.internal};
        };
        control_points(mesh, quadrature, cell, [&](const Point2 p, bool) {
            if (theta == 0)
                return;
            const auto floor{bound(p)};
            const auto feasible = [&](const double t) {
                return sample(interpolate(anchor, target, t), p).satisfies(floor);
            };
            if (feasible(theta))
                return;
            ++diagnostics.root_searches;
            double lo{}, hi{theta};
            // The interval is convex in real arithmetic. Keep its evaluated
            // feasible end, including when the root is close to zero or one.
            for (double mid{std::midpoint(lo, hi)}; mid > lo && mid < hi; mid = std::midpoint(lo, hi))
            {
                if (feasible(mid))
                    lo = mid;
                else
                    hi = mid;
            }
            theta = lo;
        });
        auto contracted{interpolate(anchor, target, theta)};
        // Verify the actual rounded coefficients at every point. If rounding
        // breaks feasibility in a previously bracketed constraint, retreat on
        // the same conservative segment, whose reference has been checked.
        const auto final_admissible = [&] {
            bool valid{true};
            control_points(mesh, quadrature, cell,
                           [&](const Point2 p, bool) { valid = valid && sample(contracted, p).satisfies(bound(p)); });
            return valid;
        };
        while (!final_admissible())
        {
            if (theta == 0)
                throw EulerPositivityReferenceError("Euler positivity reference failed rounded validation in cell " +
                                                    std::to_string(cell) + ".");
            theta *= 0.5;
            contracted = interpolate(anchor, target, theta);
        }
        target = contracted;
        ++diagnostics.corrected_cells;
        diagnostics.minimum_coefficient = std::min(diagnostics.minimum_coefficient, theta);
    }
    return diagnostics;
}
} // namespace cfd::detail
