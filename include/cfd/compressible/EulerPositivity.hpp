#pragma once

#include "cfd/mesh/Types.hpp"

#include <algorithm>
#include <cstdint>
#include <stdexcept>

namespace cfd
{

enum class EulerPositivity : std::uint8_t
{
    None,
    ConservativeContraction
};

/// A trial may be retried at a smaller step. If raised for an already accepted
/// state, the discretization cannot advance that state with these references.
class EulerPositivityReferenceError : public std::runtime_error
{
  public:
    using std::runtime_error::runtime_error;
};

/// Counts are per spatial evaluation (or summed over the advancing stages).
/// Bad traces are counted before contraction, with internal faces sampled once
/// on each side. The coefficient is one when no cell needed correction.
struct EulerPositivityDiagnostics
{
    Index corrected_cells{}, invalid_face_traces{}, invalid_source_traces{}, root_searches{};
    double minimum_coefficient{1};

    void accumulate(const EulerPositivityDiagnostics &other) noexcept
    {
        corrected_cells += other.corrected_cells;
        invalid_face_traces += other.invalid_face_traces;
        invalid_source_traces += other.invalid_source_traces;
        root_searches += other.root_searches;
        minimum_coefficient = std::min(minimum_coefficient, other.minimum_coefficient);
    }

    bool operator==(const EulerPositivityDiagnostics &) const = default;
};

} // namespace cfd
