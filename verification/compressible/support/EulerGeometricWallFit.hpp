#pragma once

#include "EulerAxialWallFit.hpp"

namespace cfd::verification::all_mach
{
inline bool slip_face(const detail::AxisymmetricEulerSpatialOperator &op, const Index face)
{
    const auto &mesh{op.mesh()};
    return mesh.face_adjacencies()[face].is_boundary() && op.face_areas()[face] > 0 &&
           op.boundaries()[mesh.face_boundary_ids()[face]] == Boundary::SlipWall;
}

inline detail::PreparedGeometricWallFit prepare_geometric_wall_fit(const detail::AxisymmetricEulerSpatialOperator &op)
{
    const auto *reconstruction{op.reconstruction()};
    if (!reconstruction)
        throw std::invalid_argument("The geometric wall fit requires polynomial parity.");
    std::vector<Index> faces;
    for (Index face = 0; face < op.mesh().face_count(); ++face)
        if (slip_face(op, face))
            faces.push_back(face);
    return {op.mesh(), *reconstruction, faces};
}
} // namespace cfd::verification::all_mach
