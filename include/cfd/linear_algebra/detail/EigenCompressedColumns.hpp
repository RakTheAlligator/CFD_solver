#pragma once

#include <Eigen/SparseCore>

#include <span>

namespace cfd::detail
{

using EigenCompressedMatrix = Eigen::SparseMatrix<double>;
using EigenSparseIndex = EigenCompressedMatrix::StorageIndex;

/// Initialize explicit zero slots for an already validated square column pattern.
/// Offsets start at zero and end at rows.size(). Within each column, row indices
/// are unique, strictly increasing and smaller than the number of columns.
[[nodiscard]] EigenCompressedMatrix make_eigen_compressed_columns(std::span<const EigenSparseIndex> offsets,
                                                                  std::span<const EigenSparseIndex> rows);

} // namespace cfd::detail
