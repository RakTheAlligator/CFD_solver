#include "cfd/mesh/BorrowedMesh.hpp"

#include "cfd/mesh/Mesh.hpp"

#include <stdexcept>
#include <utility>

namespace cfd
{

BorrowedMesh::Identity::Identity(Identity &&other) noexcept : epoch(std::move(other.epoch))
{
    if (epoch)
        ++*epoch;
}

BorrowedMesh::Identity &BorrowedMesh::Identity::operator=(Identity &&other) noexcept
{
    if (this != &other)
        epoch = std::move(other.epoch);
    if (epoch)
        ++*epoch;
    return *this;
}

BorrowedMesh::BorrowedMesh(const Mesh &mesh) noexcept
    : mesh_(&mesh), epoch_(mesh.identity_.epoch), expected_epoch_(mesh.identity_.epoch ? *mesh.identity_.epoch : 0)
{
}

const Mesh &BorrowedMesh::get() const
{
    const auto epoch{epoch_.lock()};
    if (!epoch || *epoch != expected_epoch_)
        throw std::invalid_argument("The borrowed Mesh was moved, replaced or destroyed.");
    return *mesh_;
}

bool BorrowedMesh::matches(const Mesh &mesh) const noexcept
{
    const auto epoch{epoch_.lock()};
    return epoch && *epoch == expected_epoch_ && mesh_ == &mesh;
}

} // namespace cfd
