#pragma once

#include <cstddef>
#include <memory>

namespace cfd
{

class Mesh;

/// A non-owning borrow of one lvalue Mesh and its current storage.
/// Moving, replacing or destroying the Mesh invalidates the borrow. As with
/// Mesh views, callers must synchronize access with mutation and destruction.
class BorrowedMesh
{
  public:
    BorrowedMesh(const Mesh &mesh) noexcept;
    BorrowedMesh(const Mesh &&) = delete;

    [[nodiscard]] const Mesh &get() const;
    [[nodiscard]] bool matches(const Mesh &mesh) const noexcept;

  private:
    // The epoch follows storage without allocating during Mesh moves.
    struct Identity
    {
        std::shared_ptr<std::size_t> epoch{std::make_shared<std::size_t>()};

        Identity() = default;
        Identity(const Identity &) = delete;
        Identity &operator=(const Identity &) = delete;
        Identity(Identity &&other) noexcept;
        Identity &operator=(Identity &&other) noexcept;
        ~Identity() = default;
    };

    const Mesh *mesh_;
    std::weak_ptr<const std::size_t> epoch_;
    std::size_t expected_epoch_;

    friend class Mesh;
};

} // namespace cfd
