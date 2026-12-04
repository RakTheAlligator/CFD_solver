#pragma once

#include "cfd/mesh/Types.hpp"

#include <span>
#include <type_traits>

namespace cfd
{

/// Non-owning, contiguous cell values with the usual scalar field indexing.
/// Constness of the element type governs writes. A view cannot resize or
/// transfer ownership, and its storage must outlive every use of the view.
template <class Value> class BasicCellScalarView
{
    static_assert(std::is_same_v<Value, double> || std::is_same_v<Value, const double>);

  public:
    explicit BasicCellScalarView(std::span<Value> values) noexcept : values_(values)
    {
    }

    [[nodiscard]] Index size() const noexcept
    {
        return values_.size();
    }

    /// @pre cell < size().
    [[nodiscard]] Value &operator[](Index cell) const noexcept
    {
        return values_[cell];
    }

    [[nodiscard]] std::span<Value> values() const noexcept
    {
        return values_;
    }

    [[nodiscard]] operator BasicCellScalarView<const double>() const noexcept
        requires std::is_same_v<Value, double>
    {
        return BasicCellScalarView<const double>{values_};
    }

  private:
    std::span<Value> values_;
};

using CellScalarView = BasicCellScalarView<double>;
using ConstCellScalarView = BasicCellScalarView<const double>;

} // namespace cfd
