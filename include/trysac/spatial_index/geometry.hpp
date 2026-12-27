/// @file
/// @brief Points, boxes, the library error and the geometric predicates shared by every index.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>

/// @brief The public API of this library.
namespace trysac::spatial_index {

/// @brief Base error of the library: every invalid argument is reported with a stable machine-readable code.
class InvalidArgumentError : public std::invalid_argument {
 public:
  /// @brief Creates the error.
  /// @param code Stable machine-readable code such as `non_finite`, `inverted_box` or `zero_direction`.
  /// @param message Fixed human-readable message (never contains caller input).
  InvalidArgumentError(std::string code, std::string_view message);

  /// @brief The stable machine-readable code.
  /// @return The code given at construction.
  [[nodiscard]] const std::string& code() const noexcept;

 private:
  /// @brief The stored code.
  std::string code_;
};

/// @brief Implementation details, not part of the API.
namespace detail {
/// @brief Throws InvalidArgumentError.
/// @param code The stable code.
/// @param message The fixed message.
/// @throws InvalidArgumentError always.
[[noreturn]] void throw_invalid(std::string_view code, std::string_view message);
}  // namespace detail

/// @brief A point in `Dim` dimensions.
template <std::size_t Dim>
struct Point {
  /// @brief The coordinates.
  std::array<double, Dim> v{};
};

/// @brief An axis-aligned box with closed bounds; `lo` is the minimum corner and `hi` the maximum corner.
template <std::size_t Dim>
struct Box {
  /// @brief The minimum corner.
  Point<Dim> lo{};
  /// @brief The maximum corner.
  Point<Dim> hi{};
};

/// @brief A ray hit: the object id and the distance along the ray at which the ray enters its box.
template <class Id>
struct Hit {
  /// @brief The object id.
  Id id;
  /// @brief The entry distance (0 when the origin is inside the box).
  double distance;
};

/// @brief Structure statistics.
struct IndexStats {
  /// @brief Number of nodes (tree nodes, or non-empty cells of a hash).
  std::size_t nodes;
  /// @brief Depth of the deepest node (the root has depth 0; a hash with cells has depth 1).
  std::size_t depth;
  /// @brief The largest number of objects held by one node or cell.
  std::size_t max_bucket;
};

/// @brief Builds a point from its coordinates.
/// @param c The coordinates; their count is the dimension.
/// @return The point.
template <typename... T>
[[nodiscard]] Point<sizeof...(T)> make_point(T... c) {
  Point<sizeof...(T)> p;
  std::size_t i = 0;
  ((p.v.at(i++) = static_cast<double>(c)), ...);
  return p;
}

/// @brief Builds a box from its corners (not validated; validation happens when it is used).
/// @param lo The minimum corner.
/// @param hi The maximum corner.
/// @return The box.
template <std::size_t Dim>
[[nodiscard]] Box<Dim> make_box(const Point<Dim>& lo, const Point<Dim>& hi) {
  Box<Dim> b;
  b.lo = lo;
  b.hi = hi;
  return b;
}

/// @brief Checks that every coordinate is finite.
/// @param p The point.
/// @throws InvalidArgumentError with code `non_finite` for NaN or infinity.
template <std::size_t Dim>
void validate_point(const Point<Dim>& p) {
  for (const double c : p.v) {
    if (!std::isfinite(c)) {
      detail::throw_invalid("non_finite", "coordinate is not finite");
    }
  }
}

/// @brief Checks that a box is finite and has min <= max on every axis.
/// @param b The box.
/// @throws InvalidArgumentError with code `non_finite` or `inverted_box`.
template <std::size_t Dim>
void validate_box(const Box<Dim>& b) {
  validate_point(b.lo);
  validate_point(b.hi);
  for (std::size_t i = 0; i < Dim; ++i) {
    if (b.lo.v.at(i) > b.hi.v.at(i)) {
      detail::throw_invalid("inverted_box", "box has min greater than max");
    }
  }
}

/// @brief True when two closed boxes share at least one point; boxes sharing only an edge or corner touch.
/// @param a First box.
/// @param b Second box.
/// @return Whether they touch.
template <std::size_t Dim>
[[nodiscard]] bool touches(const Box<Dim>& a, const Box<Dim>& b) {
  for (std::size_t i = 0; i < Dim; ++i) {
    if (a.lo.v.at(i) > b.hi.v.at(i) || b.lo.v.at(i) > a.hi.v.at(i)) {
      return false;
    }
  }
  return true;
}

/// @brief True when `outer` contains `inner` (closed bounds).
/// @param outer The containing box.
/// @param inner The contained box.
/// @return Whether `inner` lies inside `outer`.
template <std::size_t Dim>
[[nodiscard]] bool contains(const Box<Dim>& outer, const Box<Dim>& inner) {
  for (std::size_t i = 0; i < Dim; ++i) {
    if (inner.lo.v.at(i) < outer.lo.v.at(i) || inner.hi.v.at(i) > outer.hi.v.at(i)) {
      return false;
    }
  }
  return true;
}

/// @brief Euclidean distance from a point to a box (0 when the point is inside).
///
/// The gaps are scaled by the largest one when their squares would overflow or underflow.
/// @param b The box.
/// @param p The point.
/// @return The distance, or infinity when it is larger than the largest double.
template <std::size_t Dim>
[[nodiscard]] double distance(const Box<Dim>& b, const Point<Dim>& p) {
  constexpr double kSquareMin = 1e-140;
  constexpr double kSquareMax = 1e140;
  std::array<double, Dim> gaps{};
  double largest = 0.0;
  for (std::size_t i = 0; i < Dim; ++i) {
    double d = 0.0;
    if (p.v.at(i) < b.lo.v.at(i)) {
      d = b.lo.v.at(i) - p.v.at(i);
    } else if (p.v.at(i) > b.hi.v.at(i)) {
      d = p.v.at(i) - b.hi.v.at(i);
    }
    gaps.at(i) = d;
    largest = std::max(largest, d);
  }
  if (largest == 0.0 || std::isinf(largest)) {
    return largest;
  }
  const double scale = (largest < kSquareMin || largest > kSquareMax) ? largest : 1.0;
  double sum = 0.0;
  for (const double gap : gaps) {
    sum += (gap / scale) * (gap / scale);
  }
  return scale * std::sqrt(sum);
}

/// @brief Returns the unit vector of a direction.
/// @param direction The direction.
/// @return The normalized direction.
/// @throws InvalidArgumentError with code `non_finite` or `zero_direction`.
template <std::size_t Dim>
[[nodiscard]] Point<Dim> normalize_direction(const Point<Dim>& direction) {
  validate_point(direction);
  double scale = 0.0;
  for (const double c : direction.v) {
    scale = std::max(scale, std::fabs(c));
  }
  if (scale == 0.0) {
    detail::throw_invalid("zero_direction", "direction must not be zero");
  }
  Point<Dim> out;
  double sum = 0.0;
  for (std::size_t i = 0; i < Dim; ++i) {
    out.v.at(i) = direction.v.at(i) / scale;
    sum += out.v.at(i) * out.v.at(i);
  }
  const double norm = std::sqrt(sum);
  for (double& c : out.v) {
    c /= norm;
  }
  return out;
}

/// @brief Distance along a ray at which it enters a box (slab method, closed bounds).
/// @param origin The ray origin.
/// @param dir The ray direction (any non-zero length is accepted; the result is in units of its length).
/// @param box The box.
/// @return The entry distance (0 when the origin is inside), or nothing when the ray misses.
template <std::size_t Dim>
[[nodiscard]] std::optional<double> ray_entry(const Point<Dim>& origin, const Point<Dim>& dir, const Box<Dim>& box) {
  double t_min = 0.0;
  double t_max = std::numeric_limits<double>::infinity();
  for (std::size_t i = 0; i < Dim; ++i) {
    if (dir.v.at(i) == 0.0) {
      if (origin.v.at(i) < box.lo.v.at(i) || origin.v.at(i) > box.hi.v.at(i)) {
        return std::nullopt;
      }
      continue;
    }
    double t1 = (box.lo.v.at(i) - origin.v.at(i)) / dir.v.at(i);
    double t2 = (box.hi.v.at(i) - origin.v.at(i)) / dir.v.at(i);
    if (t1 > t2) {
      std::swap(t1, t2);
    }
    t_min = std::max(t_min, t1);
    t_max = std::min(t_max, t2);
    if (t_min > t_max) {
      return std::nullopt;
    }
  }
  return t_min;
}

}  // namespace trysac::spatial_index
