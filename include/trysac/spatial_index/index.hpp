/// @file
/// @brief Quadtree, Octree and SpatialHash behind one interface.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <optional>
#include <unordered_map>
#include <utility>
#include <vector>

#include "trysac/spatial_index/geometry.hpp"

namespace trysac::spatial_index {

/// @brief Implementation details, not part of the API.
namespace detail {

/// @brief The deepest tree level a caller may request.
inline constexpr std::size_t kMaxTreeDepth = 32;
/// @brief The root extent is divided by this to get the first search radius of `nearest`.
inline constexpr double kScaleDivisor = 16.0;
/// @brief A hash box covering more cells than this is kept in the oversized list.
inline constexpr double kMaxCellsPerObject = 1024.0;
/// @brief Cell coordinates beyond this magnitude make a box oversized.
inline constexpr double kMaxCellCoord = 1e15;
/// @brief FNV offset basis.
inline constexpr std::size_t kFnvOffset = 1469598103934665603ULL;
/// @brief FNV prime.
inline constexpr std::size_t kFnvPrime = 1099511628211ULL;

/// @brief Common implementation of every query on top of a candidate-generating strategy.
/// @tparam Id Ordered, equality-comparable object id.
/// @tparam Dim Dimension.
/// @tparam Strategy Provides add, remove, candidates, scale and stats.
template <class Id, std::size_t Dim, class Strategy>
class IndexBase {
 public:
  /// @brief The box type.
  using BoxType = Box<Dim>;
  /// @brief The point type.
  using PointType = Point<Dim>;

  /// @brief Adds an object.
  /// @param id The new id.
  /// @param box The object box.
  /// @return false (and nothing changes) when the id already exists.
  /// @throws InvalidArgumentError for a NaN, infinite or inverted box; nothing changes.
  bool insert(const Id& id, const BoxType& box) {
    validate_box(box);
    if (boxes_.contains(id)) {
      return false;
    }
    strategy_.add(id, box);
    boxes_.emplace(id, box);
    return true;
  }

  /// @brief Moves an object to a new box.
  /// @param id The id.
  /// @param box The new box.
  /// @return false when the id does not exist.
  /// @throws InvalidArgumentError for an invalid box; nothing changes.
  bool update(const Id& id, const BoxType& box) {
    validate_box(box);
    const auto it = boxes_.find(id);
    if (it == boxes_.end()) {
      return false;
    }
    strategy_.remove(id, it->second);
    strategy_.add(id, box);
    it->second = box;
    return true;
  }

  /// @brief Removes an object.
  /// @param id The id.
  /// @return false when the id does not exist.
  bool erase(const Id& id) {
    const auto it = boxes_.find(id);
    if (it == boxes_.end()) {
      return false;
    }
    strategy_.remove(id, it->second);
    boxes_.erase(it);
    return true;
  }

  /// @brief Number of objects.
  /// @return The count.
  [[nodiscard]] std::size_t size() const noexcept { return boxes_.size(); }

  /// @brief Gives each object whose box touches `box` exactly once, sorted by id; boxes sharing only an edge touch.
  /// @param box The query box.
  /// @param out Cleared, then filled with the ids.
  /// @throws InvalidArgumentError for an invalid box.
  void query(const BoxType& box, std::vector<Id>& out) const {
    validate_box(box);
    out = touching(box);
  }

  /// @brief The `k` objects nearest to a point.
  /// @param point The point.
  /// @param k The maximum number of results; 0 gives an empty vector.
  /// @return Up to `k` pairs of id and distance sorted by distance and then by id.
  /// @throws InvalidArgumentError for a non-finite point.
  [[nodiscard]] std::vector<std::pair<Id, double>> nearest(const PointType& point, std::size_t k) const {
    validate_point(point);
    std::vector<std::pair<Id, double>> result;
    if (k == 0 || boxes_.empty()) {
      return result;
    }
    double r = strategy_.scale();
    bool done = k >= boxes_.size();
    if (done) {
      result = all_distances(point);
    }
    while (!done) {
      if (!std::isfinite(2.0 * r)) {
        result = all_distances(point);
        break;
      }
      BoxType q;
      for (std::size_t i = 0; i < Dim; ++i) {
        q.lo.v.at(i) = point.v.at(i) - (2.0 * r);
        q.hi.v.at(i) = point.v.at(i) + (2.0 * r);
      }
      result.clear();
      for (const Id& id : touching(q)) {
        const double d = distance(boxes_.at(id), point);
        if (d <= r) {
          result.emplace_back(id, d);
        }
      }
      done = result.size() >= k;
      r *= 2.0;
    }
    std::ranges::sort(result, [](const auto& a, const auto& b) {
      return a.second < b.second || (a.second == b.second && a.first < b.first);
    });
    if (result.size() > k) {
      result.erase(result.begin() + static_cast<std::ptrdiff_t>(k), result.end());
    }
    return result;
  }

  /// @brief Objects hit by a ray.
  /// @param origin The ray origin.
  /// @param direction The direction (normalized internally, so distances are real distances).
  /// @param max_distance Finite, non-negative maximum entry distance.
  /// @return The hits sorted by distance and then by id.
  /// @throws InvalidArgumentError (a std::invalid_argument) for a zero or non-finite direction, a non-finite origin
  /// or a bad `max_distance`.
  [[nodiscard]] std::vector<Hit<Id>> raycast(const PointType& origin, const PointType& direction,
                                             double max_distance) const {
    validate_point(origin);
    if (!std::isfinite(max_distance) || max_distance < 0.0) {
      detail::throw_invalid("bad_distance", "max_distance must be finite and not negative");
    }
    const PointType dir = normalize_direction(direction);
    BoxType segment;
    for (std::size_t i = 0; i < Dim; ++i) {
      const double end = origin.v.at(i) + (dir.v.at(i) * max_distance);
      segment.lo.v.at(i) = std::min(origin.v.at(i), end);
      segment.hi.v.at(i) = std::max(origin.v.at(i), end);
    }
    std::vector<Hit<Id>> hits;
    for (const Id& id : touching(segment)) {
      const auto t = ray_entry(origin, dir, boxes_.at(id));
      if (t && *t <= max_distance) {
        hits.push_back(Hit<Id>{id, *t});
      }
    }
    std::ranges::sort(hits, [](const auto& a, const auto& b) {
      return a.distance < b.distance || (a.distance == b.distance && a.id < b.id);
    });
    return hits;
  }

  /// @brief Calls `f(lower_id, higher_id)` once for each pair of touching boxes. `f` must not modify the index.
  /// @param f The callback.
  template <class F>
  void for_each_pair(const F& f) const {
    for (const auto& entry : boxes_) {
      for (const Id& other : touching(entry.second)) {
        if (entry.first < other) {
          f(entry.first, other);
        }
      }
    }
  }

  /// @brief Structure statistics.
  /// @return nodes, depth and max_bucket.
  [[nodiscard]] IndexStats stats() const { return strategy_.stats(); }

 protected:
  /// @brief Creates the index.
  /// @param strategy The candidate generator.
  explicit IndexBase(Strategy strategy) : strategy_(std::move(strategy)) {}

 private:
  /// @brief Sorted unique ids whose box touches `box`.
  /// @param box The box.
  /// @return The ids.
  [[nodiscard]] std::vector<Id> touching(const BoxType& box) const {
    std::vector<Id> ids;
    strategy_.candidates(box, ids);
    std::ranges::sort(ids);
    const auto dup = std::ranges::unique(ids);
    ids.erase(dup.begin(), dup.end());
    std::erase_if(ids, [&](const Id& id) { return !touches(boxes_.at(id), box); });
    return ids;
  }

  /// @brief Distances from `point` to every object.
  /// @param point The point.
  /// @return Pairs of id and distance.
  [[nodiscard]] std::vector<std::pair<Id, double>> all_distances(const PointType& point) const {
    std::vector<std::pair<Id, double>> all;
    all.reserve(boxes_.size());
    for (const auto& entry : boxes_) {
      all.emplace_back(entry.first, distance(entry.second, point));
    }
    return all;
  }

  /// @brief The candidate generator.
  Strategy strategy_;
  /// @brief The box of every object.
  std::map<Id, BoxType> boxes_;
};

/// @brief Tree storage: each object lives in the smallest node that fully contains it (the root for objects outside
/// the world).
template <class Id, std::size_t Dim>
class TreeStrategy {
 public:
  /// @brief The box type.
  using BoxType = Box<Dim>;

  /// @brief Creates the tree.
  /// @param world The root box.
  /// @param max_bucket Items per leaf before it splits (at least 1).
  /// @param max_depth Deepest level (at most 32).
  /// @throws InvalidArgumentError for an invalid world or option.
  TreeStrategy(const BoxType& world, std::size_t max_bucket, std::size_t max_depth)
      : max_bucket_(max_bucket), max_depth_(max_depth) {
    validate_box(world);
    if (max_bucket < 1 || max_depth > kMaxTreeDepth) {
      throw_invalid("bad_option", "max_bucket must be at least 1 and max_depth at most 32");
    }
    nodes_.push_back(make_node(world, 0));
    double extent = 0.0;
    for (std::size_t i = 0; i < Dim; ++i) {
      extent = std::max(extent, world.hi.v.at(i) - world.lo.v.at(i));
    }
    scale_ = (extent > 0.0 && std::isfinite(extent)) ? extent / kScaleDivisor : 1.0;
  }

  /// @brief Stores an object.
  /// @param id The id.
  /// @param box The box.
  void add(const Id& id, const BoxType& box) {
    std::size_t n = 0;
    while (has_children(n)) {
      const std::size_t slot = child_slot(n, box);
      if (slot == kNone) {
        break;
      }
      n = nodes_.at(n).children.at(slot);
    }
    nodes_.at(n).items.emplace_back(id, box);
    split_if_needed(n);
  }

  /// @brief Removes an object and prunes empty subtrees.
  /// @param id The id.
  /// @param box The box it was stored with.
  void remove(const Id& id, const BoxType& box) {
    std::vector<std::size_t> path{0};
    std::size_t n = 0;
    while (has_children(n)) {
      const std::size_t slot = child_slot(n, box);
      if (slot == kNone) {
        break;
      }
      n = nodes_.at(n).children.at(slot);
      path.push_back(n);
    }
    auto& items = nodes_.at(n).items;
    const auto it = std::ranges::find_if(items, [&](const auto& e) { return e.first == id; });
    if (it != items.end()) {
      std::iter_swap(it, items.end() - 1);
      items.pop_back();
    }
    for (std::size_t i = path.size(); i-- > 0;) {
      const std::size_t node = path.at(i);
      if (!has_children(node)) {
        continue;
      }
      if (!children_empty(node)) {
        break;
      }
      for (std::size_t& child : nodes_.at(node).children) {
        nodes_.at(child) = Node{};
        free_.push_back(child);
        child = kNone;
      }
    }
  }

  /// @brief Appends the ids of every node that may hold an object touching `box`.
  /// @param box The query box.
  /// @param out The ids (may contain only touching candidates; the caller filters).
  void candidates(const BoxType& box, std::vector<Id>& out) const { collect(0, box, out); }

  /// @brief First search radius for nearest queries.
  /// @return A positive finite length.
  [[nodiscard]] double scale() const noexcept { return scale_; }

  /// @brief Statistics of the live tree.
  /// @return nodes, depth and max_bucket.
  [[nodiscard]] IndexStats stats() const {
    IndexStats s{.nodes = 0, .depth = 0, .max_bucket = 0};
    std::vector<std::size_t> stack{0};
    while (!stack.empty()) {
      const std::size_t n = stack.back();
      stack.pop_back();
      const Node& node = nodes_.at(n);
      ++s.nodes;
      s.depth = std::max(s.depth, node.depth);
      s.max_bucket = std::max(s.max_bucket, node.items.size());
      if (has_children(n)) {
        stack.insert(stack.end(), node.children.begin(), node.children.end());
      }
    }
    return s;
  }

 private:
  /// @brief Number of children of a node.
  static constexpr std::size_t kChildren = std::size_t{1} << Dim;
  /// @brief Marks a missing child.
  static constexpr std::size_t kNone = std::numeric_limits<std::size_t>::max();
  /// @brief A stored object.
  using Item = std::pair<Id, BoxType>;

  /// @brief A tree node.
  struct Node {
    /// @brief The node box.
    BoxType bounds{};
    /// @brief Objects stored here.
    std::vector<Item> items;
    /// @brief Child indices or kNone.
    std::array<std::size_t, kChildren> children{};
    /// @brief Level of the node.
    std::size_t depth{0};
  };

  /// @brief Builds a leaf node.
  /// @param bounds Its box.
  /// @param depth Its level.
  /// @return The node.
  static Node make_node(const BoxType& bounds, std::size_t depth) {
    Node node;
    node.bounds = bounds;
    node.depth = depth;
    node.children.fill(kNone);
    return node;
  }

  /// @brief Whether a node has been split.
  /// @param n Node index.
  /// @return True when it has children.
  [[nodiscard]] bool has_children(std::size_t n) const { return nodes_.at(n).children.front() != kNone; }

  /// @brief Whether all children of a node are empty leaves.
  /// @param n Node index.
  /// @return True when the children can be pruned.
  [[nodiscard]] bool children_empty(std::size_t n) const {
    return std::ranges::all_of(nodes_.at(n).children,
                               [&](std::size_t c) { return !has_children(c) && nodes_.at(c).items.empty(); });
  }

  /// @brief The child that fully holds a box, or kNone when the box must stay in the node.
  /// @param n Node index.
  /// @param box The box.
  /// @return The child slot or kNone.
  [[nodiscard]] std::size_t child_slot(std::size_t n, const BoxType& box) const {
    const Node& node = nodes_.at(n);
    if (n == 0 && !contains(node.bounds, box)) {
      return kNone;
    }
    std::size_t slot = 0;
    for (std::size_t d = 0; d < Dim; ++d) {
      const double mid = (node.bounds.lo.v.at(d) * 0.5) + (node.bounds.hi.v.at(d) * 0.5);
      if (box.hi.v.at(d) <= mid) {
        continue;
      }
      if (box.lo.v.at(d) >= mid) {
        slot |= (std::size_t{1} << d);
        continue;
      }
      return kNone;
    }
    return slot;
  }

  /// @brief Allocates a node, reusing a freed one.
  /// @param bounds Its box.
  /// @param depth Its level.
  /// @return Its index.
  std::size_t allocate(const BoxType& bounds, std::size_t depth) {
    if (!free_.empty()) {
      const std::size_t idx = free_.back();
      free_.pop_back();
      nodes_.at(idx) = make_node(bounds, depth);
      return idx;
    }
    nodes_.push_back(make_node(bounds, depth));
    return nodes_.size() - 1;
  }

  /// @brief Splits a leaf that is over capacity and below the depth limit.
  /// @param n Node index.
  void split_if_needed(std::size_t n) {
    std::vector<std::size_t> work{n};
    while (!work.empty()) {
      const std::size_t m = work.back();
      work.pop_back();
      if (!has_children(m) && nodes_.at(m).items.size() > max_bucket_ && nodes_.at(m).depth < max_depth_) {
        split(m);
        const auto& kids = nodes_.at(m).children;
        work.insert(work.end(), kids.begin(), kids.end());
      }
    }
  }

  /// @brief Splits a leaf into its children and redistributes its items.
  /// @param n Node index.
  void split(std::size_t n) {  // not recursive: split_if_needed drives it with a worklist
    const BoxType bounds = nodes_.at(n).bounds;
    const std::size_t depth = nodes_.at(n).depth;
    for (std::size_t slot = 0; slot < kChildren; ++slot) {
      BoxType cb = bounds;
      for (std::size_t d = 0; d < Dim; ++d) {
        const double mid = (bounds.lo.v.at(d) * 0.5) + (bounds.hi.v.at(d) * 0.5);
        if (((slot >> d) & 1U) != 0U) {
          cb.lo.v.at(d) = mid;
        } else {
          cb.hi.v.at(d) = mid;
        }
      }
      const std::size_t child = allocate(cb, depth + 1);
      nodes_.at(n).children.at(slot) = child;
    }
    std::vector<Item> items = std::move(nodes_.at(n).items);
    nodes_.at(n).items.clear();
    for (Item& item : items) {
      const std::size_t slot = child_slot(n, item.second);
      if (slot == kNone) {
        nodes_.at(n).items.push_back(std::move(item));
      } else {
        nodes_.at(nodes_.at(n).children.at(slot)).items.push_back(std::move(item));
      }
    }
  }

  /// @brief Collects candidate ids below a node.
  /// @param n Node index.
  /// @param box The query box.
  /// @param out The ids.
  void collect(std::size_t n, const BoxType& box, std::vector<Id>& out) const {
    std::vector<std::size_t> stack{n};
    while (!stack.empty()) {
      const std::size_t m = stack.back();
      stack.pop_back();
      const Node& node = nodes_.at(m);
      if (m != 0 && !touches(node.bounds, box)) {
        continue;
      }
      for (const Item& item : node.items) {
        out.push_back(item.first);
      }
      if (has_children(m)) {
        stack.insert(stack.end(), node.children.begin(), node.children.end());
      }
    }
  }

  /// @brief Bucket capacity.
  std::size_t max_bucket_;
  /// @brief Depth limit.
  std::size_t max_depth_;
  /// @brief First search radius.
  double scale_{1.0};
  /// @brief Node storage; index 0 is the root.
  std::vector<Node> nodes_;
  /// @brief Indices of freed nodes.
  std::vector<std::size_t> free_;
};

/// @brief Uniform hash grid storage; objects covering too many cells go to an oversized list.
template <class Id, std::size_t Dim>
class HashStrategy {
 public:
  /// @brief The box type.
  using BoxType = Box<Dim>;

  /// @brief Creates the grid.
  /// @param cell_size Finite positive cell edge length.
  /// @throws InvalidArgumentError for a bad cell size.
  explicit HashStrategy(double cell_size) : cell_(cell_size) {
    if (!(cell_size > 0.0) || !std::isfinite(cell_size)) {
      throw_invalid("bad_option", "cell_size must be finite and positive");
    }
  }

  /// @brief Stores an object in every cell it covers.
  /// @param id The id.
  /// @param box The box.
  void add(const Id& id, const BoxType& box) {
    const auto r = range_of(box);
    if (!r) {
      oversized_.push_back(id);
      return;
    }
    for_cells(*r, [&](const Key& k) { cells_[k].push_back(id); });
  }

  /// @brief Removes an object.
  /// @param id The id.
  /// @param box The box it was stored with.
  void remove(const Id& id, const BoxType& box) {
    const auto r = range_of(box);
    if (!r) {
      erase_id(oversized_, id);
      return;
    }
    for_cells(*r, [&](const Key& k) {
      const auto it = cells_.find(k);
      if (it != cells_.end()) {
        erase_id(it->second, id);
        if (it->second.empty()) {
          cells_.erase(it);
        }
      }
    });
  }

  /// @brief Appends candidate ids (with duplicates) for a query box.
  /// @param box The query box.
  /// @param out The ids.
  void candidates(const BoxType& box, std::vector<Id>& out) const {
    out.insert(out.end(), oversized_.begin(), oversized_.end());
    const auto r = range_of(box);
    if (!r) {
      for (const auto& cell : cells_) {
        out.insert(out.end(), cell.second.begin(), cell.second.end());
      }
      return;
    }
    for_cells(*r, [&](const Key& k) {
      const auto it = cells_.find(k);
      if (it != cells_.end()) {
        out.insert(out.end(), it->second.begin(), it->second.end());
      }
    });
  }

  /// @brief First search radius for nearest queries.
  /// @return The cell size.
  [[nodiscard]] double scale() const noexcept { return cell_; }

  /// @brief Statistics: non-empty cells as nodes, depth 1 when any cell exists.
  /// @return nodes, depth and max_bucket.
  [[nodiscard]] IndexStats stats() const {
    IndexStats s{
        .nodes = cells_.size(),
        .depth = cells_.empty() ? std::size_t{0} : std::size_t{1},
        .max_bucket = oversized_.size(),
    };
    for (const auto& cell : cells_) {
      s.max_bucket = std::max(s.max_bucket, cell.second.size());
    }
    return s;
  }

 private:
  /// @brief Integer cell coordinates.
  using Key = std::array<std::int64_t, Dim>;

  /// @brief Hash of a cell key (FNV-1a over the coordinates).
  struct KeyHash {
    /// @brief Hashes a key.
    /// @param k The key.
    /// @return The hash.
    std::size_t operator()(const Key& k) const noexcept {
      std::size_t h = kFnvOffset;
      for (const std::int64_t c : k) {
        h ^= static_cast<std::size_t>(c);
        h *= kFnvPrime;
      }
      return h;
    }
  };

  /// @brief An inclusive range of cells.
  struct Range {
    /// @brief First cell.
    Key lo{};
    /// @brief Last cell.
    Key hi{};
  };

  /// @brief The cells covered by a box, or nothing when it is non-finite or covers too many.
  /// @param box The box.
  /// @return The range, or nothing for an oversized box.
  [[nodiscard]] std::optional<Range> range_of(const BoxType& box) const {
    Range r;
    double count = 1.0;
    for (std::size_t d = 0; d < Dim; ++d) {
      const double lo = std::floor(box.lo.v.at(d) / cell_);
      const double hi = std::floor(box.hi.v.at(d) / cell_);
      if (!(std::fabs(lo) <= kMaxCellCoord) || !(std::fabs(hi) <= kMaxCellCoord)) {
        return std::nullopt;
      }
      r.lo.at(d) = static_cast<std::int64_t>(lo);
      r.hi.at(d) = static_cast<std::int64_t>(hi);
      count *= hi - lo + 1.0;
    }
    if (count > kMaxCellsPerObject) {
      return std::nullopt;
    }
    return r;
  }

  /// @brief Calls `f` for every cell of a range.
  /// @param r The range.
  /// @param f The callback taking a Key.
  template <class F>
  static void for_cells(const Range& r, const F& f) {
    Key cur = r.lo;
    while (true) {
      f(cur);
      std::size_t d = 0;
      for (; d < Dim; ++d) {
        if (cur.at(d) < r.hi.at(d)) {
          ++cur.at(d);
          break;
        }
        cur.at(d) = r.lo.at(d);
      }
      if (d == Dim) {
        return;
      }
    }
  }

  /// @brief Removes an id from a vector.
  /// @param ids The vector.
  /// @param id The id.
  static void erase_id(std::vector<Id>& ids, const Id& id) {
    const auto it = std::ranges::find(ids, id);
    if (it != ids.end()) {
      std::iter_swap(it, ids.end() - 1);
      ids.pop_back();
    }
  }

  /// @brief Cell edge length.
  double cell_;
  /// @brief Cells to ids.
  std::unordered_map<Key, std::vector<Id>, KeyHash> cells_;
  /// @brief Objects too large (or too far) to register in cells; every query considers them.
  std::vector<Id> oversized_;
};

}  // namespace detail

/// @brief A quadtree over 2D boxes. Objects outside the world box are kept at the root and found by every query.
/// @tparam Id Ordered, equality-comparable id type.
template <class Id>
class Quadtree : public detail::IndexBase<Id, 2, detail::TreeStrategy<Id, 2>> {
 public:
  /// @brief Creates the tree.
  /// @param world The root box.
  /// @param max_bucket Items per leaf before it splits (at least 1).
  /// @param max_depth Deepest level (at most 32).
  /// @throws InvalidArgumentError for an invalid world or option.
  explicit Quadtree(const Box<2>& world, std::size_t max_bucket = 8, std::size_t max_depth = 16)
      : Base(detail::TreeStrategy<Id, 2>(world, max_bucket, max_depth)) {}

 private:
  /// @brief The base class.
  using Base = detail::IndexBase<Id, 2, detail::TreeStrategy<Id, 2>>;
};

/// @brief An octree over 3D boxes. Objects outside the world box are kept at the root and found by every query.
/// @tparam Id Ordered, equality-comparable id type.
template <class Id>
class Octree : public detail::IndexBase<Id, 3, detail::TreeStrategy<Id, 3>> {
 public:
  /// @brief Creates the tree.
  /// @param world The root box.
  /// @param max_bucket Items per leaf before it splits (at least 1).
  /// @param max_depth Deepest level (at most 32).
  /// @throws InvalidArgumentError for an invalid world or option.
  explicit Octree(const Box<3>& world, std::size_t max_bucket = 8, std::size_t max_depth = 16)
      : Base(detail::TreeStrategy<Id, 3>(world, max_bucket, max_depth)) {}

 private:
  /// @brief The base class.
  using Base = detail::IndexBase<Id, 3, detail::TreeStrategy<Id, 3>>;
};

/// @brief A uniform hash grid with no world limits.
/// @tparam Id Ordered, equality-comparable id type.
/// @tparam Dim Dimension.
template <class Id, std::size_t Dim>
class SpatialHash : public detail::IndexBase<Id, Dim, detail::HashStrategy<Id, Dim>> {
 public:
  /// @brief Creates the grid.
  /// @param cell_size Finite positive cell edge length, ideally close to a typical object size.
  /// @throws InvalidArgumentError for a bad cell size.
  explicit SpatialHash(double cell_size) : Base(detail::HashStrategy<Id, Dim>(cell_size)) {}

 private:
  /// @brief The base class.
  using Base = detail::IndexBase<Id, Dim, detail::HashStrategy<Id, Dim>>;
};

}  // namespace trysac::spatial_index
