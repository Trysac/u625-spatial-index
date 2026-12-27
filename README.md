# spatial-index

Quadtree, octree and spatial hash with one interface for range, nearest-neighbour and ray queries over moving objects (C++20, header templates plus a small compiled part).

## Problem

Checking every pair of objects is practical with about fifty objects and impractical with fifty thousand. Each spatial structure usually has its own interface, so switching between them means rewriting the code that queries them. This library offers a quadtree, an octree and a spatial hash behind one interface.

## Install

The package is not published. Use it from the repository with CMake:

```
git clone https://github.com/Trysac/u625-spatial-index
```

Then `add_subdirectory(u625-spatial-index)` and link the target `trysac::spatial_index`.

## Usage

```cpp
#include <vector>
#include "trysac/spatial_index/index.hpp"
namespace si = trysac::spatial_index;
int main() {
  si::Quadtree<int> tree(si::make_box(si::make_point(0, 0), si::make_point(100, 100)));
  tree.insert(1, si::make_box(si::make_point(10, 10), si::make_point(20, 20)));
  std::vector<int> out;
  tree.query(si::make_box(si::make_point(0, 0), si::make_point(15, 15)), out);
  return out.size() == 1 ? 0 : 1;
}
```

## Public API

- `Quadtree<Id>` (2D) and `Octree<Id>` (3D) are built from a world `Box`, with optional `max_bucket` and `max_depth` arguments.
- `SpatialHash<Id, Dim>` is built from a cell size.
- `Box<Dim>` and `Point<Dim>` are created with `make_box(min, max)` and `make_point(...)`.
- `Hit<Id>` has `id` and `distance`. `IndexStats` has `nodes`, `depth` and `max_bucket`.
- Every index has `insert(id, box)`, `update(id, box)`, `erase(id)`, `size()`, `query(box, out)`, `nearest(point, k)`, `raycast(origin, direction, max_distance)`, `for_each_pair(f)` and `stats()`. Ids must be ordered and equality comparable.

## Semantics

- Boxes are closed: boxes that share only an edge or a corner touch.
- `query(box, out)` clears `out` and gives each touching object exactly once, sorted by id.
- `nearest(point, k)` returns up to `k` pairs of id and distance, sorted by distance and then by id; `k = 0` gives an empty vector.
- `raycast(origin, direction, max_distance)` normalizes the direction, so distances are real lengths. Hits are ordered by entry distance (0 when the origin is inside the box).
- `for_each_pair(f)` calls `f(lower_id, higher_id)` once for each touching pair.
- Objects outside the world box are kept in the root of the tree and are found by every query.
- `insert` of an existing id returns `false`; `update` or `erase` of a missing id returns `false`.
- `stats()` returns `nodes`, `depth` (the root is 0) and `max_bucket`.

## Errors and limits

All invalid input throws `si::InvalidArgumentError`, which derives from `std::invalid_argument` and has a stable `code()`. The check runs before any state changes.

| Code | Raised when |
|---|---|
| `non_finite` | a coordinate is NaN or infinite |
| `inverted_box` | a box has min greater than max on some axis |
| `zero_direction` | a ray or `normalize_direction` gets a zero vector |
| `bad_distance` | `max_distance` is negative, NaN or infinite |
| `bad_option` | `max_bucket` is 0, `max_depth` is above 32, or a cell size is not finite and positive |

Objects are not thread safe.

## Which structure to choose

- **Quadtree / Octree**: the best choice for a bounded world with uneven density (clusters and empty areas), because the tree adapts its depth. Use the quadtree for 2D and the octree for 3D.
- **SpatialHash**: the best choice for a roughly uniform density, objects of similar size, an unbounded or unknown world and many moving objects, because updates touch only a few cells. Set the cell size close to a typical object size. Objects that cover very many cells are kept in a separate list that every query checks.
- For a very small number of objects a linear scan is simpler. The test suite contains a timing function that prints a comparison; it asserts no time, and this README quotes no benchmark numbers.

See [docs/SECURITY.md](docs/SECURITY.md) for the threat model.

## How to verify

```
cmake -P scripts/configure.cmake
cmake -P scripts/check.cmake
```

The second command runs every gate (format, build with warnings as errors, clang-tidy, tests with coverage, documentation, secret scan). The tests compare all queries with a linear search (`BruteForce`) over 200 random scenes with moving objects, using fixed seeds.

## License

MIT.
