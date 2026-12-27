# Architecture

`trysac::spatial_index` has three public indexes behind one interface.

- `geometry.hpp` / `geometry.cpp`: `Point`, `Box`, `Hit`, `IndexStats`, `InvalidArgumentError` and the pure predicates (`touches`, `contains`, `distance`, `ray_entry`, `normalize_direction`). `geometry.cpp` holds the only compiled code: the error class and the throw helper.
- `index.hpp`: `detail::IndexBase<Id, Dim, Strategy>` implements every public operation once, on top of a strategy that only stores objects and returns candidate ids. The exact tests (touching, distance, ray entry) are applied by the base, so the strategies cannot disagree on results.
- `TreeStrategy` (Quadtree and Octree): an object lives in the smallest node that fully contains it, so it is stored once. Objects outside the world box stay in the root. A leaf splits when it holds more than `max_bucket` items and is above `max_depth`; empty subtrees are pruned on erase.
- `HashStrategy` (SpatialHash): an object is registered in every cell it covers. Boxes covering more than 1024 cells, or with non-finite cell coordinates, go to an oversized list that every query checks. The base removes duplicates.

`nearest` searches a growing box around the point (the radius doubles, with a margin of 2x) until `k` objects lie within the radius, then falls back to all objects if the radius overflows. `raycast` queries the bounding box of the ray segment and applies the slab test.

Invalid input throws `InvalidArgumentError` before any state changes. Objects are not thread safe.
