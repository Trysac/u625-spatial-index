# Testing

## Running

```sh
cmake -P scripts/check.cmake -- tests   # Catch2 tests under llvm-cov
cmake -P scripts/check.cmake            # every gate, as CI and the factory run it
```

## Policy

- Line coverage of the library (`include/` and `src/`, measured by llvm-cov) must stay at or above 80 %; the gate fails below it.
- Tests exercise the public API and assert returned values, thrown `InvalidArgumentError` codes and the exception type.
- Property tests compare every query of each index with the linear reference `BruteForce` over 200 scenes; scene generation uses `std::mt19937_64` with fixed seeds, not Catch2 generators.
- Tests are deterministic: no network, no wall clock assertions, no dependence on test order.

## Tests that exist

- `tests/spatial_index_test.cpp`: unit tests for the public API. Tags: `[query]` (touching objects reported once, for Quadtree and SpatialHash), `[nearest]` (sorting, k = 0, far objects, overflow), `[raycast]` (hit order, zero direction, bad distance, non-finite input, overflowing segments), `[pairs]` (each touching pair once, lower id first), `[lifecycle]` (duplicate and missing ids), `[invalid]` (NaN, infinity, inverted boxes, unchanged state), `[outside]` (objects at 1e9 and -1e9), `[depth]` (1000 objects at one point stay within max_depth), `[stats]` (nodes, depth, max_bucket, shrinking after erase), `[options]` (bad options), `[api]` (insert, update, erase, size on all three indexes), `[misc]` (degenerate world, string ids), `[hash]` (oversized boxes, huge queries, negative coordinates), `[geometry]` (distance, contains, touches, ray_entry, normalize_direction, InvalidArgumentError).
- `tests/brute_force_test.cpp`: the `BruteForce` reference class and property test `[property]` that compares all queries and `for_each_pair` of Quadtree, Octree and SpatialHash with it for 200 seeded scenes with moving objects. Tag `[timing]`: a function that prints the time of a linear search, a quadtree and a spatial hash for the same queries; it asserts only that the result counts agree, never a time.

## Tiers

There is one tier: every test runs in the local gate and in CI. No test needs a network or an external tool.

## Layout

Tests live in `tests/`, one `*_test.cpp` file per area, all linked into one Catch2 executable. Fixtures and golden files, if any, go in `tests/fixtures/` (never compiled); tests open them relative to the repository root, the working directory of the test run.
