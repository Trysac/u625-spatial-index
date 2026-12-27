# Project record

## Objective

Provide a quadtree, an octree and a spatial hash behind one interface for range, nearest-neighbour and ray queries over moving objects, so that pair checks over large object sets are avoided and switching structures does not change calling code.

## Scope

- In scope: `Quadtree<Id>`, `Octree<Id>`, `SpatialHash<Id, Dim>`, with `insert`, `update`, `erase`, `size`, `query`, `nearest`, `raycast`, `for_each_pair` and `stats`, plus the public geometry types `Box`, `Point`, `Hit`, `IndexStats`.
- In scope: the public API documented in [README.md](../README.md), documented and tested.
- Out of scope: saving to disk, geographic coordinates, exact (non-box) shapes, and use of one index from several threads.
- Out of scope: anything that needs dependencies or I/O without an accepted ADR. The library uses only the C++ standard library.

## Timeline

| Date | Event                                                 |
| ---- | ----------------------------------------------------- |
| 2026 | Repository created from the factory utility template. |

## Effort metrics

Measured values only; a value that has not been measured stays "pending measurement".

| Metric                  | Value               |
| ----------------------- | ------------------- |
| Tokens (input / output) | 476824 / 87120      |
| Hours (human)           | pending measurement |
| Cost (USD)              | 0.7251              |
