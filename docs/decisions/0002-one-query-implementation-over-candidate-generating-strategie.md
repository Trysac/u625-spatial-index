# One query implementation over candidate-generating strategies

Status: accepted (generated, pending human review)

## Context

Quadtree, octree and spatial hash need the same operations (range, nearest, ray, pairs). Implementing each query three times would let the structures disagree on edge cases such as touching boxes or ties.

## Decision

A single IndexBase template implements insert, update, erase, query, nearest, raycast, for_each_pair and stats. It keeps the box of every object in an ordered map and asks a strategy only for candidate ids, then applies the exact geometric tests. TreeStrategy serves both Quadtree and Octree through the dimension parameter; HashStrategy serves SpatialHash. Nearest queries use an expanding box search and raycast uses the bounding box of the ray segment.

## Consequences

Results are identical across structures by construction and tests compare them with a linear search. Each query costs an extra sort and an ordered-map lookup per candidate, and nearest repeats searches while the radius grows. A tree-specific best-first nearest or ray traversal could be added later behind the strategy without changing the API.
