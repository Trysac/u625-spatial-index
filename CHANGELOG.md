# Changelog

All notable changes to this project are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and this project
adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- Add Quadtree, Octree and SpatialHash with one interface for range, nearest, ray and pair queries, validated input, stats and tests against a BruteForce reference.
- Initial project structure from the factory utility template.

### Fixed

- Distances no longer overflow or underflow, so `nearest` orders very far and very close objects correctly.
