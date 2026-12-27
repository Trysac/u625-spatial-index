#include <algorithm>
#include <catch2/catch_test_macros.hpp>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <iostream>
#include <map>
#include <random>
#include <utility>
#include <vector>

#include "trysac/spatial_index/index.hpp"

namespace si = trysac::spatial_index;

namespace {

constexpr unsigned kObjects = 40;

/// A linear search over every object: the obviously correct reference.
template <class Id, std::size_t Dim>
class BruteForce {
 public:
  bool insert(const Id& id, const si::Box<Dim>& b) { return items_.emplace(id, b).second; }
  bool update(const Id& id, const si::Box<Dim>& b) {
    const auto it = items_.find(id);
    if (it == items_.end()) {
      return false;
    }
    it->second = b;
    return true;
  }
  bool erase(const Id& id) { return items_.erase(id) > 0; }
  [[nodiscard]] std::size_t size() const { return items_.size(); }

  [[nodiscard]] std::vector<Id> query(const si::Box<Dim>& b) const {
    std::vector<Id> out;
    for (const auto& e : items_) {
      if (si::touches(e.second, b)) {
        out.push_back(e.first);
      }
    }
    return out;
  }

  [[nodiscard]] std::vector<std::pair<Id, double>> nearest(const si::Point<Dim>& p, std::size_t k) const {
    std::vector<std::pair<Id, double>> all;
    all.reserve(items_.size());
    for (const auto& e : items_) {
      all.emplace_back(e.first, si::distance(e.second, p));
    }
    std::ranges::sort(all, [](const auto& a, const auto& b) {
      return a.second < b.second || (a.second == b.second && a.first < b.first);
    });
    if (all.size() > k) {
      all.erase(all.begin() + static_cast<std::ptrdiff_t>(k), all.end());
    }
    return all;
  }

  [[nodiscard]] std::vector<std::pair<Id, double>> raycast(const si::Point<Dim>& o, const si::Point<Dim>& d,
                                                           double max) const {
    const auto dir = si::normalize_direction(d);
    std::vector<std::pair<Id, double>> hits;
    for (const auto& e : items_) {
      const auto t = si::ray_entry(o, dir, e.second);
      if (t && *t <= max) {
        hits.emplace_back(e.first, *t);
      }
    }
    std::ranges::sort(hits, [](const auto& a, const auto& b) {
      return a.second < b.second || (a.second == b.second && a.first < b.first);
    });
    return hits;
  }

  [[nodiscard]] std::vector<std::pair<Id, Id>> pairs() const {
    std::vector<std::pair<Id, Id>> out;
    for (const auto& a : items_) {
      for (const auto& b : items_) {
        if (a.first < b.first && si::touches(a.second, b.second)) {
          out.emplace_back(a.first, b.first);
        }
      }
    }
    return out;
  }

 private:
  std::map<Id, si::Box<Dim>> items_;
};

double rnd(std::mt19937_64& g, double lo, double hi) { return std::uniform_real_distribution<double>(lo, hi)(g); }

template <std::size_t Dim>
si::Box<Dim> random_box(std::mt19937_64& g) {
  si::Box<Dim> b;
  const bool is_point = g() % 4 == 0;
  for (std::size_t i = 0; i < Dim; ++i) {
    const double lo = rnd(g, -10.0, 110.0);
    b.lo.v.at(i) = lo;
    b.hi.v.at(i) = lo + (is_point ? 0.0 : rnd(g, 0.0, 15.0));
  }
  return b;
}

template <std::size_t Dim>
si::Point<Dim> random_point(std::mt19937_64& g, double lo, double hi) {
  si::Point<Dim> p;
  for (std::size_t i = 0; i < Dim; ++i) {
    p.v.at(i) = rnd(g, lo, hi);
  }
  return p;
}

template <class Index, std::size_t Dim>
void compare_all(const Index& idx, const BruteForce<int, Dim>& ref, std::mt19937_64& g) {
  for (int q = 0; q < 5; ++q) {
    const auto box = random_box<Dim>(g);
    std::vector<int> out;
    idx.query(box, out);
    REQUIRE(out == ref.query(box));
  }
  for (int q = 0; q < 3; ++q) {
    const auto p = random_point<Dim>(g, -10.0, 110.0);
    const std::size_t k = g() % 9;
    REQUIRE(idx.nearest(p, k) == ref.nearest(p, k));
  }
  for (int q = 0; q < 3; ++q) {
    const auto o = random_point<Dim>(g, -10.0, 110.0);
    const auto d = random_point<Dim>(g, -1.0, 1.0);
    const double max = rnd(g, 0.0, 150.0);
    std::vector<std::pair<int, double>> got;
    for (const auto& h : idx.raycast(o, d, max)) {
      got.emplace_back(h.id, h.distance);
    }
    REQUIRE(got == ref.raycast(o, d, max));
  }
  std::vector<std::pair<int, int>> pairs;
  idx.for_each_pair([&](int a, int b) {
    REQUIRE(a < b);
    pairs.emplace_back(a, b);
  });
  std::ranges::sort(pairs);
  auto want = ref.pairs();
  std::ranges::sort(want);
  REQUIRE(pairs == want);
}

template <class Index, std::size_t Dim>
void check_scene(Index& idx, std::uint64_t seed) {
  std::mt19937_64 g(seed);
  BruteForce<int, Dim> ref;
  for (unsigned id = 0; id < kObjects; ++id) {
    const auto b = random_box<Dim>(g);
    REQUIRE(idx.insert(static_cast<int>(id), b) == ref.insert(static_cast<int>(id), b));
  }
  for (int round = 0; round < 4; ++round) {
    for (int m = 0; m < 10; ++m) {
      const int id = static_cast<int>(g() % kObjects);
      const auto box = random_box<Dim>(g);
      switch (g() % 4) {
        case 0:
          REQUIRE(idx.erase(id) == ref.erase(id));
          break;
        case 1:
          REQUIRE(idx.insert(id, box) == ref.insert(id, box));
          break;
        default:
          REQUIRE(idx.update(id, box) == ref.update(id, box));
          break;
      }
    }
    REQUIRE(idx.size() == ref.size());
    compare_all<Index, Dim>(idx, ref, g);
  }
}

/// Prints how long a linear search, a quadtree and a hash take for the same queries; asserts no time.
bool print_timing_comparison(std::size_t count, std::uint64_t seed) {
  std::mt19937_64 g(seed);
  BruteForce<int, 2> brute;
  si::Quadtree<int> tree(si::make_box(si::make_point(0, 0), si::make_point(100, 100)));
  si::SpatialHash<int, 2> hash(5.0);
  for (std::size_t i = 0; i < count; ++i) {
    const auto b = random_box<2>(g);
    brute.insert(static_cast<int>(i), b);
    tree.insert(static_cast<int>(i), b);
    hash.insert(static_cast<int>(i), b);
  }
  std::vector<si::Box<2>> queries;
  queries.reserve(200);
  for (int i = 0; i < 200; ++i) {
    queries.push_back(random_box<2>(g));
  }
  const auto run = [&](const char* name, auto&& fn) {
    const auto start = std::chrono::steady_clock::now();
    std::size_t total = 0;
    for (const auto& q : queries) {
      total += fn(q);
    }
    const auto ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count();
    std::cout << name << ": " << ms << " ms, " << total << " results" << '\n';
    return total;
  };
  std::vector<int> out;
  const std::size_t a = run("brute force", [&](const auto& q) { return brute.query(q).size(); });
  const std::size_t b = run("quadtree", [&](const auto& q) {
    tree.query(q, out);
    return out.size();
  });
  const std::size_t c = run("spatial hash", [&](const auto& q) {
    hash.query(q, out);
    return out.size();
  });
  return a == b && b == c;
}

}  // namespace

TEST_CASE("all queries equal BruteForce for 200 random scenes with moving objects", "[property]") {
  const auto w2 = si::make_box(si::make_point(0, 0), si::make_point(100, 100));
  const auto w3 = si::make_box(si::make_point(0, 0, 0), si::make_point(100, 100, 100));
  for (std::uint64_t seed = 1; seed <= 200; ++seed) {
    si::Quadtree<int> quad(w2, 4, 6);
    check_scene<si::Quadtree<int>, 2>(quad, seed);
    si::SpatialHash<int, 2> hash2(7.5);
    check_scene<si::SpatialHash<int, 2>, 2>(hash2, seed);
    si::Octree<int> oct(w3, 4, 6);
    check_scene<si::Octree<int>, 3>(oct, seed);
    si::SpatialHash<int, 3> hash3(7.5);
    check_scene<si::SpatialHash<int, 3>, 3>(hash3, seed);
  }
}

TEST_CASE("timing comparison prints its numbers", "[timing]") { REQUIRE(print_timing_comparison(2000, 7)); }
