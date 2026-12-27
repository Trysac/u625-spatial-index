#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "trysac/spatial_index/index.hpp"

namespace si = trysac::spatial_index;

namespace {

si::Box<2> box2(double x0, double y0, double x1, double y1) {
  return si::make_box(si::make_point(x0, y0), si::make_point(x1, y1));
}

si::Box<3> box3(double x0, double y0, double z0, double x1, double y1, double z1) {
  return si::make_box(si::make_point(x0, y0, z0), si::make_point(x1, y1, z1));
}

si::Point<2> pt2(double x, double y) { return si::make_point(x, y); }

constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr double kInf = std::numeric_limits<double>::infinity();

template <class F>
std::string code_of(const F& f) {
  try {
    f();
  } catch (const si::InvalidArgumentError& e) {
    return e.code();
  }
  return "";
}

template <class Index>
void fill_scene(Index& idx) {
  REQUIRE(idx.insert(1, box2(40, 40, 60, 60)));
  REQUIRE(idx.insert(2, box2(10, 10, 20, 20)));
  REQUIRE(idx.insert(3, box2(60, 60, 70, 70)));
  REQUIRE(idx.insert(4, box2(80, 0, 90, 5)));
}

template <class Index>
void check_touching(Index& idx) {
  fill_scene(idx);
  std::vector<int> out{99};
  idx.query(box2(0, 0, 100, 100), out);
  CHECK(out == (std::vector<int>{1, 2, 3, 4}));
  idx.query(box2(20, 20, 40, 40), out);
  CHECK(out == (std::vector<int>{1, 2}));
  idx.query(box2(20.5, 0, 39, 100), out);
  CHECK(out.empty());
  idx.query(box2(60, 0, 80, 5), out);
  CHECK(out == (std::vector<int>{4}));
}

template <class Index>
void check_nearest(Index& idx) {
  REQUIRE(idx.insert(7, box2(10, 10, 10, 10)));
  REQUIRE(idx.insert(3, box2(20, 10, 20, 10)));
  REQUIRE(idx.insert(9, box2(50, 10, 50, 10)));
  CHECK(idx.nearest(pt2(15, 10), 0).empty());
  CHECK(idx.nearest(pt2(15, 10), 2) == (std::vector<std::pair<int, double>>{{3, 5.0}, {7, 5.0}}));
  const auto all = idx.nearest(pt2(15, 10), 10);
  REQUIRE(all.size() == 3);
  CHECK(all.back() == (std::pair<int, double>{9, 35.0}));
  CHECK_THROWS_AS(idx.nearest(pt2(kNaN, 0), 1), std::invalid_argument);
}

template <class Index>
void check_raycast(Index& idx) {
  REQUIRE(idx.insert(1, box2(10, 0, 20, 10)));
  REQUIRE(idx.insert(2, box2(30, 0, 40, 10)));
  REQUIRE(idx.insert(3, box2(50, 50, 60, 60)));
  const auto hits = idx.raycast(pt2(0, 5), pt2(2, 0), 100.0);
  REQUIRE(hits.size() == 2);
  CHECK(hits.at(0).id == 1);
  CHECK(hits.at(0).distance == 10.0);
  CHECK(hits.at(1).id == 2);
  CHECK(hits.at(1).distance == 30.0);
  CHECK(idx.raycast(pt2(0, 5), pt2(2, 0), 20.0).size() == 1);
  CHECK(idx.raycast(pt2(15, 5), pt2(1, 0), 100.0).front().distance == 0.0);
  const auto vertical = idx.raycast(pt2(15, -5), pt2(0, 1), 100.0);
  REQUIRE(vertical.size() == 1);
  CHECK(vertical.at(0).distance == 5.0);
  CHECK(idx.raycast(pt2(25, -5), pt2(0, 1), 100.0).empty());
  CHECK_THROWS_AS(idx.raycast(pt2(0, 0), pt2(0, 0), 1.0), std::invalid_argument);
  CHECK(code_of([&] { static_cast<void>(idx.raycast(pt2(0, 0), pt2(0, 0), 1.0)); }) == "zero_direction");
  CHECK(code_of([&] { static_cast<void>(idx.raycast(pt2(0, 0), pt2(1, 0), -1.0)); }) == "bad_distance");
  CHECK(code_of([&] { static_cast<void>(idx.raycast(pt2(0, 0), pt2(1, 0), kNaN)); }) == "bad_distance");
  CHECK(code_of([&] { static_cast<void>(idx.raycast(pt2(0, 0), pt2(1, 0), kInf)); }) == "bad_distance");
  CHECK(code_of([&] { static_cast<void>(idx.raycast(pt2(kNaN, 0), pt2(1, 0), 1.0)); }) == "non_finite");
  CHECK(code_of([&] { static_cast<void>(idx.raycast(pt2(0, 0), pt2(kNaN, 0), 1.0)); }) == "non_finite");
}

template <class Index>
void check_pairs(Index& idx) {
  REQUIRE(idx.insert(5, box2(10, 10, 20, 20)));
  REQUIRE(idx.insert(2, box2(0, 0, 10, 10)));
  REQUIRE(idx.insert(1, box2(5, 5, 15, 15)));
  REQUIRE(idx.insert(9, box2(100, 100, 101, 101)));
  std::vector<std::pair<int, int>> pairs;
  idx.for_each_pair([&](int a, int b) { pairs.emplace_back(a, b); });
  std::ranges::sort(pairs);
  CHECK(pairs == (std::vector<std::pair<int, int>>{{1, 2}, {1, 5}, {2, 5}}));
}

template <class Index>
void check_lifecycle(Index& idx) {
  CHECK(idx.insert(1, box2(10, 10, 20, 20)));
  CHECK_FALSE(idx.insert(1, box2(50, 50, 60, 60)));
  CHECK(idx.size() == 1);
  CHECK_FALSE(idx.update(2, box2(0, 0, 1, 1)));
  CHECK(idx.update(1, box2(70, 70, 80, 80)));
  std::vector<int> out;
  idx.query(box2(0, 0, 30, 30), out);
  CHECK(out.empty());
  idx.query(box2(75, 75, 76, 76), out);
  CHECK(out == (std::vector<int>{1}));
  CHECK(idx.erase(1));
  CHECK_FALSE(idx.erase(1));
  CHECK(idx.size() == 0);
}

template <class Index>
void check_invalid(Index& idx) {
  REQUIRE(idx.insert(1, box2(10, 10, 20, 20)));
  CHECK_THROWS_AS(idx.insert(2, box2(kNaN, 0, 1, 1)), std::invalid_argument);
  CHECK_THROWS_AS(idx.insert(2, box2(0, 0, kInf, 1)), std::invalid_argument);
  CHECK_THROWS_AS(idx.insert(2, box2(5, 5, 1, 1)), std::invalid_argument);
  CHECK(code_of([&] { idx.insert(2, box2(5, 5, 1, 1)); }) == "inverted_box");
  CHECK(code_of([&] { idx.insert(2, box2(kNaN, 0, 1, 1)); }) == "non_finite");
  CHECK_THROWS_AS(idx.update(1, box2(5, 5, 1, 1)), std::invalid_argument);
  std::vector<int> out;
  CHECK_THROWS_AS(idx.query(box2(5, 5, 1, 1), out), std::invalid_argument);
  CHECK(idx.size() == 1);
  idx.query(box2(10, 10, 20, 20), out);
  CHECK(out == (std::vector<int>{1}));
}

}  // namespace

TEST_CASE("a query gives each touching object once", "[query]") {
  si::Quadtree<int> tree(box2(0, 0, 100, 100), 1, 5);
  check_touching(tree);
  si::SpatialHash<int, 2> hash(10.0);
  check_touching(hash);
}

TEST_CASE("nearest returns sorted pairs and k = 0 is empty", "[nearest]") {
  si::Quadtree<int> tree(box2(0, 0, 100, 100), 1, 5);
  check_nearest(tree);
  si::SpatialHash<int, 2> hash(10.0);
  check_nearest(hash);
}

TEST_CASE("raycast orders hits and rejects a zero direction", "[raycast]") {
  si::Quadtree<int> tree(box2(0, 0, 100, 100), 1, 5);
  check_raycast(tree);
  si::SpatialHash<int, 2> hash(10.0);
  check_raycast(hash);
}

TEST_CASE("each touching pair is given once with the lower id first", "[pairs]") {
  si::Quadtree<int> tree(box2(0, 0, 100, 100), 1, 5);
  check_pairs(tree);
  si::SpatialHash<int, 2> hash(10.0);
  check_pairs(hash);
}

TEST_CASE("insert, update and erase report missing and duplicate ids", "[lifecycle]") {
  si::Quadtree<int> tree(box2(0, 0, 100, 100), 1, 5);
  check_lifecycle(tree);
  si::SpatialHash<int, 2> hash(10.0);
  check_lifecycle(hash);
}

TEST_CASE("NaN, infinity or min > max throws and changes nothing", "[invalid]") {
  si::Quadtree<int> tree(box2(0, 0, 100, 100), 1, 5);
  check_invalid(tree);
  si::SpatialHash<int, 2> hash(10.0);
  check_invalid(hash);
  si::Octree<int> oct(box3(0, 0, 0, 100, 100, 100));
  REQUIRE(oct.insert(1, box3(1, 1, 1, 2, 2, 2)));
  CHECK_THROWS_AS(oct.insert(2, box3(1, 1, 1, kNaN, 2, 2)), std::invalid_argument);
  CHECK_THROWS_AS(oct.insert(2, box3(3, 1, 1, 2, 2, 2)), std::invalid_argument);
  CHECK(oct.size() == 1);
}

TEST_CASE("objects outside the world box are kept and found at 1e9", "[outside]") {
  si::Quadtree<int> tree(box2(0, 0, 100, 100), 1, 5);
  REQUIRE(tree.insert(1, box2(1e9, 1e9, 1e9 + 1, 1e9 + 1)));
  REQUIRE(tree.insert(2, box2(10, 10, 20, 20)));
  REQUIRE(tree.insert(3, box2(-1e9, -1e9, -1e9, -1e9)));
  std::vector<int> out;
  tree.query(box2(1e9 - 1, 1e9 - 1, 2e9, 2e9), out);
  CHECK(out == (std::vector<int>{1}));
  tree.query(box2(0, 0, 100, 100), out);
  CHECK(out == (std::vector<int>{2}));
  CHECK(tree.nearest(pt2(1e9, 1e9), 1) == (std::vector<std::pair<int, double>>{{1, 0.0}}));
  CHECK(tree.nearest(pt2(-1e9, -1e9), 1).front().first == 3);
  CHECK(tree.erase(1));
  tree.query(box2(1e9 - 1, 1e9 - 1, 2e9, 2e9), out);
  CHECK(out.empty());

  si::Octree<int> oct(box3(0, 0, 0, 100, 100, 100), 1, 5);
  REQUIRE(oct.insert(1, box3(1e9, 1e9, 1e9, 1e9, 1e9, 1e9)));
  REQUIRE(oct.insert(2, box3(1, 1, 1, 2, 2, 2)));
  oct.query(box3(0, 0, 0, 2e9, 2e9, 2e9), out);
  CHECK(out == (std::vector<int>{1, 2}));
  CHECK(oct.nearest(si::make_point(1e9, 1e9, 1e9), 1).front().first == 1);

  si::SpatialHash<int, 3> hash(10.0);
  REQUIRE(hash.insert(1, box3(1e9, 1e9, 1e9, 1e9, 1e9, 1e9)));
  hash.query(box3(1e9 - 1, 1e9 - 1, 1e9 - 1, 1e9 + 1, 1e9 + 1, 1e9 + 1), out);
  CHECK(out == (std::vector<int>{1}));
}

TEST_CASE("a thousand objects at the same point do not divide the tree beyond max_depth", "[depth]") {
  si::Quadtree<int> tree(box2(0, 0, 100, 100), 4, 6);
  for (int i = 0; i < 1000; ++i) {
    REQUIRE(tree.insert(i, box2(50, 50, 50, 50)));
  }
  CHECK(tree.size() == 1000);
  const si::IndexStats s = tree.stats();
  CHECK(s.depth <= 6);
  CHECK(s.nodes <= 1 + (4 * 6));
  CHECK(s.max_bucket == 1000);
  std::vector<int> out;
  tree.query(box2(50, 50, 50, 50), out);
  CHECK(out.size() == 1000);

  si::Octree<int> oct(box3(0, 0, 0, 100, 100, 100), 4, 6);
  for (int i = 0; i < 1000; ++i) {
    REQUIRE(oct.insert(i, box3(50, 50, 50, 50, 50, 50)));
  }
  CHECK(oct.stats().depth <= 6);
  CHECK(oct.stats().nodes <= 1 + (8 * 6));
}

TEST_CASE("stats reports nodes, depth and max_bucket and shrinks after erase", "[stats]") {
  si::Quadtree<int> tree(box2(0, 0, 100, 100), 2, 5);
  CHECK(tree.stats().nodes == 1);
  CHECK(tree.stats().depth == 0);
  CHECK(tree.stats().max_bucket == 0);
  for (int i = 0; i < 40; ++i) {
    const double c = i * 2.0;
    REQUIRE(tree.insert(i, box2(c, c, c + 0.5, c + 0.5)));
  }
  CHECK(tree.stats().nodes > 1);
  CHECK(tree.stats().depth >= 1);
  for (int i = 0; i < 40; ++i) {
    REQUIRE(tree.erase(i));
  }
  CHECK(tree.stats().nodes == 1);
  REQUIRE(tree.insert(1, box2(1, 1, 2, 2)));
  CHECK(tree.stats().max_bucket == 1);

  si::SpatialHash<int, 2> hash(10.0);
  CHECK(hash.stats().nodes == 0);
  CHECK(hash.stats().depth == 0);
  REQUIRE(hash.insert(1, box2(1, 1, 2, 2)));
  REQUIRE(hash.insert(2, box2(3, 3, 4, 4)));
  CHECK(hash.stats().nodes == 1);
  CHECK(hash.stats().depth == 1);
  CHECK(hash.stats().max_bucket == 2);
  REQUIRE(hash.erase(1));
  REQUIRE(hash.erase(2));
  CHECK(hash.stats().nodes == 0);
}

TEST_CASE("bad options throw a coded error", "[options]") {
  CHECK(code_of([] { const si::Quadtree<int> t(box2(0, 0, 1, 1), 0, 4); }) == "bad_option");
  CHECK(code_of([] { const si::Quadtree<int> t(box2(0, 0, 1, 1), 4, 33); }) == "bad_option");
  CHECK(code_of([] { const si::Quadtree<int> t(box2(1, 1, 0, 0)); }) == "inverted_box");
  CHECK(code_of([] { const si::Octree<int> t(box3(0, 0, 0, kNaN, 1, 1)); }) == "non_finite");
  CHECK(code_of([] { const si::SpatialHash<int, 2> h(0.0); }) == "bad_option");
  CHECK(code_of([] { const si::SpatialHash<int, 2> h(kNaN); }) == "bad_option");
  CHECK(code_of([] { const si::SpatialHash<int, 2> h(kInf); }) == "bad_option");
  CHECK(code_of([] { const si::SpatialHash<int, 2> h(-1.0); }) == "bad_option");
}

TEST_CASE("Quadtree<Id>, Octree<Id> and SpatialHash<Id, Dim> have insert, update, erase and size", "[api]") {
  si::Quadtree<int> q(box2(0, 0, 10, 10));
  si::Octree<int> o(box3(0, 0, 0, 10, 10, 10));
  si::SpatialHash<int, 2> h(2.0);
  CHECK(q.insert(1, box2(1, 1, 2, 2)));
  CHECK(o.insert(1, box3(1, 1, 1, 2, 2, 2)));
  CHECK(h.insert(1, box2(1, 1, 2, 2)));
  CHECK(q.update(1, box2(3, 3, 4, 4)));
  CHECK(o.update(1, box3(3, 3, 3, 4, 4, 4)));
  CHECK(h.update(1, box2(3, 3, 4, 4)));
  CHECK(q.size() == 1);
  CHECK(o.size() == 1);
  CHECK(h.size() == 1);
  CHECK(q.erase(1));
  CHECK(o.erase(1));
  CHECK(h.erase(1));
}

TEST_CASE("a degenerate world and string ids work", "[misc]") {
  si::Quadtree<std::string> tree(box2(5, 5, 5, 5), 1, 3);
  REQUIRE(tree.insert("a", box2(5, 5, 5, 5)));
  REQUIRE(tree.insert("b", box2(5, 5, 5, 5)));
  std::vector<std::string> out;
  tree.query(box2(0, 0, 10, 10), out);
  CHECK(out == (std::vector<std::string>{"a", "b"}));
  CHECK(tree.nearest(pt2(0, 0), 1).front().first == "a");
}

TEST_CASE("the hash handles oversized boxes, huge queries and negative coordinates", "[hash]") {
  si::SpatialHash<int, 2> hash(1.0);
  REQUIRE(hash.insert(1, box2(0, 0, 1e6, 1e6)));
  REQUIRE(hash.insert(2, box2(-5.5, -5.5, -4.5, -4.5)));
  REQUIRE(hash.insert(3, box2(1e30, 1e30, 1e30, 1e30)));
  std::vector<int> out;
  hash.query(box2(10, 10, 11, 11), out);
  CHECK(out == (std::vector<int>{1}));
  hash.query(box2(-6, -6, -5, -5), out);
  CHECK(out == (std::vector<int>{2}));
  hash.query(box2(-1e7, -1e7, 1e7, 1e7), out);
  CHECK(out == (std::vector<int>{1, 2}));
  CHECK(hash.erase(1));
  CHECK(hash.erase(3));
  hash.query(box2(-1e7, -1e7, 1e7, 1e7), out);
  CHECK(out == (std::vector<int>{2}));
  CHECK(hash.update(2, box2(50, 50, 52, 52)));
  hash.query(box2(-6, -6, -5, -5), out);
  CHECK(out.empty());
}

TEST_CASE("nearest finds far objects and survives overflow", "[nearest]") {
  si::Quadtree<int> tree(box2(0, 0, 100, 100), 1, 5);
  REQUIRE(tree.insert(1, box2(0, 0, 0, 0)));
  REQUIRE(tree.insert(2, box2(1e6, 0, 1e6, 0)));
  REQUIRE(tree.insert(3, box2(2e6, 0, 2e6, 0)));
  CHECK(tree.nearest(pt2(0, 0), 2) == (std::vector<std::pair<int, double>>{{1, 0.0}, {2, 1e6}}));

  si::SpatialHash<int, 2> hash(10.0);
  REQUIRE(hash.insert(1, box2(0, 0, 0, 0)));
  REQUIRE(hash.insert(2, box2(1e308, 0, 1e308, 0)));
  REQUIRE(hash.insert(3, box2(1e308, 1, 1e308, 1)));
  const auto r = hash.nearest(pt2(0, 0), 2);
  REQUIRE(r.size() == 2);
  CHECK(r.at(0).first == 1);
  CHECK(r.at(1).first == 2);
  CHECK(r.at(1).second == 1e308);
}

TEST_CASE("nearest orders very far and very close objects by distance, not by id", "[nearest]") {
  for (const double unit : {1e200, 1e-200}) {
    si::SpatialHash<int, 2> hash(unit);
    REQUIRE(hash.insert(1, box2(3 * unit, 4 * unit, 3 * unit, 4 * unit)));
    REQUIRE(hash.insert(2, box2(2 * unit, 0, 2 * unit, 0)));
    const auto r = hash.nearest(pt2(0, 0), 2);
    REQUIRE(r.size() == 2);
    CHECK(r.at(0).first == 2);
    CHECK(r.at(0).second == Catch::Approx(2 * unit).epsilon(1e-12));
    CHECK(r.at(1).first == 1);
    CHECK(r.at(1).second == Catch::Approx(5 * unit).epsilon(1e-12));
  }
  CHECK(std::isinf(si::distance(box2(1.7e308, 0, 1.7e308, 0), pt2(-1.7e308, 0))));
}

TEST_CASE("a ray whose segment overflows still finds objects", "[raycast]") {
  si::Quadtree<int> tree(box2(0, 0, 100, 100), 1, 5);
  REQUIRE(tree.insert(1, box2(1e308, 0, 1e308, 0)));
  const auto hits = tree.raycast(pt2(1e308, 0), pt2(1, 0), 1.7e308);
  REQUIRE(hits.size() == 1);
  CHECK(hits.at(0).distance == 0.0);
  si::SpatialHash<int, 2> hash(10.0);
  REQUIRE(hash.insert(1, box2(1e308, 0, 1e308, 0)));
  CHECK(hash.raycast(pt2(1e308, 0), pt2(1, 0), 1.7e308).size() == 1);
}

TEST_CASE("geometry predicates", "[geometry]") {
  CHECK(si::distance(box2(0, 0, 10, 10), pt2(13, 14)) == 5.0);
  CHECK(si::distance(box2(0, 0, 10, 10), pt2(5, 5)) == 0.0);
  CHECK(si::contains(box2(0, 0, 10, 10), box2(1, 1, 10, 10)));
  CHECK_FALSE(si::contains(box2(0, 0, 10, 10), box2(1, 1, 11, 10)));
  CHECK_FALSE(si::contains(box2(0, 0, 10, 10), box2(-1, 1, 5, 5)));
  CHECK(si::touches(box2(0, 0, 10, 10), box2(10, 0, 20, 10)));
  CHECK_FALSE(si::touches(box2(0, 0, 10, 10), box2(10.5, 0, 20, 10)));
  CHECK(si::ray_entry(pt2(-5, 5), pt2(1, 0), box2(0, 0, 10, 10)) == std::optional<double>(5.0));
  CHECK_FALSE(si::ray_entry(pt2(-5, 5), pt2(-1, 0), box2(0, 0, 10, 10)).has_value());
  CHECK_FALSE(si::ray_entry(pt2(-5, 20), pt2(1, 0), box2(0, 0, 10, 10)).has_value());
  CHECK_FALSE(si::ray_entry(pt2(-5, 20), pt2(1, 1), box2(0, 0, 10, 10)).has_value());
  const auto d = si::normalize_direction(pt2(3, 4));
  CHECK(d.v.at(0) == Catch::Approx(0.6));
  CHECK(d.v.at(1) == Catch::Approx(0.8));
  CHECK(code_of([] { static_cast<void>(si::normalize_direction(pt2(0, 0))); }) == "zero_direction");
  const si::InvalidArgumentError err("c", "m");
  CHECK(err.code() == "c");
  CHECK(std::string(err.what()) == "m");
}
