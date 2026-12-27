# Security notes

## Threat model

`spatial-index` is a pure library without I/O. It takes coordinates, ids and options from the caller and keeps them in memory. The threat model covers what the library defends against and what it leaves to the caller.

### Defended

- **Invalid numeric input**: NaN and infinite coordinates, boxes with min greater than max, NaN or infinite ray distances, zero ray directions and invalid options are rejected with `InvalidArgumentError` (`std::invalid_argument` with a stable code) before any state changes.
- **Oversized objects**: a box covering more than 1024 spatial-hash cells is stored in a separate list, so one large object does not create an unbounded number of cells.
- **Deep trees**: tree subdivision stops at `max_depth` (at most 32), so many objects at one point do not recurse without limit.
- **Untrusted strings as ids**: ids are copied by value and compared with `<` and `==`; the library does not parse or format them.
- **Supply chain**: the library depends only on the C++ standard library. Tooling and CI are pinned as described in [STACK.md](STACK.md): actions pinned by commit SHA, minimal workflow permissions, Dependabot weekly updates, OSV-Scanner over the repository.
- **Leaked secrets**: `gitleaks` runs in the local gates and in CI; `.env` files are git-ignored.
- **Memory and injection bugs**: clang-tidy (bugprone, cert, clang-analyzer and cppcoreguidelines checks) and the compiler with warnings as errors; Semgrep rules forbid `system`, `popen`, unbounded `strcpy` and `sprintf`, and non-literal format strings.

### Not defended

- **Memory use from the caller's data**: there is no limit on the number of objects. Memory grows with the number of inserted objects, so a caller that accepts untrusted object sets must cap them itself.
- **Concurrent use**: objects are not thread safe. Simultaneous calls on one index, including a query and an update, are a data race and are not detected.
- **Algorithmic cost of adversarial layouts**: queries are fast for spread-out objects. Many objects packed into one cell or one node make queries scan them, and no worst-case bound is guaranteed.
- **Exception safety of the caller's ids**: the library does not wrap user id types; a throwing copy or comparison in an id type propagates to the caller.

## Publishing

Releases are git tags; publishing to a vcpkg registry or ConanCenter needs a maintainer account and a reviewed port, which are never stored in the repository.

To report a vulnerability, see [SECURITY.md](../SECURITY.md).
