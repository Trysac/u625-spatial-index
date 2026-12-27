#include "trysac/spatial_index/geometry.hpp"

#include <string>
#include <string_view>
#include <utility>

namespace trysac::spatial_index {

InvalidArgumentError::InvalidArgumentError(std::string code, std::string_view message)
    : std::invalid_argument(std::string(message)), code_(std::move(code)) {}

const std::string& InvalidArgumentError::code() const noexcept { return code_; }

namespace detail {

void throw_invalid(std::string_view code, std::string_view message) {
  throw InvalidArgumentError(std::string(code), message);
}

}  // namespace detail

}  // namespace trysac::spatial_index
