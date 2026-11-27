/** @file Host-side validation of backgeocoding tile geometry. */
#pragma once

#include <algorithm>
#include <charconv>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string_view>
#include <system_error>

#include "shapes.h"

namespace alus::backgeocoding {

struct BackgeocodingSchedule {
    bool full_burst;
    int workers;
};

/** Parse opt-in benchmark overrides without changing the default processing schedule. */
inline BackgeocodingSchedule ParseBackgeocodingSchedule(std::string_view tiling, std::string_view workers) {
    if (!tiling.empty() && tiling != "range" && tiling != "burst") {
        throw std::invalid_argument("ALUS_BACKGEOCODING_TILING must be range or burst");
    }
    const bool full_burst = tiling == "burst";
    const int max_workers = full_burst ? 2 : 9;
    int worker_count = full_burst ? 1 : max_workers;
    if (!workers.empty()) {
        const auto* end = workers.data() + workers.size();
        const auto parsed = std::from_chars(workers.data(), end, worker_count);
        if (parsed.ec != std::errc{} || parsed.ptr != end || worker_count < 1 || worker_count > max_workers) {
            throw std::invalid_argument("ALUS_BACKGEOCODING_WORKERS must be 1-2 for burst or 1-9 for range");
        }
    }
    return {full_burst, worker_count};
}

/** Return a positive tile width, clipped to one burst's range extent. */
inline int BackgeocodingTileWidth(int samples_per_burst, int lines_per_burst, bool full_burst) {
    constexpr int RECOMMENDED_TILE_AREA = 4000000;
    if (samples_per_burst <= 0 || lines_per_burst <= 0) {
        throw std::invalid_argument("Invalid burst dimensions for backgeocoding");
    }
    return full_burst ? samples_per_burst
                      : std::clamp(RECOMMENDED_TILE_AREA / lines_per_burst, 1, samples_per_burst);
}

/** Convert clipped inclusive bounds to a rectangle; disjoint bounds mean no coverage. */
inline Rectangle RectangleFromInclusiveBounds(int x_min, int x_max, int y_min, int y_max) {
    if (x_min > x_max || y_min > y_max) {
        return {0, 0, 0, 0};
    }
    const auto width = static_cast<int64_t>(x_max) - x_min + 1;
    const auto height = static_cast<int64_t>(y_max) - y_min + 1;
    if (width > std::numeric_limits<int>::max() || height > std::numeric_limits<int>::max()) {
        throw std::overflow_error("Backgeocoding rectangle dimensions exceed int range");
    }
    return {x_min, y_min, static_cast<int>(width), static_cast<int>(height)};
}

/** Validate signed dimensions before converting and multiplying allocation sizes. */
inline size_t CheckedPixelCount(const Rectangle& rectangle) {
    if (rectangle.width < 0 || rectangle.height < 0) {
        throw std::invalid_argument("Negative backgeocoding rectangle dimensions");
    }
    if (rectangle.width == 0 || rectangle.height == 0) {
        return 0;
    }
    const auto width = static_cast<size_t>(rectangle.width);
    const auto height = static_cast<size_t>(rectangle.height);
    // Backgeocoding allocates double arrays as well as int16/float arrays per pixel.
    if (width > std::numeric_limits<size_t>::max() / sizeof(double) / height) {
        throw std::overflow_error("Backgeocoding tile allocation size overflow");
    }
    return width * height;
}

}  // namespace alus::backgeocoding
