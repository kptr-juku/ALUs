/** @file CUDA triangulation constrained to cells of a regular control-point grid. */
#pragma once

#include <cstddef>

#include <driver_types.h>

#include "delaunay_triangle2D.h"

namespace alus::delaunay {

/** Two output slots per cell; unused slots are written with invalid coordinates. */
inline size_t ConstrainedTriangleCapacity(int columns, int rows) {
    return columns < 2 || rows < 2 ? 0 : size_t{2} * static_cast<size_t>(columns - 1) * (rows - 1);
}

cudaError_t LaunchConstrainedDelaunay(const double* reference_azimuth, const double* reference_range,
                                     double range_scale, int columns, int rows, double invalid,
                                     DelaunayTriangle2D* triangles, cudaStream_t stream);

}  // namespace alus::delaunay
