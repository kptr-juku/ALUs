/** @file Cell-constrained Delaunay mesh, adapted from the f32b201b experiment. */
#include "constrained_delaunay.h"

#include <limits>

#include "cuda_util.h"

namespace alus::delaunay {
namespace {

struct Point {
    double x, y;
    int index;
};

__device__ double Orient(const Point& a, const Point& b, const Point& c) {
    return (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
}

__device__ double InCircle(const Point& a, const Point& b, const Point& c, const Point& d) {
    const double ax = a.x - d.x, ay = a.y - d.y;
    const double bx = b.x - d.x, by = b.y - d.y;
    const double cx = c.x - d.x, cy = c.y - d.y;
    return (ax * ax + ay * ay) * (bx * cy - by * cx) +
           (bx * bx + by * by) * (cx * ay - cy * ax) +
           (cx * cx + cy * cy) * (ax * by - ay * bx);
}

__device__ DelaunayTriangle2D MakeTriangle(const Point& a, const Point& b, const Point& c,
                                           const DelaunayTriangle2D& missing) {
    const double orientation = Orient(a, b, c);
    if (!isfinite(orientation) || orientation == 0) {
        return missing;
    }
    const auto& second = orientation > 0 ? b : c;
    const auto& third = orientation > 0 ? c : b;
    return {a.x, a.y, second.x, second.y, third.x, third.y, a.index, second.index, third.index};
}

__global__ void BuildConstrainedMesh(const double* azimuth, const double* range, double scale,
                                     int columns, int rows, double invalid, DelaunayTriangle2D* triangles) {
    const int cell = blockIdx.x * blockDim.x + threadIdx.x;
    if (cell >= (columns - 1) * (rows - 1)) {
        return;
    }
    const int start = (cell / (columns - 1)) * columns + cell % (columns - 1);
    const int corners[]{start, start + 1, start + columns + 1, start + columns};
    Point points[4];
    int valid_count = 0;
    for (const int corner : corners) {
        const double x = azimuth[corner], y = range[corner];
        if (x != invalid && y != invalid && isfinite(x) && isfinite(y)) {
            points[valid_count++] = {x, y * scale, corner};
        }
    }
    const DelaunayTriangle2D missing{invalid, invalid, invalid, invalid, invalid, invalid, -1, -1, -1};
    DelaunayTriangle2D first = missing, second = missing;
    if (valid_count == 3) {
        first = MakeTriangle(points[0], points[1], points[2], missing);
    } else if (valid_count == 4) {
        const double winding = Orient(points[0], points[1], points[2]);
        const double next = Orient(points[1], points[2], points[3]);
        const double third = Orient(points[2], points[3], points[0]);
        const double fourth = Orient(points[3], points[0], points[1]);
        const bool convex = (winding > 0 && next > 0 && third > 0 && fourth > 0) ||
                            (winding < 0 && next < 0 && third < 0 && fourth < 0);
        if (convex) {
            const double circle = InCircle(points[0], points[1], points[2], points[3]);
            if ((winding > 0 && circle > 0) || (winding < 0 && circle < 0)) {
                first = MakeTriangle(points[0], points[1], points[3], missing);
                second = MakeTriangle(points[1], points[2], points[3], missing);
            } else {
                first = MakeTriangle(points[0], points[1], points[2], missing);
                second = MakeTriangle(points[0], points[2], points[3], missing);
            }
        }
    }
    triangles[2 * cell] = first;
    triangles[2 * cell + 1] = second;
}

}  // namespace

cudaError_t LaunchConstrainedDelaunay(const double* reference_azimuth, const double* reference_range,
                                     double range_scale, int columns, int rows, double invalid,
                                     DelaunayTriangle2D* triangles, cudaStream_t stream) {
    const size_t capacity = ConstrainedTriangleCapacity(columns, rows);
    if (capacity == 0 || capacity > std::numeric_limits<int>::max() ||
        static_cast<size_t>(columns) * rows > std::numeric_limits<int>::max()) {
        return cudaErrorInvalidValue;
    }
    constexpr int BLOCK_SIZE = 256;
    const auto blocks = cuda::GetGridDim(BLOCK_SIZE, static_cast<int>(capacity / 2));
    BuildConstrainedMesh<<<blocks, BLOCK_SIZE, 0, stream>>>(
        reference_azimuth, reference_range, range_scale, columns, rows, invalid, triangles);
    return cudaGetLastError();
}

}  // namespace alus::delaunay
