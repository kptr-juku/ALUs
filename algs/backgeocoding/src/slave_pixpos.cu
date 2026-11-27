/**
 * This program is free software; you can redistribute it and/or modify it
 * under the terms of the GNU General Public License as published by the Free
 * Software Foundation; either version 3 of the License, or (at your option)
 * any later version.
 * This program is distributed in the hope that it will be useful, but WITHOUT
 * ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
 * FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for
 * more details.
 *
 * You should have received a copy of the GNU General Public License along
 * with this program; if not, see http://www.gnu.org/licenses/
 */
#include "slave_pixpos_computation.h"
#include "alus_log.h"

#include "backgeocoding_constants.h"
#include "backgeocoding_utils.cuh"
#include "copdem_cog_30m_calc.cuh"
#include "cuda_util.h"
#include "dem_calc.cuh"
#include "position_data.h"
#include "snap-dem/dem/dataio/earth_gravitational_model96.cuh"
#include "snap-engine-utilities/engine-utilities/eo/geo_utils.cuh"

/**
 * The contents of this file refer to BackGeocodingOp.computeSlavePixPos in SNAP's java code.
 * They are from s1tbx module.
 */

namespace alus {
namespace backgeocoding {

// exclusively supports SRTM3 digital elevation map and none other
template <bool CONTIGUOUS_COLUMNS, bool PARTIAL = false>
__global__ void SlavePixPos(SlavePixPosData calc_data, PositionGridRegion region = {}) {
    const int x = threadIdx.x + (blockDim.x * blockIdx.x);
    const int y = threadIdx.y + (blockDim.y * blockIdx.y);
    const int idx = CONTIGUOUS_COLUMNS ? y : x;
    const int idy = CONTIGUOUS_COLUMNS ? x : y;
    const size_t my_index = calc_data.num_pixels * idx + idy;
    double geo_pos_lat{};
    double geo_pos_lon{};
    double alt{calc_data.dem_property->no_data_value};
    bool valid_coord{false};
    s1tbx::PositionData pos_data;

    pos_data.azimuth_index = 0;
    pos_data.range_index = 0;

    if (idx >= calc_data.num_lines || idy >= calc_data.num_pixels) {
        return;
    }
    if constexpr (PARTIAL) {
        const int col = calc_data.lon_min_idx + idy;
        const int row = calc_data.lat_max_idx + idx;
        for (const auto& r : region.shared) {
            if (col >= r.x && col < r.x + r.width && row >= r.y && row < r.y + r.height) return;
        }
    }

    geo_pos_lat = (calc_data.dem_property->grid_total_height_pixels - (calc_data.lat_max_idx + idx)) *
                      calc_data.dem_property->tile_pixel_size_deg_y - calc_data.dem_property->grid_max_lat;

    if (calc_data.dem_type == dem::Type::COPDEM_COG30m) {
        const auto* prop = calc_data.dem_property;
        geo_pos_lon = (calc_data.lon_min_idx + idy) * prop->tile_pixel_size_deg_x - calc_data.dem_property->grid_max_lon;
        alt = dem::CopDemCog30mGetElevation(geo_pos_lat, geo_pos_lon, &calc_data.tiles, calc_data.dem_property);
        valid_coord = true;
    } else if (calc_data.dem_type == dem::Type::SRTM3) {
        geo_pos_lon = (calc_data.lon_min_idx + idy) * calc_data.dem_property->tile_pixel_size_deg_x -
                      calc_data.dem_property->grid_max_lon;
        alt = snapengine::dem::GetElevation(geo_pos_lat, geo_pos_lon, &calc_data.tiles, calc_data.dem_property);
        valid_coord = true;
    }

    if (calc_data.device_lats != nullptr) {
        calc_data.device_lats[my_index] = geo_pos_lat;
        calc_data.device_lons[my_index] = geo_pos_lon;
    }

    double reference_azimuth = INVALID_INDEX;
    double reference_range = INVALID_INDEX;
    double secondary_azimuth = INVALID_INDEX;
    double secondary_range = INVALID_INDEX;
    if (alt == calc_data.dem_no_data_value && !calc_data.mask_out_area_without_elevation && valid_coord) {
        alt = snapengine::earthgravitationalmodel96computation::GetEGM96(geo_pos_lat, geo_pos_lon, calc_data.max_lats,
                                                                         calc_data.max_lons, calc_data.egm);
    }

    if (alt != calc_data.dem_no_data_value && valid_coord) {
        snapengine::geoutils::Geo2xyzWgs84Impl(geo_pos_lat, geo_pos_lon, alt, pos_data.earth_point);

        // Sample a deterministic 1/1024 of points only during diagnostics; clock cycles are not wall time.
        const bool sample = calc_data.solve_counters && (my_index % 1024 == 0);
        int iterations = 0;
        auto start = sample ? clock64() : 0;
        const bool reference_ok = GetPosition(calc_data.device_master_subswath, calc_data.device_master_utils, calc_data.m_burst_index,
                        &pos_data, calc_data.device_master_orbit_state_vectors, calc_data.nr_of_master_vectors,
                        calc_data.master_dt, idx, idy, calc_data.reference_cache, sample ? &iterations : nullptr);
        if (sample) {
            const auto cycles = clock64() - start;
            atomicAdd(calc_data.solve_counters, 1ULL);
            atomicAdd(calc_data.solve_counters + 1, static_cast<unsigned long long>(iterations));
            atomicAdd(calc_data.solve_counters + 2, cycles);
        }
        if (reference_ok && isfinite(pos_data.azimuth_index) && isfinite(pos_data.range_index)) {
            const double candidate_azimuth = pos_data.azimuth_index;
            const double candidate_range = pos_data.range_index;

            iterations = 0;
            start = sample ? clock64() : 0;
            const bool secondary_ok = GetPosition(calc_data.device_slave_subswath, calc_data.device_slave_utils, calc_data.s_burst_index,
                            &pos_data, calc_data.device_slave_orbit_state_vectors, calc_data.nr_of_slave_vectors,
                            calc_data.slave_dt, idx, idy, calc_data.secondary_cache, sample ? &iterations : nullptr);
            if (sample) {
                const auto cycles = clock64() - start;
                atomicAdd(calc_data.solve_counters + 3, 1ULL);
                atomicAdd(calc_data.solve_counters + 4, static_cast<unsigned long long>(iterations));
                atomicAdd(calc_data.solve_counters + 5, cycles);
            }
            if (secondary_ok && isfinite(pos_data.azimuth_index) && isfinite(pos_data.range_index)) {
                reference_azimuth = candidate_azimuth;
                reference_range = candidate_range;
                secondary_azimuth = pos_data.azimuth_index;
                secondary_range = pos_data.range_index;

                // Only presence matters. Elect one active lane to publish it.
                const auto lane = (threadIdx.x + blockDim.x * threadIdx.y) % warpSize;
                if (lane == static_cast<unsigned int>(__ffs(__activemask()) - 1)) {
                    atomicExch(calc_data.device_has_valid_position, 1U);
                }
            }
        }
    }
    // Invalid reference coordinates exclude the point from triangulation, even if only the secondary solve failed.
    calc_data.device_master_az[my_index] = reference_azimuth;
    calc_data.device_master_rg[my_index] = reference_range;
    calc_data.device_slave_az[my_index] = secondary_azimuth;
    calc_data.device_slave_rg[my_index] = secondary_range;
}

cudaError_t LaunchUnsharedPositions(SlavePixPosData data, PositionGridRegion region, cudaStream_t stream) {
    const dim3 block(16, 16);
    const dim3 grid(cuda::GetGridDim(block.x, data.num_lines), cuda::GetGridDim(block.y, data.num_pixels));
    SlavePixPos<false, true><<<grid, block, 0, stream>>>(data, region);
    return cudaGetLastError();
}

__global__ void GatherPositionGrid(SlavePixPosData data, Rectangle source, const double* planes, Rectangle overlap) {
    const int x = blockIdx.x * blockDim.x + threadIdx.x;
    const int y = blockIdx.y * blockDim.y + threadIdx.y;
    if (x >= overlap.width || y >= overlap.height) return;
    const int col = x + overlap.x;
    const int row = y + overlap.y;
    const size_t from = static_cast<size_t>(row - source.y) * source.width + col - source.x;
    const size_t to = static_cast<size_t>(row - data.lat_max_idx) * data.num_pixels + col - data.lon_min_idx;
    const size_t n = static_cast<size_t>(source.width) * source.height;
    const double azimuth = planes[from];
    data.device_master_az[to] = azimuth;
    data.device_master_rg[to] = planes[n + from];
    data.device_slave_az[to] = planes[2 * n + from];
    data.device_slave_rg[to] = planes[3 * n + from];
    if (__any_sync(__activemask(), azimuth != INVALID_INDEX) &&
        threadIdx.x == static_cast<unsigned>(__ffs(__activemask()) - 1)) {
        atomicExch(data.device_has_valid_position, 1U);
    }
}

cudaError_t GatherSharedPositions(SlavePixPosData data, Rectangle source, const double* planes,
                                  Rectangle overlap, cudaStream_t stream) {
    const dim3 block(32, 8);
    const dim3 grid(cuda::GetGridDim(block.x, overlap.width), cuda::GetGridDim(block.y, overlap.height));
    GatherPositionGrid<<<grid, block, 0, stream>>>(data, source, planes, overlap);
    return cudaGetLastError();
}

/** Precompute the shared times visited in the first bisection levels, using the original orbit interpolator. */
__global__ void OrbitCacheKernel(snapengine::OrbitStateVectorComputation* orbit, int count, double dt,
                                 snapengine::OrbitStateVectorComputation* output) {
    const int index = blockIdx.x * blockDim.x + threadIdx.x;
    if (index >= (count - 1) * snapengine::ORBIT_CACHE_NODES) return;
    const int bracket = index / snapengine::ORBIT_CACHE_NODES;
    const int path = 1 + index % snapengine::ORBIT_CACHE_NODES;
    double lo = orbit[bracket].timeMjd_, hi = orbit[bracket + 1].timeMjd_;
    for (int bit = 30 - __clz(path); bit >= 0; --bit) {
        const double mid = (lo + hi) / 2.0;
        if (path & (1 << bit)) lo = mid;
        else hi = mid;
    }
    const double time = (lo + hi) / 2.0;
    const auto pv = s1tbx::orbitstatevectors::GetPositionVelocity(time, orbit, count, dt);
    output[index] = {time, pv.position.x, pv.position.y, pv.position.z, pv.velocity.x, pv.velocity.y, pv.velocity.z};
}

cudaError_t BuildOrbitCache(snapengine::OrbitStateVectorComputation* orbit, int count, double dt,
                            snapengine::OrbitStateVectorComputation* output) {
    const int nodes = (count - 1) * snapengine::ORBIT_CACHE_NODES;
    OrbitCacheKernel<<<(nodes + 255) / 256, 256>>>(orbit, count, dt, output);
    return cudaGetLastError();
}

__global__ void FillXAndY(double* device_x_points, double* device_y_points, size_t points_size,
                          double placeholder_value) {
    const size_t idx = threadIdx.x + (blockDim.x * blockIdx.x);

    if (idx >= points_size) {
        return;
    }
    device_x_points[idx] = placeholder_value;
    device_y_points[idx] = placeholder_value;
}

cudaError_t LaunchSlavePixPos(SlavePixPosData calc_data, cudaStream_t stream, bool contiguous_columns) {
    // CC7.5 does not launch with 24x24
    // TODO use smarted launcher configuration, ie occupancy calculator
    if (contiguous_columns) {
        const dim3 block_size(32, 8);
        const dim3 grid_size(cuda::GetGridDim(block_size.x, calc_data.num_pixels),
                             cuda::GetGridDim(block_size.y, calc_data.num_lines));
        SlavePixPos<true><<<grid_size, block_size, 0, stream>>>(calc_data);
    } else {
        const dim3 block_size(16, 16);
        const dim3 grid_size(cuda::GetGridDim(block_size.x, calc_data.num_lines),
                             cuda::GetGridDim(block_size.y, calc_data.num_pixels));
        SlavePixPos<false><<<grid_size, block_size, 0, stream>>>(calc_data);
    }
    return cudaGetLastError();
}

void LogPositioningLaunchLimits(int device, bool contiguous_columns) {
    constexpr int THREADS_PER_BLOCK = 256;
    const auto kernel = contiguous_columns ? SlavePixPos<true> : SlavePixPos<false>;
    cudaFuncAttributes function{};
    cudaDeviceProp properties{};
    int resident_blocks = 0;
    CHECK_CUDA_ERR(cudaFuncGetAttributes(&function, kernel));
    CHECK_CUDA_ERR(cudaGetDeviceProperties(&properties, device));
    CHECK_CUDA_ERR(cudaOccupancyMaxActiveBlocksPerMultiprocessor(&resident_blocks, kernel, THREADS_PER_BLOCK, 0));
    const double occupancy_limit =
        100.0 * resident_blocks * THREADS_PER_BLOCK / properties.maxThreadsPerMultiProcessor;
    LOGI << "Positioning launch limits: " << properties.multiProcessorCount << " SMs, " << function.numRegs
         << " registers/thread, " << function.localSizeBytes << " local bytes/thread, " << resident_blocks
         << " resident blocks/SM, " << occupancy_limit << "% theoretical thread occupancy";
}

cudaError_t LaunchFillXAndY(double* device_x_points, double* device_y_points, size_t points_size,
                            double placeholder_value, cudaStream_t stream) {
    dim3 block_size(1024);
    dim3 grid_size(cuda::GetGridDim(block_size.x, points_size));

    FillXAndY<<<grid_size, block_size, 0, stream>>>(device_x_points, device_y_points, points_size, placeholder_value);
    return cudaGetLastError();
}

}  // namespace backgeocoding
}  // namespace alus
