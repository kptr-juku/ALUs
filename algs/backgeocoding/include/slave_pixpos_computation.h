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
#pragma once

#include <cuda_runtime.h>

#include "dem_property.h"
#include "dem_type.h"
#include "general_constants.h"
#include "orbit_state_vector_computation.h"
#include "pointer_holders.h"
#include "position_data.h"
#include "shapes.h"
#include "s1tbx-commons/sentinel1_utils_computation.h"
#include "s1tbx-commons/subswath_info_computation.h"

namespace alus::backgeocoding {

struct SlavePixPosData {
    const snapengine::OrbitStateVectorComputation* reference_cache = nullptr;
    const snapengine::OrbitStateVectorComputation* secondary_cache = nullptr;
    unsigned long long* solve_counters = nullptr;
    int num_lines;
    int num_pixels;

    int m_burst_index;
    int s_burst_index;

    int lat_max_idx;
    int lat_min_idx;
    int lon_min_idx;
    int lon_max_idx;

    PointerArray tiles;
    const dem::Property* dem_property;
    dem::Type dem_type;

    // earth gravitational model
    const float* egm;

    int max_lats;
    int max_lons;
    double dem_no_data_value;
    bool mask_out_area_without_elevation;

    unsigned int* device_has_valid_position;
    double *device_master_az, *device_master_rg;
    double *device_slave_az, *device_slave_rg;
    double *device_lats, *device_lons;

    s1tbx::DeviceSubswathInfo* device_master_subswath;
    s1tbx::DeviceSubswathInfo* device_slave_subswath;

    s1tbx::DeviceSentinel1Utils* device_master_utils;
    s1tbx::DeviceSentinel1Utils* device_slave_utils;

    snapengine::OrbitStateVectorComputation* device_master_orbit_state_vectors;
    snapengine::OrbitStateVectorComputation* device_slave_orbit_state_vectors;
    int nr_of_master_vectors, nr_of_slave_vectors;

    double master_dt, slave_dt;
};
/** Rectangles use absolute integer DEM column/row coordinates; dimensions are sample counts. */
struct PositionGridRegion {
    Rectangle shared[2]{};
};
cudaError_t LaunchUnsharedPositions(SlavePixPosData data, PositionGridRegion region, cudaStream_t stream);
cudaError_t GatherSharedPositions(SlavePixPosData data, Rectangle source, const double* planes,
                                  Rectangle overlap, cudaStream_t stream);
cudaError_t BuildOrbitCache(snapengine::OrbitStateVectorComputation* orbit, int count, double dt,
                            snapengine::OrbitStateVectorComputation* output);

cudaError_t LaunchSlavePixPos(SlavePixPosData calc_data, cudaStream_t stream = nullptr,
                             bool contiguous_columns = false);
/** Report launch-resource limits, not measured utilization. */
void LogPositioningLaunchLimits(int device, bool contiguous_columns);
cudaError_t LaunchFillXAndY(double* device_x_points, double* device_y_points, size_t points_size,
                            double placeholder_value, cudaStream_t stream = nullptr);

}  // namespace alus::backgeocoding
