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

#include "backgeocoding.h"

#include <cuda_runtime.h>
#include <array>
#include <cmath>
#include <memory>
#include <optional>
#include <string_view>

#include <boost/numeric/conversion/cast.hpp>

#if __has_include(<nvtx3/nvToolsExt.h>)
#include <nvtx3/nvToolsExt.h>
#endif

#include "backgeocoding_constants.h"
#include "alus_log.h"
#include "backgeocoding_geometry.h"
#include "bilinear_computation.h"
#include "burst_offset_computation.h"
#include "constrained_delaunay.h"
#include "cuda_copies.h"
#include "cuda_scratch_buffer.h"
#include "cuda_util.h"
#include "delaunay_triangulator.h"
#include "deramp_demod_computation.h"
#include "elevation_mask_computation.h"
#include "extended_amount_computation.h"
#include "interpolation_constants.h"
#include "slave_pixpos_computation.h"
#include "snap-dem/dem/dataio/earth_gravitational_model96_computation.h"
#include "snap-engine-utilities/engine-utilities/eo/constants.h"
#include "triangular_interpolation_computation.h"

namespace alus::backgeocoding {
namespace {

/** Annotate only the CPU geometry work, excluding transfers and kernel waits. */
class TriangulationProfileRange {
public:
    explicit TriangulationProfileRange([[maybe_unused]] bool enabled) {
#if __has_include(<nvtx3/nvToolsExt.h>)
        enabled_ = enabled;
        if (enabled_) {
            nvtxRangePushA("Backgeocoding / CPU Delaunay");
        }
#endif
    }
    ~TriangulationProfileRange() {
#if __has_include(<nvtx3/nvToolsExt.h>)
        if (enabled_) {
            nvtxRangePop();
        }
#endif
    }

private:
#if __has_include(<nvtx3/nvToolsExt.h>)
    bool enabled_ = false;
#endif
};

}  // namespace

/** Shared copies may outlive the worker stream. Last ownership is released only after its readers synchronize. */
struct Backgeocoding::SharedPositionTile {
    Rectangle grid;
    double* planes = nullptr;
    cudaEvent_t ready = nullptr;

    SharedPositionTile(Rectangle bounds, cudaMemPool_t pool, cudaStream_t stream) : grid(bounds) {
        CHECK_CUDA_ERR(cudaEventCreateWithFlags(&ready, cudaEventDisableTiming));
        try {
            CHECK_CUDA_ERR(cudaMallocFromPoolAsync(reinterpret_cast<void**>(&planes),
                                                   4 * sizeof(double) * grid.width * grid.height, pool, stream));
        } catch (...) {
            cudaEventDestroy(ready);
            throw;
        }
    }
    ~SharedPositionTile() {
        REPORT_WHEN_CUDA_ERR(cudaFreeAsync(planes, nullptr));
        REPORT_WHEN_CUDA_ERR(cudaEventDestroy(ready));
    }
};

Backgeocoding::~Backgeocoding() {
    if (d_master_orbit_vectors_.array != nullptr) {
        cudaFree(d_master_orbit_vectors_.array);
        d_master_orbit_vectors_ = {};
    }

    if (d_slave_orbit_vectors_.array != nullptr) {
        cudaFree(d_slave_orbit_vectors_.array);
        d_slave_orbit_vectors_ = {};
    }
}

void Backgeocoding::PrepareToCompute(std::shared_ptr<snapengine::Product> master_product,
                                     std::shared_ptr<snapengine::Product> slave_product) {
    slave_utils_ = std::make_unique<s1tbx::Sentinel1Utils>(std::move(slave_product));
    master_utils_ = std::make_unique<s1tbx::Sentinel1Utils>(std::move(master_product));
    PrepareToComputeBody();
}

void Backgeocoding::PrepareToCompute(std::string_view master_metadata_file, std::string_view slave_metadata_file) {
    slave_utils_ = std::make_unique<s1tbx::Sentinel1Utils>(slave_metadata_file);
    master_utils_ = std::make_unique<s1tbx::Sentinel1Utils>(master_metadata_file);
    PrepareToComputeBody();
}

void Backgeocoding::PrepareToComputeBody() {
    slave_utils_->ComputeDopplerRate();
    slave_utils_->ComputeReferenceTime();
    slave_utils_->subswath_.at(0)->HostToDevice();
    slave_utils_->HostToDevice();

    master_utils_->ComputeDopplerRate();
    master_utils_->ComputeReferenceTime();
    master_utils_->subswath_.at(0)->HostToDevice();
    master_utils_->HostToDevice();

    const std::vector<snapengine::OrbitStateVectorComputation>& master_orbit_vectors_computation =
        this->master_utils_->GetOrbitStateVectors()->orbit_state_vectors_computation_;
    const size_t master_orbit_vectors_size =
        sizeof(snapengine::OrbitStateVectorComputation) * master_orbit_vectors_computation.size();
    CHECK_CUDA_ERR(cudaMalloc(&d_master_orbit_vectors_.array, master_orbit_vectors_size));
    CHECK_CUDA_ERR(cudaMemcpy(d_master_orbit_vectors_.array, master_orbit_vectors_computation.data(),
                              master_orbit_vectors_size, cudaMemcpyHostToDevice));
    d_master_orbit_vectors_.size = master_orbit_vectors_computation.size();

    const std::vector<snapengine::OrbitStateVectorComputation>& slave_orbit_vectors_computation =
        this->slave_utils_->GetOrbitStateVectors()->orbit_state_vectors_computation_;
    const size_t slave_orbit_vectors_size =
        sizeof(snapengine::OrbitStateVectorComputation) * slave_orbit_vectors_computation.size();
    CHECK_CUDA_ERR(cudaMalloc(&d_slave_orbit_vectors_.array, slave_orbit_vectors_size));
    CHECK_CUDA_ERR(cudaMemcpy(d_slave_orbit_vectors_.array, slave_orbit_vectors_computation.data(),
                              slave_orbit_vectors_size, cudaMemcpyHostToDevice));
    d_slave_orbit_vectors_.size = slave_orbit_vectors_computation.size();

    const auto enabled = [](const char* key) {
        const char* option = std::getenv(key);
        return option && std::string_view(option) == "1";
    };
    measure_solver_ = enabled("ALUS_COH_SOLVER_STATS");
    if (enabled("ALUS_COH_ORBIT_CACHE")) {
        auto prepare = [](auto& vectors, double dt, auto& cache) {
            if (vectors.size < 2) return;
            cache.Resize((vectors.size - 1) * snapengine::ORBIT_CACHE_NODES);
            CHECK_CUDA_ERR(BuildOrbitCache(vectors.array, vectors.size, dt, cache.Get()));
        };
        prepare(d_master_orbit_vectors_, master_utils_->GetOrbitStateVectors()->GetDt(), reference_cache_);
        prepare(d_slave_orbit_vectors_, slave_utils_->GetOrbitStateVectors()->GetDt(), secondary_cache_);
        CHECK_CUDA_ERR(cudaStreamSynchronize(nullptr));
    }
    slave_burst_offset_ = ComputeBurstOffset();
}

Rectangle Backgeocoding::PositionCompute(int m_burst_index, int s_burst_index, Rectangle master_area,
                                         double* device_x_points, double* device_y_points, cudaStream_t stream,
                                         cudaMemPool_t pool) {
    CoordMinMax coord_min_max;

    if (s_burst_index < 0 || s_burst_index >= slave_utils_->subswath_.at(0)->num_of_bursts_) {
        return {0, 0, 0, 0};
    }

    AzimuthAndRangeBounds az_rg_bounds =
        ComputeExtendedAmount(master_area.x, master_area.y, master_area.width, master_area.height, stream, pool);

    bool result = ComputeSlavePixPos(m_burst_index, s_burst_index, master_area, az_rg_bounds, &coord_min_max,
                                      device_x_points, device_y_points, stream, pool);
    if (!result) {
        return {0, 0, 0, 0};
    }
    const int margin = snapengine::BILINEAR_INTERPOLATION_KERNEL_SIZE;

    const int first_line_index = s_burst_index * slave_utils_->subswath_.at(0)->lines_per_burst_;
    const int last_line_index = first_line_index + slave_utils_->subswath_.at(0)->lines_per_burst_ - 1;
    const int first_pixel_index = 0;
    const int last_pixel_index = slave_utils_->subswath_.at(0)->samples_per_burst_ - 1;

    coord_min_max.x_min = static_cast<int>(std::max<int64_t>(static_cast<int64_t>(coord_min_max.x_min) - margin,
                                                          first_pixel_index));
    coord_min_max.x_max = static_cast<int>(std::min<int64_t>(static_cast<int64_t>(coord_min_max.x_max) + margin,
                                                          last_pixel_index));
    coord_min_max.y_min = static_cast<int>(std::max<int64_t>(static_cast<int64_t>(coord_min_max.y_min) - margin,
                                                          first_line_index));
    coord_min_max.y_max = static_cast<int>(std::min<int64_t>(static_cast<int64_t>(coord_min_max.y_max) + margin,
                                                          last_line_index));

    return RectangleFromInclusiveBounds(coord_min_max.x_min, coord_min_max.x_max, coord_min_max.y_min,
                                        coord_min_max.y_max);
}

void Backgeocoding::CoreCompute(const CoreComputeParams& params) const {
    CHECK_CUDA_ERR(LaunchDerampDemod(params.slave_rectangle, params.device_slave_i, params.device_slave_q,
                                     params.device_demod_phase, params.device_demod_i, params.device_demod_q,
                                     slave_utils_->subswath_.at(0)->device_subswath_info_, params.s_burst_index,
                                     params.stream));

    BilinearParams bilinear_params;

    bilinear_params.point_width = params.target_area.width;
    bilinear_params.point_height = params.target_area.height;
    bilinear_params.demod_width = params.slave_rectangle.width;
    bilinear_params.demod_height = params.slave_rectangle.height;
    bilinear_params.start_x = params.target_area.x;
    bilinear_params.start_y = params.target_area.y;
    bilinear_params.rectangle_x = params.slave_rectangle.x;
    bilinear_params.rectangle_y = params.slave_rectangle.y;
    bilinear_params.disable_reramp = disable_reramp_;
    bilinear_params.subswath_start = slave_utils_->subswath_.at(0)->lines_per_burst_ * params.s_burst_index;
    bilinear_params.subswath_end = slave_utils_->subswath_.at(0)->lines_per_burst_ * (params.s_burst_index + 1);
    bilinear_params.no_data_value = 0.0;  // placeholder

    CHECK_CUDA_ERR(LaunchBilinearInterpolation(params.device_x_points, params.device_y_points,
                                               params.device_demod_phase, params.device_demod_i, params.device_demod_q,
                                               bilinear_params, params.device_i_results, params.device_q_results,
                                               params.stream));
}

bool Backgeocoding::ComputeSlavePixPos(int m_burst_index, int s_burst_index, Rectangle master_area,
                                       AzimuthAndRangeBounds az_rg_bounds, CoordMinMax* coord_min_max,
                                       double* device_x_points, double* device_y_points, cudaStream_t stream,
                                       cudaMemPool_t pool) {
    bool result = true;

    CHECK_CUDA_ERR(
        LaunchFillXAndY(device_x_points, device_y_points, master_area.width * master_area.height, INVALID_INDEX, stream));

    SlavePixPosData calc_data;
    calc_data.m_burst_index = m_burst_index;
    calc_data.s_burst_index = s_burst_index;
    int xmin = master_area.x - boost::numeric_cast<int>(az_rg_bounds.range_max);
    int ymin = master_area.y - boost::numeric_cast<int>(az_rg_bounds.azimuth_max);
    int ymax = master_area.y + master_area.height + boost::numeric_cast<int>(abs(az_rg_bounds.azimuth_min));
    int xmax = master_area.x + master_area.width + boost::numeric_cast<int>(abs(az_rg_bounds.range_min));

    std::vector<double> lat_lon_min_max =
        this->ComputeImageGeoBoundary(master_utils_->subswath_.at(0).get(), m_burst_index, xmin, xmax, ymin, ymax);

    double dem_sampling_lon{};
    double dem_sampling_lat{};
    if (dem_type_ == dem::Type::SRTM3) {
        dem_sampling_lon = dem_properties_.front().tile_pixel_size_deg_x;
        dem_sampling_lat = dem_properties_.front().tile_pixel_size_deg_y;
    } else if (dem_type_ == dem::Type::COPDEM_COG30m) {
        // For this create functionality in DemAssistant or CopDemCog30m to sort tiles by latitude?
        // In order to avoid CopDEM peculiarities, this should be perhaps so that delta does not cross different widths?
        dem_sampling_lon = dem_properties_.front().tile_pixel_size_deg_x;
        dem_sampling_lat = dem_properties_.front().tile_pixel_size_deg_y;
    } else {
        throw std::invalid_argument("Unsupported DEM type for " + std::string(__FUNCTION__) + " supplied");
    }

    double delta = fmax(dem_sampling_lat, dem_sampling_lon);
    double extra_lat = 20 * delta;
    double extra_lon = 20 * delta;

    double lat_min = lat_lon_min_max.at(0) - extra_lat;
    double lat_max = lat_lon_min_max.at(1) + extra_lat;
    double lon_min = lat_lon_min_max.at(2) - extra_lon;
    double lon_max = lat_lon_min_max.at(3) + extra_lon;

    double pixel_degree_res_inverted_x{};
    double pixel_degree_res_inverted_y{};
    double dem_grid_lat_max{};
    double dem_grid_lon_max{};

    if (dem_type_ == dem::Type::SRTM3) {
        dem_grid_lat_max = dem_properties_.front().grid_max_lat;
        dem_grid_lon_max = dem_properties_.front().grid_max_lon;
        pixel_degree_res_inverted_x = dem_properties_.front().tile_pixel_size_deg_inverted_x;
        pixel_degree_res_inverted_y = dem_properties_.front().tile_pixel_size_deg_inverted_y;
    } else if (dem_type_ == dem::Type::COPDEM_COG30m) {
        dem_grid_lat_max = dem_properties_.front().grid_max_lat;
        dem_grid_lon_max = dem_properties_.front().grid_max_lon;
        pixel_degree_res_inverted_x = dem_properties_.front().tile_pixel_size_deg_inverted_x;
        pixel_degree_res_inverted_y = dem_properties_.front().tile_pixel_size_deg_inverted_y;
    } else {
        throw std::invalid_argument("Unsupported DEM type for " + std::string(__FUNCTION__) + " supplied");
    }

    double upper_left_x = (lon_min + dem_grid_lon_max) * pixel_degree_res_inverted_x;
    double upper_left_y = (dem_grid_lat_max - lat_max) * pixel_degree_res_inverted_y;
    double lower_right_x = (lon_max + dem_grid_lon_max) * pixel_degree_res_inverted_x;
    double lower_right_y = (dem_grid_lat_max - lat_min) * pixel_degree_res_inverted_y;

    calc_data.lat_max_idx = boost::numeric_cast<int>(floor(upper_left_y));
    calc_data.lat_min_idx = boost::numeric_cast<int>(ceil(lower_right_y));
    calc_data.lon_min_idx = boost::numeric_cast<int>(floor(upper_left_x));
    calc_data.lon_max_idx = boost::numeric_cast<int>(ceil(lower_right_x));

    calc_data.num_lines = calc_data.lat_min_idx - calc_data.lat_max_idx;
    calc_data.num_pixels = calc_data.lon_max_idx - calc_data.lon_min_idx;
    calc_data.tiles = dem_tiles_;
    calc_data.dem_property = device_dem_properties_;
    calc_data.dem_type = dem_type_;
    calc_data.egm = egm96_device_array_;
    calc_data.max_lats = alus::snapengine::earthgravitationalmodel96computation::MAX_LATS;
    calc_data.max_lons = alus::snapengine::earthgravitationalmodel96computation::MAX_LONS;
    // we may have to rewire this in the future, but no idea to where atm.
    calc_data.dem_no_data_value = dem_properties_.front().no_data_value;
    calc_data.mask_out_area_without_elevation = mask_out_area_without_elevation_;

    unsigned int has_valid_position = 0;
    const size_t az_rg_size = calc_data.num_lines * calc_data.num_pixels;

    calc_data.device_master_subswath = this->master_utils_->subswath_.at(0)->device_subswath_info_;
    calc_data.device_slave_subswath = this->slave_utils_->subswath_.at(0)->device_subswath_info_;

    calc_data.device_master_utils = this->master_utils_->device_sentinel_1_utils_;
    calc_data.device_slave_utils = this->slave_utils_->device_sentinel_1_utils_;

    alus::s1tbx::OrbitStateVectors* master_orbit = this->master_utils_->GetOrbitStateVectors();
    alus::s1tbx::OrbitStateVectors* slave_orbit = this->slave_utils_->GetOrbitStateVectors();

    calc_data.device_master_orbit_state_vectors = d_master_orbit_vectors_.array;
    calc_data.device_slave_orbit_state_vectors = d_slave_orbit_vectors_.array;
    calc_data.nr_of_master_vectors = d_master_orbit_vectors_.size;
    calc_data.nr_of_slave_vectors = d_slave_orbit_vectors_.size;
    calc_data.master_dt = master_orbit->GetDt();
    calc_data.slave_dt = slave_orbit->GetDt();

    std::shared_ptr<SharedPositionTile> tile;
    std::array<std::shared_ptr<SharedPositionTile>, 2> neighbors{};
    const cuda::DrainStreamOnUnwind shared_lifetime_guard(stream);
    std::array<std::optional<cuda::ScratchBuffer<double>>, 4> scratch;
    std::array<double*, 4> planes{};
    const Rectangle grid{calc_data.lon_min_idx, calc_data.lat_max_idx, calc_data.num_pixels, calc_data.num_lines};
    if (shared_position_width_) {
        if (mask_out_area_without_elevation_) throw std::invalid_argument("Position sharing requires --no_mask_cor");
        tile = std::make_shared<SharedPositionTile>(grid, pool, stream);
    }
    for (size_t band = 0; band < planes.size(); ++band) {
        if (tile) {
            planes[band] = tile->planes + band * az_rg_size;
        } else {
            planes[band] = scratch[band].emplace(az_rg_size, stream, pool).Get();
        }
    }
    const bool interpolate_elevation_coordinates =
        mask_out_area_without_elevation_ || !skip_unused_elevation_coordinates_;
    std::optional<cuda::ScratchBuffer<double>> latitudes, longitudes;
    if (interpolate_elevation_coordinates) {
        latitudes.emplace(az_rg_size, stream, pool);
        longitudes.emplace(az_rg_size, stream, pool);
    }
    cuda::ScratchBuffer<unsigned int> valid_position(1, stream, pool);
    calc_data.device_master_az = planes[0];
    calc_data.device_master_rg = planes[1];
    calc_data.device_slave_az = planes[2];
    calc_data.device_slave_rg = planes[3];
    calc_data.device_lats = latitudes ? latitudes->Get() : nullptr;
    calc_data.device_lons = longitudes ? longitudes->Get() : nullptr;
    calc_data.device_has_valid_position = valid_position.Get();

    const cuda::DrainStreamOnUnwind position_copy_guard(stream);
    cuda::CopyOnStream(valid_position.Get(), &has_valid_position, sizeof(has_valid_position),
                       cudaMemcpyHostToDevice, stream);

    calc_data.reference_cache = reference_cache_.Get();
    calc_data.secondary_cache = secondary_cache_.Get();
    cuda::DeviceBuffer<unsigned long long> counters;
    if (measure_solver_) {
        counters.Resize(6);
        CHECK_CUDA_ERR(cudaMemsetAsync(counters.Get(), 0, 6 * sizeof(unsigned long long), stream));
        calc_data.solve_counters = counters.Get();
    }
    if (!tile) {
        CHECK_CUDA_ERR(LaunchSlavePixPos(calc_data, stream, contiguous_position_columns_));
    } else {
        // Hold the registry only while submitting work: independent solves can run before the neighbor event.
        std::lock_guard lock(position_mutex_);
        PositionGridRegion region{};
        const std::array<int, 2> boundaries{master_area.x, master_area.x + master_area.width};
        for (size_t i = 0; i < boundaries.size(); ++i) {
            const int boundary = boundaries[i];
            if (boundary <= 0 || boundary >= GetSamplesPerBurst()) continue;
            const auto it = position_boundaries_.find({m_burst_index, boundary});
            if (it == position_boundaries_.end()) continue;
            neighbors[i] = std::move(it->second);
            position_boundaries_.erase(it);
            const auto other = neighbors[i]->grid;
            const int x = std::max(grid.x, other.x);
            const int y = std::max(grid.y, other.y);
            region.shared[i] = {x, y, std::max(0, std::min(grid.x + grid.width, other.x + other.width) - x),
                                std::max(0, std::min(grid.y + grid.height, other.y + other.height) - y)};
        }
        CHECK_CUDA_ERR(LaunchUnsharedPositions(calc_data, region, stream));
        for (size_t i = 0; i < neighbors.size(); ++i) {
            const auto overlap = region.shared[i];
            if (!overlap.width || !overlap.height) continue;
            CHECK_CUDA_ERR(cudaStreamWaitEvent(stream, neighbors[i]->ready));
            CHECK_CUDA_ERR(GatherSharedPositions(calc_data, neighbors[i]->grid, neighbors[i]->planes, overlap, stream));
        }
        CHECK_CUDA_ERR(cudaEventRecord(tile->ready, stream));
        for (size_t i = 0; i < boundaries.size(); ++i) {
            if (!neighbors[i] && boundaries[i] > 0 && boundaries[i] < GetSamplesPerBurst()) {
                position_boundaries_.emplace(std::make_pair(m_burst_index, boundaries[i]), tile);
            }
        }
    }
    if (measure_solver_) {
        unsigned long long data[6]{};
        cuda::CopyOnStream(data, counters.Get(), sizeof(data), cudaMemcpyDeviceToHost, stream);
        cuda::WaitForCopies(stream);
        LOGI << "Solver samples: " << data[0] << " " << data[1] << " " << data[2] << " "
             << data[3] << " " << data[4] << " " << data[5] << " grid " << m_burst_index << " "
             << calc_data.lon_min_idx << " " << calc_data.lat_max_idx << " " << calc_data.num_pixels << " "
             << calc_data.num_lines;
    }

    cuda::CopyOnStream(&has_valid_position, valid_position.Get(), sizeof(has_valid_position),
                       cudaMemcpyDeviceToHost, stream);
    cuda::WaitForCopies(stream);

    // If we get any valid indexes then begin triangular interpolation, starting with triangulation.
    if (has_valid_position) {
        snapengine::triangularinterpolation::Window window;
        window.linelo = master_area.y;
        window.linehi = master_area.y + master_area.height - 1;
        window.pixlo = master_area.x;
        window.pixhi = master_area.x + master_area.width - 1;
        window.lines = static_cast<int>(window.linehi - window.linelo + 1);
        window.pixels = static_cast<int>(window.pixhi - window.pixlo + 1);

        snapengine::triangularinterpolation::TriangleInterpolationParams params;
        alus::snapengine::triangularinterpolation::Zdata zdata[Z_DATA_SIZE]{};

        const double rg_az_ratio = master_utils_->range_spacing_ / master_utils_->azimuth_spacing_;
        alus::delaunay::DelaunayTriangulator triangulator;
        std::optional<cuda::ScratchBuffer<alus::delaunay::DelaunayTriangle2D>> triangles;
        const cuda::DrainStreamOnUnwind triangle_copy_guard(stream);
        size_t triangle_count;
        if (use_constrained_mesh_) {
            triangle_count = alus::delaunay::ConstrainedTriangleCapacity(calc_data.num_pixels, calc_data.num_lines);
            if (triangle_count == 0) {
                return false;
            }
            triangles.emplace(triangle_count, stream, pool);
            CHECK_CUDA_ERR(alus::delaunay::LaunchConstrainedDelaunay(
                planes[0], planes[1], rg_az_ratio, calc_data.num_pixels,
                calc_data.num_lines, INVALID_INDEX, triangles->Get(), stream));
        } else {
            std::vector<double> reference_azimuth_host(az_rg_size);
            std::vector<double> reference_range_host(az_rg_size);
            const cuda::DrainStreamOnUnwind reference_copy_guard(stream);

            cuda::CopyOnStream(reference_azimuth_host.data(), planes[0], az_rg_size * sizeof(double),
                               cudaMemcpyDeviceToHost, stream);
            cuda::CopyOnStream(reference_range_host.data(), planes[1], az_rg_size * sizeof(double),
                               cudaMemcpyDeviceToHost, stream);
            cuda::WaitForCopies(stream);
            int usable_points = 0;
            for (size_t i = 0; i < az_rg_size && usable_points < 3; ++i) {
                usable_points += reference_azimuth_host[i] != INVALID_INDEX && reference_range_host[i] != INVALID_INDEX;
            }
            if (usable_points < 3) {
                return false;
            }
            {
                const TriangulationProfileRange range(profile_position_stages_);
                triangulator.TriangulateCPU2(reference_azimuth_host.data(), 1.0, reference_range_host.data(),
                                            rg_az_ratio, az_rg_size, INVALID_INDEX);
            }
            triangle_count = triangulator.triangle_count_;
            if (triangle_count == 0) {
                return false;
            }
            triangles.emplace(triangle_count, stream, pool);
            cuda::CopyOnStream(triangles->Get(), triangulator.host_triangles_.data(),
                               triangle_count * sizeof(alus::delaunay::DelaunayTriangle2D),
                               cudaMemcpyHostToDevice, stream);
        }

        int array_size = window.lines * window.pixels;

        std::optional<cuda::ScratchBuffer<double>> output_latitudes, output_longitudes;
        if (interpolate_elevation_coordinates) {
            output_latitudes.emplace(array_size, stream, pool);
            output_longitudes.emplace(array_size, stream, pool);
        }

        zdata[0].input_arr = calc_data.device_slave_az;
        zdata[0].input_width = window.lines;
        zdata[0].input_height = window.pixels;
        zdata[0].output_arr = device_y_points;
        zdata[0].output_width = window.lines;
        zdata[0].output_height = window.pixels;
        zdata[0].min_int = std::numeric_limits<int>::max();
        zdata[0].max_int = std::numeric_limits<int>::lowest();

        zdata[1].input_arr = calc_data.device_slave_rg;
        zdata[1].input_width = window.lines;
        zdata[1].input_height = window.pixels;
        zdata[1].output_arr = device_x_points;
        zdata[1].output_width = window.lines;
        zdata[1].output_height = window.pixels;
        zdata[1].min_int = std::numeric_limits<int>::max();
        zdata[1].max_int = std::numeric_limits<int>::lowest();

        zdata[2].input_arr = calc_data.device_lats;
        zdata[2].input_width = window.lines;
        zdata[2].input_height = window.pixels;
        zdata[2].output_arr = output_latitudes ? output_latitudes->Get() : nullptr;
        zdata[2].output_width = window.lines;
        zdata[2].output_height = window.pixels;
        zdata[2].min_int = std::numeric_limits<int>::max();
        zdata[2].max_int = std::numeric_limits<int>::lowest();

        zdata[3].input_arr = calc_data.device_lons;
        zdata[3].input_width = window.lines;
        zdata[3].input_height = window.pixels;
        zdata[3].output_arr = output_longitudes ? output_longitudes->Get() : nullptr;
        zdata[3].output_width = window.lines;
        zdata[3].output_height = window.pixels;
        zdata[3].min_int = std::numeric_limits<int>::max();
        zdata[3].max_int = std::numeric_limits<int>::lowest();

        params.triangle_count = triangle_count;
        params.z_data_count = interpolate_elevation_coordinates ? Z_DATA_SIZE : 2;
        params.xy_ratio = rg_az_ratio;
        params.invalid_index = INVALID_INDEX;
        params.x_scale = 1;
        params.y_scale = 1;
        params.offset = 0;
        params.window = window;
        params.deterministic_ownership = deterministic_triangle_ownership_;

        const size_t zdata_bytes = params.z_data_count * sizeof(zdata[0]);
        cuda::ScratchBuffer<alus::snapengine::triangularinterpolation::Zdata> device_zdata(params.z_data_count, stream,
                                                                                          pool);
        cuda::CopyOnStream(device_zdata.Get(), zdata, zdata_bytes, cudaMemcpyHostToDevice, stream);

        CHECK_CUDA_ERR(snapengine::triangularinterpolation::LaunchInterpolation(
            triangles->Get(), device_zdata.Get(), params, keep_triangle_count_on_device_, stream, pool));

        cuda::CopyOnStream(zdata, device_zdata.Get(), zdata_bytes, cudaMemcpyDeviceToHost, stream);
        cuda::WaitForCopies(stream);

        coord_min_max->x_min = zdata[1].min_int;
        coord_min_max->x_max = zdata[1].max_int;
        coord_min_max->y_min = zdata[0].min_int;
        coord_min_max->y_max = zdata[0].max_int;

        ElevationMaskData mask_data;
        mask_data.device_x_points = device_x_points;
        mask_data.device_y_points = device_y_points;
        mask_data.device_lat_array = zdata[2].output_arr;
        mask_data.device_lon_array = zdata[3].output_arr;
        mask_data.mask_out_area_without_elevation = mask_out_area_without_elevation_;
        mask_data.size = array_size;
        mask_data.tiles = dem_tiles_;
        mask_data.dem_property = device_dem_properties_;
        mask_data.dem_type = dem_type_;

        unsigned int has_valid_pixel = 0;

        cuda::ScratchBuffer<unsigned int> mask_flag(1, stream, pool);
        mask_data.device_has_valid_pixel = mask_flag.Get();
        const cuda::DrainStreamOnUnwind mask_copy_guard(stream);
        cuda::CopyOnStream(mask_flag.Get(), &has_valid_pixel, sizeof(has_valid_pixel),
                           cudaMemcpyHostToDevice, stream);

        CHECK_CUDA_ERR(LaunchElevationMask(mask_data, stream));

        cuda::CopyOnStream(&has_valid_pixel, mask_flag.Get(), sizeof(has_valid_pixel),
                           cudaMemcpyDeviceToHost, stream);
        cuda::WaitForCopies(stream);
        mask_flag.Release();

        if (!has_valid_pixel) {
            result = false;
        }

        device_zdata.Release();
        triangles->Release();
        if (interpolate_elevation_coordinates) {
            output_latitudes->Release();
            output_longitudes->Release();
        }
    } else {
        result = false;
    }

    for (auto& buffer : scratch) {
        if (buffer) buffer->Release();
    }
    if (interpolate_elevation_coordinates) {
        latitudes->Release();
        longitudes->Release();
    }
    valid_position.Release();

    return result;
}

// usually we use the subswath from master product.
std::vector<double> Backgeocoding::ComputeImageGeoBoundary(s1tbx::SubSwathInfo* sub_swath, int burst_index, int x_min,
                                                           int x_max, int y_min, int y_max) {
    std::vector<double> results;
    results.resize(4);

    double az_time_min = sub_swath->burst_first_line_time_[burst_index] +
                         (y_min - burst_index * sub_swath->lines_per_burst_) * sub_swath->azimuth_time_interval_;

    double az_time_max = sub_swath->burst_first_line_time_[burst_index] +
                         (y_max - burst_index * sub_swath->lines_per_burst_) * sub_swath->azimuth_time_interval_;

    double rg_time_min = sub_swath->slr_time_to_first_pixel_ +
                         x_min * master_utils_->range_spacing_ / snapengine::eo::constants::LIGHT_SPEED;

    double rg_time_max = sub_swath->slr_time_to_first_pixel_ +
                         x_max * master_utils_->range_spacing_ / snapengine::eo::constants::LIGHT_SPEED;

    double lat_ul = s1tbx::Sentinel1Utils::GetLatitude(az_time_min, rg_time_min, sub_swath);
    double lon_ul = s1tbx::Sentinel1Utils::GetLongitude(az_time_min, rg_time_min, sub_swath);
    double lat_ur = s1tbx::Sentinel1Utils::GetLatitude(az_time_min, rg_time_max, sub_swath);
    double lon_ur = s1tbx::Sentinel1Utils::GetLongitude(az_time_min, rg_time_max, sub_swath);
    double lat_ll = s1tbx::Sentinel1Utils::GetLatitude(az_time_max, rg_time_min, sub_swath);
    double lon_ll = s1tbx::Sentinel1Utils::GetLongitude(az_time_max, rg_time_min, sub_swath);
    double lat_lr = s1tbx::Sentinel1Utils::GetLatitude(az_time_max, rg_time_max, sub_swath);
    double lon_lr = s1tbx::Sentinel1Utils::GetLongitude(az_time_max, rg_time_max, sub_swath);

    double lat_min = 90.0;
    double lat_max = -90.0;
    double lon_min = 180.0;
    double lon_max = -180.0;

    std::vector<double> lats{lat_min, lat_ul, lat_ur, lat_ll, lat_lr, lat_max};
    std::vector<double> lons{lon_min, lon_ul, lon_ur, lon_ll, lon_lr, lon_max};

    lat_min = *std::min_element(lats.begin(), lats.end() - 1);
    lat_max = *std::max_element(lats.begin() + 1, lats.end());
    lon_min = *std::min_element(lons.begin(), lons.end() - 1);
    lon_max = *std::max_element(lons.begin() + 1, lons.end());

    results.at(0) = lat_min;
    results.at(1) = lat_max;
    results.at(2) = lon_min;
    results.at(3) = lon_max;

    return results;
}

AzimuthAndRangeBounds Backgeocoding::ComputeExtendedAmount(int x_0, int y_0, int w, int h, cudaStream_t stream,
                                                          cudaMemPool_t pool) {
    AzimuthAndRangeBounds extended_amount{};

    CHECK_CUDA_ERR(LaunchComputeExtendedAmount(
        {x_0, y_0, w, h}, extended_amount, d_master_orbit_vectors_.array, d_master_orbit_vectors_.size,
        master_utils_->GetOrbitStateVectors()->GetDt(), *master_utils_->subswath_.at(0),
        master_utils_->device_sentinel_1_utils_, master_utils_->subswath_.at(0)->device_subswath_info_, dem_tiles_,
        egm96_device_array_, device_dem_properties_, dem_type_, stream, pool));
    return extended_amount;
}

void PrepareBurstOffsetKernelArguments(BurstOffsetKernelArgs& args, PointerArray dem_tiles,
                                       const dem::Property* dem_property, dem::Type dem_type,
                                       s1tbx::Sentinel1Utils* master_utils, s1tbx::Sentinel1Utils* slave_utils) {
    s1tbx::OrbitStateVectors* master_vectors = master_utils->GetOrbitStateVectors();
    s1tbx::OrbitStateVectors* slave_vectors = slave_utils->GetOrbitStateVectors();

    snapengine::OrbitStateVectorComputation* d_master_orbit_state_vector;
    snapengine::OrbitStateVectorComputation* d_slave_orbit_state_vector;

    const size_t master_orbit_byte_size =
        sizeof(snapengine::OrbitStateVectorComputation) * master_vectors->orbit_state_vectors_computation_.size();
    const size_t slave_orbit_byte_size =
        sizeof(snapengine::OrbitStateVectorComputation) * slave_vectors->orbit_state_vectors_computation_.size();
    CHECK_CUDA_ERR(cudaMalloc(&d_master_orbit_state_vector, master_orbit_byte_size));
    CHECK_CUDA_ERR(cudaMalloc(&d_slave_orbit_state_vector, slave_orbit_byte_size));

    CHECK_CUDA_ERR(cudaMemcpy(d_master_orbit_state_vector, master_vectors->orbit_state_vectors_computation_.data(),
                              master_orbit_byte_size, cudaMemcpyHostToDevice));
    CHECK_CUDA_ERR(cudaMemcpy(d_slave_orbit_state_vector, slave_vectors->orbit_state_vectors_computation_.data(),
                              slave_orbit_byte_size, cudaMemcpyHostToDevice));

    args.dem_tiles.array = dem_tiles.array;
    args.dem_tiles.size = dem_tiles.size;
    args.dem_property = dem_property;
    args.dem_type = dem_type;

    args.master_sentinel_utils = master_utils->device_sentinel_1_utils_;
    args.master_subswath_info = master_utils->subswath_.at(0)->device_subswath_info_;
    args.master_orbit = d_master_orbit_state_vector;
    args.master_num_orbit_vec = master_vectors->orbit_state_vectors_computation_.size();
    args.master_dt = master_vectors->GetDt();

    args.slave_sentinel_utils = slave_utils->device_sentinel_1_utils_;
    args.slave_subswath_info = slave_utils->subswath_.at(0)->device_subswath_info_;
    args.slave_orbit = d_slave_orbit_state_vector;
    args.slave_num_orbit_vec = slave_vectors->orbit_state_vectors_computation_.size();
    args.slave_dt = slave_vectors->GetDt();

    const s1tbx::SubSwathInfo* h_master_subswath = master_utils->subswath_.at(0).get();
    int subswath_geo_grid_size = h_master_subswath->num_of_geo_lines_ * h_master_subswath->num_of_geo_points_per_line_;

    args.width = h_master_subswath->num_of_geo_points_per_line_;
    args.height = h_master_subswath->num_of_geo_lines_;

    int burst_offset = INVALID_BURST_OFFSET;
    CHECK_CUDA_ERR(cudaMalloc(&args.burst_offset, sizeof(int)));
    CHECK_CUDA_ERR(cudaMemcpy(args.burst_offset, &burst_offset, sizeof(int), cudaMemcpyHostToDevice));

    CHECK_CUDA_ERR(cudaMalloc(&args.longitudes, sizeof(double) * subswath_geo_grid_size));
    CHECK_CUDA_ERR(cudaMalloc(&args.latitudes, sizeof(double) * subswath_geo_grid_size));

    CHECK_CUDA_ERR(cudaMemcpy(args.longitudes, h_master_subswath->longitude_[0],
                              sizeof(double) * subswath_geo_grid_size, cudaMemcpyHostToDevice));
    CHECK_CUDA_ERR(cudaMemcpy(args.latitudes, h_master_subswath->latitude_[0], sizeof(double) * subswath_geo_grid_size,
                              cudaMemcpyHostToDevice));
}

void FreeBurstOffsetArguments(BurstOffsetKernelArgs& args) {
    CHECK_CUDA_ERR(cudaFree(args.latitudes));
    CHECK_CUDA_ERR(cudaFree(args.longitudes));
    CHECK_CUDA_ERR(cudaFree(args.burst_offset));
    CHECK_CUDA_ERR(cudaFree(args.master_orbit));
    CHECK_CUDA_ERR(cudaFree(args.slave_orbit));
}

int Backgeocoding::ComputeBurstOffset() {
    BurstOffsetKernelArgs args{};

    PrepareBurstOffsetKernelArguments(args, dem_tiles_, device_dem_properties_, dem_type_, this->master_utils_.get(),
                                      this->slave_utils_.get());

    int burst_offset;
    CHECK_CUDA_ERR(LaunchBurstOffsetKernel(args, &burst_offset));
    FreeBurstOffsetArguments(args);

    return burst_offset;
}

}  // namespace alus::backgeocoding
