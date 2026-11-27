/** @file CUDA regression tests for backgeocoding positioning buffers. */
#include <array>
#include <vector>

#include <gtest/gtest.h>

#include "backgeocoding_constants.h"
#include "constrained_delaunay.h"
#include "cuda_ptr.h"
#include "cuda_scratch_buffer.h"
#include "elevation_mask_computation.h"
#include "slave_pixpos_computation.h"

namespace alus::backgeocoding {
namespace {

TEST(BackgeocodingPosition, OrbitCacheResolvesDistinctMidpointsAcrossBrackets) {
    using State = snapengine::OrbitStateVectorComputation;
    std::array<State, 11> orbit{};
    for (size_t i = 0; i < orbit.size(); ++i) {
        const double t = static_cast<double>(i);
        orbit[i] = {60000 + t, t, t * t, 1 + 3 * t, -t, 2 * t, t * t * t};
    }
    std::vector<State> states((orbit.size() - 1) * snapengine::ORBIT_CACHE_NODES);
    cuda::CudaPtr<State> device_orbit(orbit.size()), device_states(states.size());
    ASSERT_EQ(cudaMemcpy(device_orbit.Get(), orbit.data(), sizeof(orbit), cudaMemcpyHostToDevice), cudaSuccess);
    ASSERT_EQ(BuildOrbitCache(device_orbit.Get(), orbit.size(), 1, device_states.Get()), cudaSuccess);
    ASSERT_EQ(cudaMemcpy(states.data(), device_states.Get(), states.size() * sizeof(State), cudaMemcpyDeviceToHost),
              cudaSuccess);
    for (size_t bracket = 0; bracket + 1 < orbit.size(); ++bracket) {
        for (int level = 0; level < snapengine::ORBIT_CACHE_LEVELS; ++level) {
            const int intervals = 1 << level;
            for (int k = 0; k < intervals; ++k) {
                const double t = bracket + (k + 0.5) / intervals;
                const auto& state = states[bracket * snapengine::ORBIT_CACHE_NODES + intervals - 1 + k];
                ASSERT_DOUBLE_EQ(state.timeMjd_, 60000 + t);
                ASSERT_NEAR(state.yPos_, t * t, 1e-10);
                ASSERT_NEAR(state.zVel_, t * t * t, 1e-9);
            }
        }
    }
}

TEST(BackgeocodingPosition, ConstrainedMeshHandlesMissingCornersAndScale) {
    constexpr double missing = INVALID_INDEX;
    const std::array<double, 4> range{0, 2, 0, 2};
    cuda::CudaPtr<double> device_azimuth(4), device_range(4);
    cuda::CudaPtr<delaunay::DelaunayTriangle2D> device_triangles(2);
    ASSERT_EQ(cudaMemcpy(device_range.Get(), range.data(), sizeof(range), cudaMemcpyHostToDevice), cudaSuccess);
    for (int absent = 0; absent <= 2; ++absent) {
        std::array<double, 4> azimuth{0, 0, 1, 1};
        for (int i = 0; i < absent; ++i) {
            azimuth[i] = missing;
        }
        ASSERT_EQ(cudaMemcpy(device_azimuth.Get(), azimuth.data(), sizeof(azimuth), cudaMemcpyHostToDevice),
                  cudaSuccess);
        ASSERT_EQ(delaunay::LaunchConstrainedDelaunay(device_azimuth.Get(), device_range.Get(), 0.5, 2, 2,
                                                      missing, device_triangles.Get(), nullptr),
                  cudaSuccess);
        std::array<delaunay::DelaunayTriangle2D, 2> triangles{};
        ASSERT_EQ(cudaMemcpy(triangles.data(), device_triangles.Get(), sizeof(triangles), cudaMemcpyDeviceToHost),
                  cudaSuccess);
        for (int i = 0; i < 2; ++i) {
            const auto& t = triangles[i];
            if (i >= 2 - absent) {
                EXPECT_EQ(t.a_index, -1);
                EXPECT_EQ(t.ax, missing);
                continue;
            }
            ASSERT_GE(t.a_index, absent);
            ASSERT_GE(t.b_index, absent);
            ASSERT_GE(t.c_index, absent);
            ASSERT_LT(t.a_index, 4);
            ASSERT_LT(t.b_index, 4);
            ASSERT_LT(t.c_index, 4);
            EXPECT_EQ(t.ay, range[t.a_index] * 0.5);
            EXPECT_GT((t.bx - t.ax) * (t.cy - t.ay) - (t.by - t.ay) * (t.cx - t.ax), 0);
        }
    }
}

TEST(BackgeocodingPosition, MissingDemOverwritesAllPositionCoordinates) {
    dem::Property property{};
    // Sample latitude 9 degrees, north of the synthetic DEM grid.
    property.grid_total_height_pixels = 10;
    property.grid_max_lat = 1;
    property.tile_pixel_size_deg_y = property.tile_pixel_size_deg_inverted_y = 1;
    property.no_data_value = -32768;
    cuda::CudaPtr<dem::Property> device_property(1);
    cuda::CudaPtr<double> output(6);
    cuda::CudaPtr<unsigned int> valid_position(1);
    const std::array<double, 6> previous_output{1, 2, 3, 4, 5, 6};
    ASSERT_EQ(cudaMemcpy(device_property.Get(), &property, sizeof(property), cudaMemcpyHostToDevice), cudaSuccess);
    ASSERT_EQ(cudaMemcpy(output.Get(), previous_output.data(), sizeof(previous_output), cudaMemcpyHostToDevice),
              cudaSuccess);
    ASSERT_EQ(cudaMemset(valid_position.Get(), 0, sizeof(unsigned int)), cudaSuccess);

    SlavePixPosData params{};
    params.dem_property = device_property.Get();
    params.dem_type = dem::Type::SRTM3;
    params.dem_no_data_value = property.no_data_value;
    params.mask_out_area_without_elevation = true;
    params.num_lines = params.num_pixels = 1;
    params.device_has_valid_position = valid_position.Get();
    params.device_master_az = output.Get();
    params.device_master_rg = output.Get() + 1;
    params.device_slave_az = output.Get() + 2;
    params.device_slave_rg = output.Get() + 3;
    params.device_lats = output.Get() + 4;
    params.device_lons = output.Get() + 5;
    for (bool contiguous_columns : {false, true}) {
        ASSERT_EQ(cudaMemcpy(output.Get(), previous_output.data(), sizeof(previous_output), cudaMemcpyHostToDevice),
                  cudaSuccess);
        ASSERT_EQ(LaunchSlavePixPos(params, nullptr, contiguous_columns), cudaSuccess);
        std::array<double, 6> coordinates{};
        unsigned int any_valid = 1;
        ASSERT_EQ(cudaMemcpy(coordinates.data(), output.Get(), sizeof(coordinates), cudaMemcpyDeviceToHost),
                  cudaSuccess);
        ASSERT_EQ(cudaMemcpy(&any_valid, valid_position.Get(), sizeof(any_valid), cudaMemcpyDeviceToHost), cudaSuccess);
        EXPECT_EQ(any_valid, 0U);
        for (int i = 0; i < 4; ++i) {
            EXPECT_EQ(coordinates[i], INVALID_INDEX);
        }
    }
}

TEST(BackgeocodingPosition, SharedSubrectangleUsesBothPitchesAndPublishesTileValidity) {
    const Rectangle source{20, 30, 4, 3}, overlap{22, 31, 2, 2};
    std::array<double, 48> input{};
    cuda::CudaPtr<double> source_buf(input.size()), target_buf(4 * 15);
    cuda::CudaPtr<unsigned int> flag(1);
    SlavePixPosData data{};
    data.lon_min_idx = 21;
    data.lat_max_idx = 31;
    data.num_pixels = 5;
    data.num_lines = 3;
    data.device_master_az = target_buf.Get();
    data.device_master_rg = target_buf.Get() + 15;
    data.device_slave_az = target_buf.Get() + 30;
    data.device_slave_rg = target_buf.Get() + 45;
    data.device_has_valid_position = flag.Get();
    for (const bool valid : {false, true}) {
        for (size_t i = 0; i < input.size(); ++i) input[i] = valid ? double(i + 1) : INVALID_INDEX;
        ASSERT_EQ(cudaMemcpy(source_buf.Get(), input.data(), sizeof(input), cudaMemcpyHostToDevice), cudaSuccess);
        ASSERT_EQ(cudaMemset(target_buf.Get(), 0, 60 * sizeof(double)), cudaSuccess);
        ASSERT_EQ(cudaMemset(flag.Get(), 0, sizeof(unsigned int)), cudaSuccess);
        ASSERT_EQ(GatherSharedPositions(data, source, source_buf.Get(), overlap, nullptr), cudaSuccess);
        std::array<double, 60> output{};
        unsigned int any = 9;
        ASSERT_EQ(cudaMemcpy(output.data(), target_buf.Get(), sizeof(output), cudaMemcpyDeviceToHost), cudaSuccess);
        ASSERT_EQ(cudaMemcpy(&any, flag.Get(), sizeof(any), cudaMemcpyDeviceToHost), cudaSuccess);
        EXPECT_EQ(any, static_cast<unsigned int>(valid));
        for (int band = 0; band < 4; ++band) {
            for (int y = 0; y < 3; ++y) {
                for (int x = 0; x < 5; ++x) {
                    const bool copied = (x == 1 || x == 2) && y < 2;
                    EXPECT_EQ(output[band * 15 + y * 5 + x],
                              copied ? input[band * 12 + (y + 1) * 4 + x + 1] : 0);
                }
            }
        }
    }
}

TEST(BackgeocodingPosition, ElevationMaskPublishesAFlagForPartialBlocks) {
    dem::Property property{};
    property.no_data_value = -32768;
    property.grid_max_lat = 1;
    property.tile_pixel_size_deg_inverted_y = 1;
    cuda::CudaPtr<dem::Property> device_property(1);
    cuda::CudaPtr<unsigned int> flag(1);
    cuda::CudaPtr<double> coordinates(8);
    const std::array<double, 8> input{INVALID_INDEX, 1.0, 2.0, 3.0, 9.0, 9.0, 0.0, 0.0};
    ASSERT_EQ(cudaMemcpy(device_property.Get(), &property, sizeof(property), cudaMemcpyHostToDevice), cudaSuccess);
    for (const bool mask : {true, false}) {
        ASSERT_EQ(cudaMemcpy(coordinates.Get(), input.data(), sizeof(input), cudaMemcpyHostToDevice), cudaSuccess);
        ASSERT_EQ(cudaMemset(flag.Get(), 0, sizeof(unsigned int)), cudaSuccess);
        const ElevationMaskData data{2, flag.Get(), coordinates.Get(), coordinates.Get() + 2, coordinates.Get() + 4,
                                     coordinates.Get() + 6, mask, {}, device_property.Get(), dem::Type::SRTM3};
        ASSERT_EQ(LaunchElevationMask(data), cudaSuccess);
        unsigned int valid = 2;
        std::array<double, 4> output{};
        ASSERT_EQ(cudaMemcpy(&valid, flag.Get(), sizeof(valid), cudaMemcpyDeviceToHost), cudaSuccess);
        ASSERT_EQ(cudaMemcpy(output.data(), coordinates.Get(), sizeof(output), cudaMemcpyDeviceToHost), cudaSuccess);
        EXPECT_EQ(valid, mask ? 0U : 1U);
        EXPECT_EQ(output[0], INVALID_INDEX);
        EXPECT_EQ(output[2], INVALID_INDEX);
        EXPECT_EQ(output[1], mask ? INVALID_INDEX : 1.0);
        EXPECT_EQ(output[3], mask ? INVALID_INDEX : 3.0);
    }
}

TEST(BackgeocodingPosition, UnmaskedPositionCleanupDoesNotRequireElevationCoordinates) {
    cuda::CudaPtr<unsigned int> flag(1);
    cuda::CudaPtr<double> coordinates(4);
    const std::array<double, 4> input{INVALID_INDEX, 1.0, 2.0, 3.0};
    ASSERT_EQ(cudaMemcpy(coordinates.Get(), input.data(), sizeof(input), cudaMemcpyHostToDevice), cudaSuccess);
    ASSERT_EQ(cudaMemset(flag.Get(), 0, sizeof(unsigned int)), cudaSuccess);
    const ElevationMaskData data{2, flag.Get(), coordinates.Get(), coordinates.Get() + 2, nullptr,
                                 nullptr, false, {}, nullptr, dem::Type::SRTM3};
    ASSERT_EQ(LaunchElevationMask(data), cudaSuccess);
    unsigned int valid = 0;
    std::array<double, 4> output{};
    ASSERT_EQ(cudaMemcpy(&valid, flag.Get(), sizeof(valid), cudaMemcpyDeviceToHost), cudaSuccess);
    ASSERT_EQ(cudaMemcpy(output.data(), coordinates.Get(), sizeof(output), cudaMemcpyDeviceToHost), cudaSuccess);
    EXPECT_EQ(valid, 1U);
    EXPECT_EQ(output, (std::array<double, 4>{INVALID_INDEX, 1.0, INVALID_INDEX, 3.0}));
}

TEST(BackgeocodingPosition, PooledReleaseIsOrderedAfterUsesOnTheWorkerStream) {
    int device = 0;
    int supported = 0;
    ASSERT_EQ(cudaGetDevice(&device), cudaSuccess);
    ASSERT_EQ(cudaDeviceGetAttribute(&supported, cudaDevAttrMemoryPoolsSupported, device), cudaSuccess);
    if (supported == 0) {
        GTEST_SKIP() << "Device does not support stream-ordered memory pools";
    }
    struct TestStream {
        cudaStream_t handle = nullptr;
        ~TestStream() {
            if (handle != nullptr) {
                REPORT_WHEN_CUDA_ERR(cudaStreamDestroy(handle));
            }
        }
    } stream;
    cudaMemPool_t pool = nullptr;
    ASSERT_EQ(cudaDeviceGetDefaultMemPool(&pool, device), cudaSuccess);
    ASSERT_EQ(cudaStreamCreateWithFlags(&stream.handle, cudaStreamNonBlocking), cudaSuccess);
    int result = 1;
    {
        cuda::ScratchBuffer<int> buffer(1, stream.handle, pool);
        ASSERT_EQ(cudaMemsetAsync(buffer.Get(), 0, sizeof(result), stream.handle), cudaSuccess);
        ASSERT_EQ(cudaMemcpyAsync(&result, buffer.Get(), sizeof(result), cudaMemcpyDeviceToHost, stream.handle),
                  cudaSuccess);
        buffer.Release();
    }
    ASSERT_EQ(cudaStreamSynchronize(stream.handle), cudaSuccess);
    EXPECT_EQ(result, 0);
}

}  // namespace
}  // namespace alus::backgeocoding
