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

#include <atomic>
#include <condition_variable>
#include <cstdint>
#include <memory>
#include <mutex>
#include <string_view>
#include <thread>
#include <vector>

#include "alus_file_reader.h"
#include "alus_file_writer.h"
#include "backgeocoding.h"
#include "burst_sink.h"
#include "cuda_ptr.h"
#include "dem_property.h"
#include "dem_type.h"
#include "etad_correction.h"
#include "pointer_holders.h"
#include "snap-core/core/datamodel/product.h"

namespace alus::backgeocoding {

struct PositionComputeResults {
    Rectangle slave_area;
    size_t demod_size;
};

/**
 * A helper class to manage the data intputs and threading to Backgeocoding class.
 * IMPORTANT: input products can only have 1 subswath!
 */
class BackgeocodingController {
public:
    const float output_no_data_value_ = 0.0;

    BackgeocodingController(std::shared_ptr<AlusFileReader<int16_t>> master_input_dataset,
                            std::shared_ptr<AlusFileReader<int16_t>> slave_input_dataset,
                            std::shared_ptr<AlusFileWriter<float>> output_dataset,
                            std::string_view master_metadata_file, std::string_view slave_metadata_file);

    BackgeocodingController(std::shared_ptr<AlusFileReader<int16_t>> master_input_dataset,
                            std::shared_ptr<AlusFileReader<int16_t>> slave_input_dataset,
                            std::shared_ptr<AlusFileWriter<float>> output_dataset,
                            std::shared_ptr<snapengine::Product> master_product,
                            std::shared_ptr<snapengine::Product> slave_product,
                             std::shared_ptr<const s1sar::etad::PreparedPair> etad_pair = nullptr);

    ~BackgeocodingController() = default;
    BackgeocodingController(const BackgeocodingController&) = delete;  // class does not support copying(and moving)
    BackgeocodingController& operator=(const BackgeocodingController&) = delete;

    void PrepareToCompute(const float* egm96_device_array, PointerArray dem_tiles,
                          bool mask_out_area_without_elevation, const dem::Property* device_dem_properties,
                          const std::vector<dem::Property>& dem_properties, dem::Type dem_type);
    void RegisterException(std::exception_ptr e);
    void ReadMaster(Rectangle master_area, int16_t* i_tile, int16_t* q_tile) const;
    PositionComputeResults PositionCompute(int m_burst_index, int s_burst_index, Rectangle target_area,
                                           double* device_x_points, double* device_y_points, cudaStream_t stream,
                                           cudaMemPool_t pool);
    void ReadSlave(Rectangle slave_area, int16_t* i_tile, int16_t* q_tile) const;
    void CoreCompute(const CoreComputeParams& params) const;
    void ComputeEtad(int reference_burst_index, int secondary_burst_index, Rectangle target_area,
                     const double* secondary_x, const double* secondary_y, float* output) const;
    [[nodiscard]] bool HasEtadCorrection() const { return etad_pair_ != nullptr; }
    void WriteOutputs(Rectangle output_area, float* i_master_results, float* q_master_results, float* i_slave_results,
                      float* q_slave_results, float* etad_ifg) const;
    void DoWork();
    void SetBurstSink(BurstSink* sink) { burst_sink_ = sink; }
    void Initialize();

private:
    BurstSink* burst_sink_ = nullptr;
    std::unique_ptr<Backgeocoding> backgeocoding_;
    std::vector<std::exception_ptr> exceptions_;
    std::atomic<int> exceptions_thrown_{0};
    int num_of_bursts_;
    int lines_per_burst_;
    int samples_per_burst_;
    bool beam_dimap_mode_ = false;

    std::shared_ptr<AlusFileReader<int16_t>> master_input_dataset_;
    std::shared_ptr<AlusFileReader<int16_t>> slave_input_dataset_;
    std::shared_ptr<AlusFileWriter<float>> output_dataset_;
    std::shared_ptr<snapengine::Product> master_product_;
    std::shared_ptr<snapengine::Product> slave_product_;
    std::shared_ptr<snapengine::Product> target_product_;
    std::unique_ptr<EtadCorrection> etad_correction_;
    std::shared_ptr<const s1sar::etad::PreparedPair> etad_pair_;

    std::mutex exception_mutex_;

    std::string_view master_metadata_file_;
    std::string_view slave_metadata_file_;
    std::string swath_index_str_;
    std::string mst_suffix_;

    void CopySlaveMetadata(std::shared_ptr<snapengine::Product>& slaveProduct);
    void UpdateTargetProductMetadata();

    struct WorkerParams {
        int index;
        Rectangle master_input_area;
        int master_burst_index;
        int slave_burst_index;
    };
    /** Prototype a bounded stage scheduler with separate geometry and GDAL lanes. */
    void RunTilePipeline(const std::vector<WorkerParams>& tiles, int slot_count, int device, cudaMemPool_t pool);

    class BackgeocodingWorker {
    public:
        BackgeocodingWorker() = default;
        BackgeocodingWorker(WorkerParams params, BackgeocodingController* controller) {
            params_ = params;
            controller_ = controller;
        }
        BackgeocodingWorker(const Backgeocoding&) = delete;
        BackgeocodingWorker& operator=(const Backgeocoding&) = delete;
        /** Process this tile using scratch owned by its executing thread, if provided. */
        template <typename T>
        class PinnedBuffer {
        public:
            ~PinnedBuffer() {
                if (data_ != nullptr) {
                    REPORT_WHEN_CUDA_ERR(cudaFreeHost(data_));
                }
            }
            PinnedBuffer() = default;
            PinnedBuffer(const PinnedBuffer&) = delete;
            PinnedBuffer& operator=(const PinnedBuffer&) = delete;
            T* Prepare(size_t count) {
                if (count > capacity_) {
                    if (data_ != nullptr) {
                        CHECK_CUDA_ERR(cudaFreeHost(data_));
                        data_ = nullptr;
                        capacity_ = 0;
                    }
                    CHECK_CUDA_ERR(cudaMallocHost(&data_, count * sizeof(T)));
                    capacity_ = count;
                }
                return data_;
            }

        private:
            T* data_ = nullptr;
            size_t capacity_ = 0;
        };

        struct Scratch {
            std::vector<int16_t> reference_i, reference_q, secondary_i, secondary_q;
            std::vector<float> reference_output_i, reference_output_q, secondary_output_i, secondary_output_q;
            cuda::CudaPtr<double> device_range, device_azimuth, demod_i, demod_q, demod_phase;
            cuda::CudaPtr<int16_t> device_secondary_i, device_secondary_q;
            cuda::CudaPtr<float> device_output_i, device_output_q;
            PinnedBuffer<int16_t> pinned_secondary_i, pinned_secondary_q;
            PinnedBuffer<float> pinned_output_i, pinned_output_q;
        };

        void Work(Scratch* scratch, cudaStream_t stream, cudaMemPool_t pool, bool pinned_staging);

    private:
        WorkerParams params_;
        BackgeocodingController* controller_;
    };
};

}  // namespace alus::backgeocoding
