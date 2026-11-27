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
#include "backgeocoding_controller.h"

#include <cstdint>
#include <limits>
#include <vector>

#include "alus_log.h"
#include "backgeocoding_geometry.h"
#include "cuda_copies.h"
#include "cuda_ptr.h"
#include "cuda_util.h"

namespace alus::backgeocoding {
namespace {

template <typename T>
void PrepareDeviceBuffer(cuda::CudaPtr<T>& buffer, size_t count) {
    if (buffer.Get() == nullptr) {
        buffer = cuda::CudaPtr<T>(count);
    } else {
        buffer.Resize(count);
    }
}

}  // namespace

void BackgeocodingController::BackgeocodingWorker::Work(Scratch* reusable_scratch, cudaStream_t stream,
                                                       cudaMemPool_t pool, bool pinned_staging) {
    Scratch tile_scratch;
    auto& scratch = reusable_scratch == nullptr ? tile_scratch : *reusable_scratch;
    CoreComputeParams core_params{};
    core_params.stream = stream;
    auto& i_results = scratch.secondary_output_i;
    auto& q_results = scratch.secondary_output_q;

    if (!controller_->exceptions_thrown_) {
        LOGV << "I am now working. Worker: " << params_.index << " rect = [" << params_.master_input_area.x << " "
             << params_.master_input_area.y << " " << params_.master_input_area.width << " "
             << params_.master_input_area.height << "]";
    } else {
        LOGW << "Worker " << params_.index
             << " has detected that exceptions were thrown elsewhere and is shutting down.";
        return;
    }

    try {
        const cuda::DrainStreamOnUnwind copy_guard(stream);
        const size_t tile_size = CheckedPixelCount(params_.master_input_area);
        float* output_i;
        float* output_q;
        scratch.reference_i.resize(tile_size);
        scratch.reference_q.resize(tile_size);
        controller_->ReadMaster(params_.master_input_area, scratch.reference_i.data(), scratch.reference_q.data());

        scratch.reference_output_i.assign(scratch.reference_i.begin(), scratch.reference_i.end());
        scratch.reference_output_q.assign(scratch.reference_q.begin(), scratch.reference_q.end());

        PrepareDeviceBuffer(scratch.device_range, tile_size);
        PrepareDeviceBuffer(scratch.device_azimuth, tile_size);
        core_params.device_x_points = scratch.device_range.Get();
        core_params.device_y_points = scratch.device_azimuth.Get();

        PositionComputeResults pos_results = controller_->PositionCompute(
            params_.master_burst_index, params_.slave_burst_index, params_.master_input_area,
            core_params.device_x_points, core_params.device_y_points, stream, pool);

        std::vector<float> etad_results;

        // Position computation succeeded
        if (pos_results.slave_area.width > 0 && pos_results.slave_area.height > 0) {
            int16_t* secondary_i;
            int16_t* secondary_q;
            if (pinned_staging) {
                secondary_i = scratch.pinned_secondary_i.Prepare(pos_results.demod_size);
                secondary_q = scratch.pinned_secondary_q.Prepare(pos_results.demod_size);
            } else {
                scratch.secondary_i.resize(pos_results.demod_size);
                scratch.secondary_q.resize(pos_results.demod_size);
                secondary_i = scratch.secondary_i.data();
                secondary_q = scratch.secondary_q.data();
            }

            controller_->ReadSlave(pos_results.slave_area, secondary_i, secondary_q);

            PrepareDeviceBuffer(scratch.device_secondary_i, pos_results.demod_size);
            PrepareDeviceBuffer(scratch.device_secondary_q, pos_results.demod_size);
            core_params.device_slave_i = scratch.device_secondary_i.Get();
            core_params.device_slave_q = scratch.device_secondary_q.Get();

            cuda::CopyOnStream(core_params.device_slave_i, secondary_i,
                               pos_results.demod_size * sizeof(int16_t), cudaMemcpyHostToDevice, stream);
            cuda::CopyOnStream(core_params.device_slave_q, secondary_q,
                               pos_results.demod_size * sizeof(int16_t), cudaMemcpyHostToDevice, stream);

            core_params.slave_rectangle = pos_results.slave_area;
            core_params.s_burst_index = params_.slave_burst_index;
            core_params.target_area = params_.master_input_area;

            PrepareDeviceBuffer(scratch.demod_i, pos_results.demod_size);
            PrepareDeviceBuffer(scratch.demod_q, pos_results.demod_size);
            PrepareDeviceBuffer(scratch.demod_phase, pos_results.demod_size);
            core_params.device_demod_i = scratch.demod_i.Get();
            core_params.device_demod_q = scratch.demod_q.Get();
            core_params.device_demod_phase = scratch.demod_phase.Get();

            PrepareDeviceBuffer(scratch.device_output_i, tile_size);
            PrepareDeviceBuffer(scratch.device_output_q, tile_size);
            core_params.device_i_results = scratch.device_output_i.Get();
            core_params.device_q_results = scratch.device_output_q.Get();

            cuda::CudaPtr<float> device_etad_results;
            if (controller_->HasEtadCorrection()) {
                device_etad_results.Resize(tile_size);
            }

            controller_->CoreCompute(core_params);
            if (controller_->burst_sink_ && controller_->burst_sink_->DeviceResident()) {
                controller_->burst_sink_->Publish(params_.master_input_area, scratch.reference_output_i.data(),
                                                  scratch.reference_output_q.data(), core_params.device_i_results,
                                                  core_params.device_q_results, stream);
                return;
            }
            if (controller_->HasEtadCorrection()) {
                controller_->ComputeEtad(params_.master_burst_index, params_.slave_burst_index,
                                         params_.master_input_area, core_params.device_x_points,
                                         core_params.device_y_points, device_etad_results.Get());
            }
            LOGV << "all computations ended: " << params_.index;
            if (reusable_scratch == nullptr) {
                scratch.device_secondary_i.free();
                scratch.device_secondary_q.free();
                scratch.demod_i.free();
                scratch.demod_q.free();
                scratch.demod_phase.free();
            }

            if (pinned_staging) {
                output_i = scratch.pinned_output_i.Prepare(tile_size);
                output_q = scratch.pinned_output_q.Prepare(tile_size);
            } else {
                i_results.resize(tile_size);
                q_results.resize(tile_size);
                output_i = i_results.data();
                output_q = q_results.data();
            }

            cuda::CopyOnStream(output_i, core_params.device_i_results, tile_size * sizeof(float),
                               cudaMemcpyDeviceToHost, stream);
            cuda::CopyOnStream(output_q, core_params.device_q_results, tile_size * sizeof(float),
                               cudaMemcpyDeviceToHost, stream);
            cuda::WaitForCopies(stream);
            if (controller_->HasEtadCorrection()) {
                etad_results.resize(tile_size);
                CHECK_CUDA_ERR(cudaMemcpy(etad_results.data(), device_etad_results.Get(), tile_size * sizeof(float),
                                          cudaMemcpyDeviceToHost));
            }

            if (reusable_scratch == nullptr) {
                scratch.device_output_i.free();
                scratch.device_output_q.free();
                // Retain the original host allocation lifetime when reuse is disabled.
                std::vector<int16_t>().swap(scratch.secondary_i);
                std::vector<int16_t>().swap(scratch.secondary_q);
            }

        } else {  // position computation failed, write out no data values.
            if (controller_->burst_sink_) {
                controller_->burst_sink_->Publish(params_.master_input_area, scratch.reference_output_i.data(),
                                                  scratch.reference_output_q.data(), nullptr, nullptr, stream);
                return;
            }
            i_results.assign(tile_size, controller_->output_no_data_value_);
            q_results.assign(tile_size, controller_->output_no_data_value_);
            output_i = i_results.data();
            output_q = q_results.data();
            if (controller_->HasEtadCorrection()) {
                etad_results.resize(tile_size, std::numeric_limits<float>::quiet_NaN());
            }
        }

        if (reusable_scratch == nullptr) {
            scratch.device_range.free();
            scratch.device_azimuth.free();
        }
        if (controller_->burst_sink_) {
            controller_->burst_sink_->Publish(params_.master_input_area, scratch.reference_output_i.data(),
                                              scratch.reference_output_q.data(), output_i, output_q, stream);
            return;
        }
        controller_->WriteOutputs(params_.master_input_area, scratch.reference_output_i.data(),
                                   scratch.reference_output_q.data(),
                                  output_i, output_q,
                                  etad_results.empty() ? nullptr : etad_results.data());
    } catch (const std::exception& e) {
        LOGE << "Thread nr " << params_.index << " has caught exception " << e.what();
        controller_->RegisterException(std::current_exception());
    }
    LOGV << "Death of worker: " << params_.index;
}

}  // namespace alus::backgeocoding
