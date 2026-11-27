/** Bounded four-band producer/consumer handoff used by the transport comparison. */
#pragma once

#include <array>
#include <condition_variable>
#include <cstring>
#include <mutex>
#include <stdexcept>

#include "burst_sink.h"
#include "coherence_calc_cuda.h"
#include "gdal_tile_writer.h"

namespace alus::coherenceestimationroutine {

class CoherenceBurstSink final : public backgeocoding::BurstSink {
public:
    CoherenceBurstSink(bool device, int width, int lines, std::vector<coherence_cuda::CohTile> tiles,
                       coherence_cuda::CohCuda& algorithm, coherence_cuda::GdalTileWriter& writer, int slots)
        : device_(device), width_(width), lines_(lines), slots_(slots), tiles_(std::move(tiles)),
          algorithm_(algorithm), writer_(writer) {
        if (slots < 1 || slots > 2) throw std::invalid_argument("Expected one or two burst slots");
        const size_t samples = static_cast<size_t>(width_) * lines_;
        if (device_) {
            device_planes_.Resize(samples * 4 * slots_);
        } else {
            host_planes_.resize(samples * 4 * slots_);
        }
        size_t max_output = 0;
        for (const auto& tile : tiles_) {
            max_output = std::max(max_output, static_cast<size_t>(tile.GetTileOut().GetXSize()) *
                                               tile.GetTileOut().GetYSize());
        }
        ctx_.h_buffer.Allocate(true, max_output);
        algorithm_.PreTileCalc();
        CHECK_CUDA_ERR(cudaStreamCreateWithFlags(&ctx_.stream, cudaStreamNonBlocking));
        try {
            if (cublasCreate(&ctx_.handle) != CUBLAS_STATUS_SUCCESS ||
                cublasSetStream(ctx_.handle, ctx_.stream) != CUBLAS_STATUS_SUCCESS) {
                throw std::runtime_error("Could not initialize coherence cuBLAS context");
            }
            CHECK_CUDA_ERR(cudaStreamSynchronize(nullptr));
        } catch (...) {
            if (ctx_.handle) cublasDestroy(ctx_.handle);
            cudaStreamDestroy(ctx_.stream);
            throw;
        }
    }

    ~CoherenceBurstSink() override {
        REPORT_WHEN_CUDA_ERR(cudaStreamSynchronize(ctx_.stream));
        cublasDestroy(ctx_.handle);
        REPORT_WHEN_CUDA_ERR(cudaStreamDestroy(ctx_.stream));
    }

    bool DeviceResident() const override { return device_; }
    void Cancel() override {
        std::lock_guard lock(mutex_);
        cancelled_ = true;
        ready_.notify_all();
    }

    void Publish(Rectangle area, const float* reference_i, const float* reference_q,
                 const float* secondary_i, const float* secondary_q, cudaStream_t stream) override {
        const int burst = area.y / lines_;
        const int slot = burst % slots_;
        if (area.height != lines_ || area.y % lines_ != 0 || area.x < 0 || area.width <= 0 ||
            area.x + area.width > width_) {
            throw std::logic_error("Tile outside burst handoff");
        }
        {
            std::unique_lock lock(mutex_);
            ready_.wait(lock, [&] { return cancelled_ || burst <= next_[slot]; });
            if (cancelled_) return;
            if (burst != next_[slot]) throw std::logic_error("Late burst tile");
        }
        const std::array<const float*, 4> source{reference_i, reference_q, secondary_i, secondary_q};
        const size_t row_bytes = static_cast<size_t>(area.width) * sizeof(float);
        const size_t pitch = static_cast<size_t>(width_) * sizeof(float);
        for (size_t band = 0; band < source.size(); ++band) {
            const size_t offset = (slot * 4 + band) * width_ * lines_ + area.x;
            if (device_) {
                float* dst = device_planes_.Get() + offset;
                if (source[band]) {
                    CHECK_CUDA_ERR(cudaMemcpy2DAsync(dst, pitch, source[band], row_bytes, row_bytes, lines_,
                                                     band < 2 ? cudaMemcpyHostToDevice : cudaMemcpyDeviceToDevice,
                                                     stream));
                } else {
                    CHECK_CUDA_ERR(cudaMemset2DAsync(dst, pitch, 0, row_bytes, lines_, stream));
                }
            } else {
                for (int row = 0; row < lines_; ++row) {
                    auto* dst = host_planes_.data() + offset + static_cast<size_t>(row) * width_;
                    if (source[band]) {
                        std::memcpy(dst, source[band] + static_cast<size_t>(row) * area.width, row_bytes);
                    } else {
                        std::memset(dst, 0, row_bytes);
                    }
                }
            }
        }
        if (device_) CHECK_CUDA_ERR(cudaStreamSynchronize(stream));
        {
            std::lock_guard lock(mutex_);
            published_columns_[slot] += area.width;
            if (published_columns_[slot] != width_) return;
        }
        {
            std::lock_guard consumer(consumer_mutex_);
            Consume(burst);
        }
        {
            std::lock_guard lock(mutex_);
            published_columns_[slot] = 0;
            next_[slot] += slots_;
        }
        ready_.notify_all();
    }

private:
    void Consume(int burst) {
        const std::array<cuda::DeviceBuffer<float>*, 4> inputs{
            &ctx_.d_band_master_real, &ctx_.d_band_master_imag, &ctx_.d_band_slave_real, &ctx_.d_band_slave_imag};
        for (const auto& tile : tiles_) {
            if (tile.GetBurstIndex() != burst) continue;
            const auto& in = tile.GetTileIn();
            const size_t w = in.GetXSize();
            const size_t h = in.GetYSize();
            for (size_t band = 0; band < inputs.size(); ++band) {
                inputs[band]->Resize(w * h);
                const auto* base = device_ ? device_planes_.Get() : host_planes_.data();
                const auto* src = base + (4 * (burst % slots_) + band) * width_ * lines_ + in.GetXMin() +
                                  static_cast<size_t>(in.GetYMin() - burst * lines_) * width_;
                CHECK_CUDA_ERR(cudaMemcpy2DAsync(inputs[band]->Get(), w * sizeof(float), src, width_ * sizeof(float),
                                                 w * sizeof(float), h, device_ ? cudaMemcpyDeviceToDevice :
                                                 cudaMemcpyHostToDevice, ctx_.stream));
            }
            algorithm_.TileCalc(tile, ctx_);
            const size_t size = ctx_.d_tile_out.GetElemCount();
            CHECK_CUDA_ERR(cudaMemcpyAsync(ctx_.h_buffer.Get(), ctx_.d_tile_out.Get(), size * sizeof(float),
                                           cudaMemcpyDeviceToHost, ctx_.stream));
            CHECK_CUDA_ERR(cudaStreamSynchronize(ctx_.stream));
            writer_.WriteTile(tile.GetTileOut(), ctx_.h_buffer.Get(), size);
        }
    }

    bool device_;
    int width_, lines_, slots_;
    std::array<int, 2> next_{0, 1}, published_columns_{};
    bool cancelled_ = false;
    std::mutex mutex_, consumer_mutex_;
    std::condition_variable ready_;
    std::vector<float> host_planes_;
    cuda::DeviceBuffer<float> device_planes_;
    std::vector<coherence_cuda::CohTile> tiles_;
    coherence_cuda::CohCuda& algorithm_;
    coherence_cuda::GdalTileWriter& writer_;
    coherence_cuda::ThreadContext ctx_;
};
}  // namespace alus::coherenceestimationroutine
