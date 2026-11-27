/** @file Experimental bounded, event-driven backgeocoding tile scheduler. */
#include "backgeocoding_controller.h"

#include <algorithm>
#include <chrono>
#include <condition_variable>
#include <deque>
#include <future>

#include "backgeocoding_geometry.h"
#include "cuda_copies.h"

namespace alus::backgeocoding {
namespace {

/** Execute one stage's jobs; held futures carry errors back to the scheduler. */
class StageLane {
public:
    explicit StageLane(int count) {
        try {
            threads_.reserve(count);
            for (int i = 0; i < count; ++i) {
                threads_.emplace_back([this] { Run(); });
            }
        } catch (...) {
            Stop();
            throw;
        }
    }

    ~StageLane() { Stop(); }
    StageLane(const StageLane&) = delete;
    StageLane& operator=(const StageLane&) = delete;

    template <typename F>
    std::future<void> Submit(F&& work) {
        std::packaged_task<void()> task(std::forward<F>(work));
        auto result = task.get_future();
        {
            std::lock_guard lock(mutex_);
            jobs_.push_back(std::move(task));
        }
        ready_.notify_one();
        return result;
    }

private:
    void Stop() {
        {
            std::lock_guard lock(mutex_);
            stopping_ = true;
        }
        ready_.notify_all();
        for (auto& thread : threads_) {
            thread.join();
        }
    }

    void Run() {
        for (;;) {
            std::packaged_task<void()> task;
            {
                std::unique_lock lock(mutex_);
                ready_.wait(lock, [this] { return stopping_ || !jobs_.empty(); });
                if (jobs_.empty()) {
                    return;
                }
                task = std::move(jobs_.front());
                jobs_.pop_front();
            }
            task();
        }
    }

    std::mutex mutex_;
    std::condition_variable ready_;
    std::deque<std::packaged_task<void()>> jobs_;
    std::vector<std::thread> threads_;
    bool stopping_ = false;
};

template <typename T>
void Prepare(cuda::CudaPtr<T>& buffer, size_t size) {
    if (buffer.Get() == nullptr) {
        buffer = cuda::CudaPtr<T>(size);
    } else {
        buffer.Resize(size);
    }
}

}  // namespace

void BackgeocodingController::RunTilePipeline(const std::vector<WorkerParams>& tiles, int slot_count, int device,
                                              cudaMemPool_t pool) {
    using namespace std::chrono_literals;
    enum class Stage { IDLE, REFERENCE_READ, POSITION, SECONDARY_READ, GPU, WRITE };
    struct Slot {
        WorkerParams tile{};
        BackgeocodingWorker::Scratch buffers;
        cudaStream_t stream = nullptr;
        cudaEvent_t complete = nullptr;
        Stage stage = Stage::IDLE;
        size_t pixels = 0;
        PositionComputeResults position{};
        std::future<void> task;
        ~Slot() {
            if (stream != nullptr) {
                REPORT_WHEN_CUDA_ERR(cudaStreamSynchronize(stream));
            }
            if (complete != nullptr) {
                REPORT_WHEN_CUDA_ERR(cudaEventDestroy(complete));
            }
            if (stream != nullptr) {
                REPORT_WHEN_CUDA_ERR(cudaStreamDestroy(stream));
            }
        }
    };

    // On error the lanes drain and join before any referenced slot is destroyed.
    std::vector<Slot> slots(slot_count);
    for (auto& slot : slots) {
        CHECK_CUDA_ERR(cudaStreamCreateWithFlags(&slot.stream, cudaStreamNonBlocking));
        CHECK_CUDA_ERR(cudaEventCreateWithFlags(&slot.complete, cudaEventDisableTiming));
    }
    StageLane reference_io(1), secondary_io(1), output_io(1), geometry(std::min(slot_count, 3));

    const auto write = [&](Slot& slot) {
        slot.stage = Stage::WRITE;
        slot.task = output_io.Submit([this, &slot] {
            auto& b = slot.buffers;
            WriteOutputs(slot.tile.master_input_area, b.reference_output_i.data(), b.reference_output_q.data(),
                         b.secondary_output_i.data(), b.secondary_output_q.data(), nullptr);
        });
    };
    const auto submit_gpu = [this](Slot& slot) {
        auto& b = slot.buffers;
        const auto secondary_pixels = slot.position.demod_size;
        Prepare(b.device_secondary_i, secondary_pixels);
        Prepare(b.device_secondary_q, secondary_pixels);
        Prepare(b.demod_i, secondary_pixels);
        Prepare(b.demod_q, secondary_pixels);
        Prepare(b.demod_phase, secondary_pixels);
        Prepare(b.device_output_i, slot.pixels);
        Prepare(b.device_output_q, slot.pixels);
        b.secondary_output_i.resize(slot.pixels);
        b.secondary_output_q.resize(slot.pixels);
        cuda::CopyOnStream(b.device_secondary_i.Get(), b.secondary_i.data(), secondary_pixels * sizeof(int16_t),
                           cudaMemcpyHostToDevice, slot.stream);
        cuda::CopyOnStream(b.device_secondary_q.Get(), b.secondary_q.data(), secondary_pixels * sizeof(int16_t),
                           cudaMemcpyHostToDevice, slot.stream);

        CoreComputeParams params{};
        params.slave_rectangle = slot.position.slave_area;
        params.s_burst_index = slot.tile.slave_burst_index;
        params.target_area = slot.tile.master_input_area;
        params.device_slave_i = b.device_secondary_i.Get();
        params.device_slave_q = b.device_secondary_q.Get();
        params.device_demod_i = b.demod_i.Get();
        params.device_demod_q = b.demod_q.Get();
        params.device_demod_phase = b.demod_phase.Get();
        params.device_x_points = b.device_range.Get();
        params.device_y_points = b.device_azimuth.Get();
        params.device_i_results = b.device_output_i.Get();
        params.device_q_results = b.device_output_q.Get();
        params.stream = slot.stream;
        CoreCompute(params);
        cuda::CopyOnStream(b.secondary_output_i.data(), b.device_output_i.Get(), slot.pixels * sizeof(float),
                           cudaMemcpyDeviceToHost, slot.stream);
        cuda::CopyOnStream(b.secondary_output_q.data(), b.device_output_q.Get(), slot.pixels * sizeof(float),
                           cudaMemcpyDeviceToHost, slot.stream);
        CHECK_CUDA_ERR(cudaEventRecord(slot.complete, slot.stream));
        slot.stage = Stage::GPU;
    };

    size_t next = 0;
    size_t completed = 0;
    while (completed < tiles.size()) {
        bool advanced = false;
        for (auto& slot : slots) {
            if (slot.stage == Stage::IDLE) {
                if (next < tiles.size()) {
                    slot.tile = tiles[next++];
                    slot.pixels = CheckedPixelCount(slot.tile.master_input_area);
                    slot.stage = Stage::REFERENCE_READ;
                    slot.task = reference_io.Submit([this, &slot] {
                        auto& b = slot.buffers;
                        b.reference_i.resize(slot.pixels);
                        b.reference_q.resize(slot.pixels);
                        ReadMaster(slot.tile.master_input_area, b.reference_i.data(), b.reference_q.data());
                        b.reference_output_i.assign(b.reference_i.begin(), b.reference_i.end());
                        b.reference_output_q.assign(b.reference_q.begin(), b.reference_q.end());
                    });
                    advanced = true;
                }
                continue;
            }
            if (slot.stage == Stage::GPU) {
                const auto ready = cudaEventQuery(slot.complete);
                if (ready == cudaErrorNotReady) {
                    continue;
                }
                CHECK_CUDA_ERR(ready);
                write(slot);
                advanced = true;
                continue;
            }
            if (slot.task.wait_for(0s) != std::future_status::ready) {
                continue;
            }
            slot.task.get();
            advanced = true;
            switch (slot.stage) {
                case Stage::REFERENCE_READ:
                    slot.stage = Stage::POSITION;
                    slot.task = geometry.Submit([this, &slot, device, pool] {
                        CHECK_CUDA_ERR(cudaSetDevice(device));
                        auto& b = slot.buffers;
                        Prepare(b.device_range, slot.pixels);
                        Prepare(b.device_azimuth, slot.pixels);
                        slot.position =
                            PositionCompute(slot.tile.master_burst_index, slot.tile.slave_burst_index,
                                            slot.tile.master_input_area, b.device_range.Get(),
                                            b.device_azimuth.Get(), slot.stream, pool);
                    });
                    break;
                case Stage::POSITION:
                    if (slot.position.demod_size == 0) {
                        slot.buffers.secondary_output_i.assign(slot.pixels, output_no_data_value_);
                        slot.buffers.secondary_output_q.assign(slot.pixels, output_no_data_value_);
                        write(slot);
                    } else {
                        slot.stage = Stage::SECONDARY_READ;
                        slot.task = secondary_io.Submit([this, &slot] {
                            auto& b = slot.buffers;
                            b.secondary_i.resize(slot.position.demod_size);
                            b.secondary_q.resize(slot.position.demod_size);
                            ReadSlave(slot.position.slave_area, b.secondary_i.data(), b.secondary_q.data());
                        });
                    }
                    break;
                case Stage::SECONDARY_READ:
                    submit_gpu(slot);
                    break;
                case Stage::WRITE:
                    slot.stage = Stage::IDLE;
                    ++completed;
                    break;
                default:
                    throw std::logic_error("Unexpected backgeocoding tile stage");
            }
        }
        if (!advanced) {
            std::this_thread::sleep_for(100us);
        }
    }
}

}  // namespace alus::backgeocoding
