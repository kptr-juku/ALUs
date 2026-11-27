/** @file Short-lived CUDA scratch backed by either the legacy allocator or a stream-ordered pool. */
#pragma once

#include <cstddef>

#include <cuda_runtime.h>

#include "cuda_util.h"

namespace alus::cuda {

/** Own a device buffer whose uses and release are ordered on the supplied stream when pooled. */
template <typename T>
class ScratchBuffer {
public:
    ScratchBuffer(size_t count, cudaStream_t stream, cudaMemPool_t pool) : stream_(stream), pool_(pool) {
        if (pool_ == nullptr) {
            CHECK_CUDA_ERR(cudaMalloc(&data_, count * sizeof(T)));
        } else {
            CHECK_CUDA_ERR(cudaMallocFromPoolAsync(&data_, count * sizeof(T), pool_, stream_));
        }
    }

    ~ScratchBuffer() { REPORT_WHEN_CUDA_ERR(Free()); }
    ScratchBuffer(const ScratchBuffer&) = delete;
    ScratchBuffer& operator=(const ScratchBuffer&) = delete;

    [[nodiscard]] T* Get() const { return data_; }
    void Release() { CHECK_CUDA_ERR(Free()); }

private:
    cudaError_t Free() {
        if (data_ == nullptr) {
            return cudaSuccess;
        }
        const auto result = pool_ == nullptr ? cudaFree(data_) : cudaFreeAsync(data_, stream_);
        if (result == cudaSuccess) {
            data_ = nullptr;
        }
        return result;
    }

    cudaStream_t stream_;
    cudaMemPool_t pool_;
    T* data_ = nullptr;
};

}  // namespace alus::cuda
