/** Experimental single-band radar mosaic. Strips become resident when their first IW starts. */
#pragma once

#include <algorithm>
#include <atomic>
#include <cstring>
#include <tuple>

#include "alus_log.h"
#include "cuda_ptr.h"
#include "gdal_util.h"
#include "tile.h"
#include "topsar_merge.h"

namespace alus::coherenceestimationroutine {

class CoherenceMosaic {
    using Copy = topsarmerge::TopsarMergeOperator::CoherenceCopy;
    int strip_width_;
    struct Strip {
        cuda::DeviceBuffer<float> gpu;
        std::vector<float> cpu;
        float* data = nullptr;
    };

public:
    CoherenceMosaic(int width, int height, bool device, int strip_width, std::vector<Copy> plan)
        : strip_width_(strip_width), width_(width), height_(height), device_(device),
          strips_((width + strip_width - 1) / strip_width) {
        auto key = [](const Copy& c) {
            return std::tie(c.swath, c.target_y, c.source.y, c.source.height, c.target_x);
        };
        std::sort(plan.begin(), plan.end(), [&](const Copy& a, const Copy& b) { return key(a) < key(b); });
        for (const auto& c : plan) {
            if (!copies_.empty()) {
                auto& p = copies_.back();
                if (p.swath == c.swath && p.target_y == c.target_y && p.source.y == c.source.y &&
                    p.source.height == c.source.height && p.target_x + p.source.width == c.target_x &&
                    p.source.x + p.source.width == c.source.x) {
                    p.source.width += c.source.width;
                    continue;
                }
            }
            copies_.push_back(c);
        }
        LOGI << "Mosaic " << width << "x" << height << ", " << copies_.size() << " contiguous rectangles";
    }

    void Prepare(int iw) {
        for (const auto& c : copies_) {
            if (c.swath != iw) continue;
            for (int i = c.target_x / strip_width_; i <= (c.target_x + c.source.width - 1) / strip_width_; ++i) {
                auto& strip = strips_.at(i);
                if (strip.data) continue;
                const size_t n = static_cast<size_t>(Pitch(i)) * height_;
                if (device_) {
                    strip.gpu.Resize(n);
                    strip.data = strip.gpu.Get();
                    CHECK_CUDA_ERR(cudaMemset(strip.data, 0, n * sizeof(float)));
                } else {
                    strip.cpu.resize(n);
                    strip.data = strip.cpu.data();
                }
            }
        }
        if (device_) CHECK_CUDA_ERR(cudaStreamSynchronize(nullptr));
    }

    void Publish(int iw, const Tile& tile, const float* device_tile, float* staging, cudaStream_t stream) {
        const int tx = tile.GetXMin(), ty = tile.GetYMin(), tw = tile.GetXSize(), th = tile.GetYSize();
        produced_ += static_cast<size_t>(tw) * th * sizeof(float);
        if (!device_) {
            CHECK_CUDA_ERR(cudaMemcpyAsync(staging, device_tile, static_cast<size_t>(tw) * th * sizeof(float),
                                           cudaMemcpyDeviceToHost, stream));
            CHECK_CUDA_ERR(cudaStreamSynchronize(stream));
        }
        for (const auto& c : copies_) {
            if (c.swath != iw) continue;
            const int y = std::max(ty, c.source.y);
            const int h = std::min(ty + th, c.source.y + c.source.height) - y;
            if (h <= 0) continue;
            const int end = std::min(tx + tw, c.source.x + c.source.width);
            for (int x = std::max(tx, c.source.x); x < end;) {
                const int mx = c.target_x + x - c.source.x;
                const int my = c.target_y + y - c.source.y;
                const int i = mx / strip_width_, pitch = Pitch(i);
                const int n = std::min(end - x, pitch - mx % strip_width_);
                auto* dst = strips_[i].data + static_cast<size_t>(my) * pitch + mx % strip_width_;
                const auto src = static_cast<size_t>(y - ty) * tw + x - tx;
                if (device_) {
                    CHECK_CUDA_ERR(cudaMemcpy2DAsync(dst, pitch * sizeof(float), device_tile + src,
                        tw * sizeof(float), n * sizeof(float), h, cudaMemcpyDeviceToDevice, stream));
                } else {
                    for (int j = 0; j < h; ++j) std::memcpy(dst + j * pitch, staging + src + j * tw, n * sizeof(float));
                }
                x += n;
            }
        }
    }

    void Read(Rectangle r, float* dst, cudaStream_t stream) {
        if (r.x < 0 || r.y < 0 || r.x + r.width > width_ || r.y + r.height > height_)
            throw std::out_of_range("TC requested data outside the radar mosaic");
        requested_ += static_cast<size_t>(r.width) * r.height * sizeof(float);
        for (int x = r.x; x < r.x + r.width;) {
            const int i = x / strip_width_, pitch = Pitch(i);
            const int n = std::min(r.x + r.width - x, pitch - x % strip_width_);
            auto* target = dst + (x - r.x);
            if (strips_[i].data) {
                const auto* src = strips_[i].data + static_cast<size_t>(r.y) * pitch + x % strip_width_;
                CHECK_CUDA_ERR(cudaMemcpy2DAsync(target, r.width * sizeof(float), src, pitch * sizeof(float),
                    n * sizeof(float), r.height, device_ ? cudaMemcpyDeviceToDevice : cudaMemcpyHostToDevice, stream));
            } else {
                CHECK_CUDA_ERR(cudaMemset2DAsync(target, r.width * sizeof(float), 0, n * sizeof(float), r.height, stream));
            }
            x += n;
        }
    }

    void Dump(const char* path) {
        auto* driver = GetGDALDriverManager()->GetDriverByName("GTiff");
        std::unique_ptr<GDALDataset, decltype(&GDALClose)> ds(
            driver->Create(path, width_, height_, 1, GDT_Float32, nullptr), GDALClose);
        CHECK_GDAL_PTR(ds.get());
        std::vector<float> staging;
        for (size_t i = 0; i < strips_.size(); ++i) {
            if (!strips_[i].data) continue;
            const int w = Pitch(i);
            auto* src = strips_[i].data;
            if (device_) {
                staging.resize(static_cast<size_t>(w) * height_);
                CHECK_CUDA_ERR(cudaMemcpy(staging.data(), src, staging.size() * sizeof(float), cudaMemcpyDeviceToHost));
                src = staging.data();
            }
            CHECK_GDAL_ERROR(ds->GetRasterBand(1)->RasterIO(GF_Write, i * strip_width_, 0, w, height_, src,
                                                            w, height_, GDT_Float32, 0, 0));
        }
    }
    void Report() const {
        LOGI << "Mosaic boundary bytes: coherence " << produced_.load() << ", TC " << requested_.load()
             << ", transport " << (device_ ? "device" : "host");
    }

private:
    int Pitch(int index) const { return std::min(strip_width_, width_ - index * strip_width_); }
    int width_, height_;
    bool device_;
    std::vector<Strip> strips_;
    std::vector<Copy> copies_;
    std::atomic<size_t> produced_{0}, requested_{0};
};
}  // namespace alus::coherenceestimationroutine
