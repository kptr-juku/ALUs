/** Experimental non-ETAD burst raster handoff. */
#pragma once

#include <cuda_runtime_api.h>

#include "shapes.h"

namespace alus::backgeocoding {

class BurstSink {
public:
    virtual ~BurstSink() = default;
    virtual bool DeviceResident() const = 0;
    /** Reference inputs are host arrays. Secondary inputs follow DeviceResident(), or are both null for no coverage. */
    virtual void Publish(Rectangle area, const float* reference_i, const float* reference_q,
                         const float* secondary_i, const float* secondary_q, cudaStream_t stream) = 0;
    virtual void Cancel() = 0;
};

}  // namespace alus::backgeocoding
