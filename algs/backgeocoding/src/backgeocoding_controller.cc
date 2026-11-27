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

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <map>
#include <memory>
#include <stdexcept>
#include <string_view>
#include <thread>

#include "alus_log.h"
#include "backgeocoding_geometry.h"
#include "slave_pixpos_computation.h"
#include "cuda_util.h"
#include "dem_property.h"
#include "dem_type.h"
#include "pointer_holders.h"
#include "snap-core/core/datamodel/metadata_element.h"
#include "snap-core/core/util/product_utils.h"
#include "snap-engine-utilities/engine-utilities/datamodel/metadata/abstract_metadata.h"
#include "snap-engine-utilities/engine-utilities/gpf/stack_utils.h"
#include "tile_queue.h"

namespace alus::backgeocoding {
namespace {

std::string_view ReadEnvironment(const char* name) {
    const auto* value = std::getenv(name);
    return value == nullptr ? std::string_view{} : std::string_view{value};
}

/** Keep pool lifetime outside the worker threads, without changing the device's default pool. */
class PositionScratchPool {
public:
    ~PositionScratchPool() {
        if (pool_ != nullptr) {
            REPORT_WHEN_CUDA_ERR(cudaMemPoolDestroy(pool_));
        }
    }

    void Create(int device) {
        cudaMemPoolProps props{};
        props.allocType = cudaMemAllocationTypePinned;
        props.location = {cudaMemLocationTypeDevice, device};
        CHECK_CUDA_ERR(cudaMemPoolCreate(&pool_, &props));
        // Readbacks synchronize streams several times per tile; retain freed scratch until the swath ends.
        uint64_t release_threshold = std::numeric_limits<uint64_t>::max();
        CHECK_CUDA_ERR(cudaMemPoolSetAttribute(pool_, cudaMemPoolAttrReleaseThreshold, &release_threshold));
    }

    [[nodiscard]] cudaMemPool_t Get() const { return pool_; }

private:
    cudaMemPool_t pool_ = nullptr;
};

}  // namespace

BackgeocodingController::BackgeocodingController(std::shared_ptr<AlusFileReader<int16_t>> master_input_dataset,
                                                 std::shared_ptr<AlusFileReader<int16_t>> slave_input_dataset,
                                                 std::shared_ptr<AlusFileWriter<float>> output_dataset,
                                                 std::string_view master_metadata_file,
                                                 std::string_view slave_metadata_file)
    : beam_dimap_mode_(true),
      master_input_dataset_(std::move(master_input_dataset)),
      slave_input_dataset_(std::move(slave_input_dataset)),
      output_dataset_(std::move(output_dataset)),
      master_metadata_file_(master_metadata_file),
      slave_metadata_file_(slave_metadata_file) {}

BackgeocodingController::BackgeocodingController(std::shared_ptr<AlusFileReader<int16_t>> master_input_dataset,
                                                  std::shared_ptr<AlusFileReader<int16_t>> slave_input_dataset,
                                                  std::shared_ptr<AlusFileWriter<float>> output_dataset,
                                                  std::shared_ptr<snapengine::Product> master_product,
                                                  std::shared_ptr<snapengine::Product> slave_product,
                                                   std::shared_ptr<const s1sar::etad::PreparedPair> etad_pair)
    : master_input_dataset_(std::move(master_input_dataset)),
      slave_input_dataset_(std::move(slave_input_dataset)),
      output_dataset_(std::move(output_dataset)),
      master_product_(std::move(master_product)),
      slave_product_(std::move(slave_product)),
      etad_pair_(std::move(etad_pair)) {}

void BackgeocodingController::PrepareToCompute(const float* egm96_device_array, PointerArray dem_tiles,
                                               bool mask_out_area_without_elevation,
                                               const dem::Property* device_dem_properties,
                                               const std::vector<dem::Property>& dem_properties, dem::Type dem_type) {
    backgeocoding_ = std::make_unique<Backgeocoding>();
    backgeocoding_->SetElevationData(egm96_device_array, dem_tiles, mask_out_area_without_elevation,
                                     device_dem_properties, dem_properties, dem_type);
    if (beam_dimap_mode_) {
        backgeocoding_->PrepareToCompute(master_metadata_file_, slave_metadata_file_);
    } else {
        backgeocoding_->PrepareToCompute(master_product_, slave_product_);
    }
    if (etad_pair_ != nullptr) {
        etad_correction_ = std::make_unique<EtadCorrection>(*etad_pair_);
    }

    num_of_bursts_ = backgeocoding_->GetNrOfBursts();
    lines_per_burst_ = backgeocoding_->GetLinesPerBurst();
    samples_per_burst_ = backgeocoding_->GetSamplesPerBurst();
}

void BackgeocodingController::RegisterException(std::exception_ptr e) {
    if (burst_sink_) {
        burst_sink_->Cancel();
    }
    std::unique_lock lock(exception_mutex_);

    exceptions_.push_back(std::move(e));
    exceptions_thrown_++;
}

void BackgeocodingController::ReadMaster(Rectangle master_area, int16_t* i_tile, int16_t* q_tile) const {
    // find out if the band ordering is random or not. Then replace those numbers?
    std::map<int, int16_t*> bands;
    bands.insert({1, i_tile});
    bands.insert({2, q_tile});
    master_input_dataset_->ReadRectangle(master_area, bands);
}

PositionComputeResults BackgeocodingController::PositionCompute(int m_burst_index, int s_burst_index,
                                                                Rectangle target_area, double* device_x_points,
                                                                double* device_y_points, cudaStream_t stream,
                                                                cudaMemPool_t pool) {
    PositionComputeResults result;
    result.slave_area =
        backgeocoding_->PositionCompute(m_burst_index, s_burst_index, target_area, device_x_points, device_y_points,
                                       stream, pool);
    result.demod_size = CheckedPixelCount(result.slave_area);

    return result;
}

void BackgeocodingController::ReadSlave(Rectangle slave_area, int16_t* i_tile, int16_t* q_tile) const {
    // find out if the band ordering is random or not. Then replace those numbers?
    std::map<int, int16_t*> bands;
    bands.insert({1, i_tile});
    bands.insert({2, q_tile});
    slave_input_dataset_->ReadRectangle(slave_area, bands);
}

void BackgeocodingController::CoreCompute(const CoreComputeParams& params) const {
    backgeocoding_->CoreCompute(params);
}

void BackgeocodingController::ComputeEtad(int reference_burst_index, int secondary_burst_index, Rectangle target_area,
                                          const double* secondary_x, const double* secondary_y, float* output) const {
    if (etad_correction_ == nullptr) {
        throw std::logic_error("ETAD correction is not configured");
    }
    etad_correction_->Compute(reference_burst_index, secondary_burst_index, target_area, secondary_x, secondary_y,
                              output);
}

void BackgeocodingController::WriteOutputs(Rectangle output_area, float* i_master_results, float* q_master_results,
                                            float* i_slave_results, float* q_slave_results, float* etad_ifg) const {
    output_dataset_->WriteRectangle(i_master_results, output_area, 1);
    output_dataset_->WriteRectangle(q_master_results, output_area, 2);
    output_dataset_->WriteRectangle(i_slave_results, output_area, 3);
    output_dataset_->WriteRectangle(q_slave_results, output_area, 4);
    if (etad_pair_ != nullptr) {
        output_dataset_->WriteRectangle(etad_ifg, output_area, 5);
    }
}

void BackgeocodingController::DoWork() {
    WorkerParams params;
    exceptions_thrown_ = 0;
    const int slave_burst_offset = backgeocoding_->GetBurstOffset();

    const auto tiling = ReadEnvironment("ALUS_BACKGEOCODING_TILING");
    const auto worker_override = ReadEnvironment("ALUS_BACKGEOCODING_WORKERS");
    if (HasEtadCorrection() && (!tiling.empty() || !worker_override.empty())) {
        throw std::invalid_argument("Backgeocoding benchmark overrides are supported only without ETAD");
    }
    const auto schedule = ParseBackgeocodingSchedule(tiling, worker_override);
    const auto scratch_override = ReadEnvironment("ALUS_BACKGEOCODING_REUSE_SCRATCH");
    if (!scratch_override.empty() && scratch_override != "0" && scratch_override != "1") {
        throw std::invalid_argument("ALUS_BACKGEOCODING_REUSE_SCRATCH must be 0 or 1");
    }
    const bool reuse_scratch = scratch_override == "1";
    if (reuse_scratch && (schedule.full_burst || HasEtadCorrection())) {
        throw std::invalid_argument("Backgeocoding scratch reuse is being evaluated only for non-ETAD range tiles");
    }
    if (!scratch_override.empty()) {
        LOGI << "Backgeocoding worker scratch reuse: " << (reuse_scratch ? "enabled" : "disabled");
    }
    const auto count_override = ReadEnvironment("ALUS_BACKGEOCODING_DEVICE_TRIANGLE_COUNT");
    if (!count_override.empty() && count_override != "0" && count_override != "1") {
        throw std::invalid_argument("ALUS_BACKGEOCODING_DEVICE_TRIANGLE_COUNT must be 0 or 1");
    }
    const bool keep_count_on_device = count_override == "1";
    if (keep_count_on_device && (schedule.full_burst || HasEtadCorrection())) {
        throw std::invalid_argument("Device-side triangle count is being evaluated only for non-ETAD range tiles");
    }
    backgeocoding_->SetKeepTriangleCountOnDevice(keep_count_on_device);
    if (!count_override.empty()) {
        LOGI << "Backgeocoding triangle count: " << (keep_count_on_device ? "device-side" : "host readback");
    }
    const auto stream_override = ReadEnvironment("ALUS_BACKGEOCODING_WORKER_STREAMS");
    if (!stream_override.empty() && stream_override != "0" && stream_override != "1") {
        throw std::invalid_argument("ALUS_BACKGEOCODING_WORKER_STREAMS must be 0 or 1");
    }
    const bool use_worker_streams = stream_override == "1";
    if (use_worker_streams && (!reuse_scratch || keep_count_on_device)) {
        throw std::invalid_argument("Worker streams require scratch reuse and host triangle-count readback");
    }
    if (!stream_override.empty()) {
        LOGI << "Backgeocoding streams: " << (use_worker_streams ? "per worker" : "default");
    }
    int device = 0;
    if (use_worker_streams) {
        CHECK_CUDA_ERR(cudaGetDevice(&device));
        // Complete initialization of read-only device inputs before non-blocking streams use them.
        CHECK_CUDA_ERR(cudaStreamSynchronize(nullptr));
    }
    const auto allocator_override = ReadEnvironment("ALUS_BACKGEOCODING_POOLED_ALLOCATOR");
    if (!allocator_override.empty() && allocator_override != "0" && allocator_override != "1") {
        throw std::invalid_argument("ALUS_BACKGEOCODING_POOLED_ALLOCATOR must be 0 or 1");
    }
    PositionScratchPool position_pool;
    if (allocator_override == "1") {
        if (!use_worker_streams) {
            throw std::invalid_argument("The pooled position allocator requires per-worker streams");
        }
        int supported = 0;
        CHECK_CUDA_ERR(cudaDeviceGetAttribute(&supported, cudaDevAttrMemoryPoolsSupported, device));
        if (supported != 0) {
            position_pool.Create(device);
        } else {
            LOGW << "CUDA memory pools are unavailable on this device; using the legacy position allocator";
        }
    }
    const auto pool = position_pool.Get();
    if (!allocator_override.empty()) {
        LOGI << "Backgeocoding position allocator: " << (pool != nullptr ? "stream-ordered pool" : "legacy");
    }
    const auto pinned_override = ReadEnvironment("ALUS_BACKGEOCODING_PINNED_STAGING");
    if (!pinned_override.empty() && pinned_override != "0" && pinned_override != "1") {
        throw std::invalid_argument("ALUS_BACKGEOCODING_PINNED_STAGING must be 0 or 1");
    }
    const bool pinned_staging = pinned_override == "1";
    if (pinned_staging && !use_worker_streams) {
        throw std::invalid_argument("Pinned staging requires per-worker streams");
    }
    const auto column_override = ReadEnvironment("ALUS_BACKGEOCODING_POSITION_COLUMNS");
    if (!column_override.empty() && column_override != "0" && column_override != "1") {
        throw std::invalid_argument("ALUS_BACKGEOCODING_POSITION_COLUMNS must be 0 or 1");
    }
    if (column_override == "1" && !use_worker_streams) {
        throw std::invalid_argument("Contiguous positioning columns are being evaluated only with worker streams");
    }
    backgeocoding_->SetContiguousPositionColumns(column_override == "1");
    const auto ownership_override = ReadEnvironment("ALUS_BACKGEOCODING_DETERMINISTIC_EDGES");
    if (!ownership_override.empty() && ownership_override != "0" && ownership_override != "1") {
        throw std::invalid_argument("ALUS_BACKGEOCODING_DETERMINISTIC_EDGES must be 0 or 1");
    }
    backgeocoding_->SetDeterministicTriangleOwnership(ownership_override == "1");
    const bool profile_stages = ReadEnvironment("ALUS_BACKGEOCODING_PROFILE_STAGES") == "1";
    backgeocoding_->SetProfilePositionStages(profile_stages);
    if (profile_stages) {
        if (!use_worker_streams) {
            CHECK_CUDA_ERR(cudaGetDevice(&device));
        }
        LogPositioningLaunchLimits(device, column_override == "1");
    }
    const auto mesh = ReadEnvironment("ALUS_BACKGEOCODING_MESH");
    if (!mesh.empty() && mesh != "cpu" && mesh != "gpu") {
        throw std::invalid_argument("ALUS_BACKGEOCODING_MESH must be cpu or gpu");
    }
    if (mesh == "gpu" && (pool == nullptr || schedule.full_burst || HasEtadCorrection())) {
        throw std::invalid_argument("GPU mesh evaluation requires non-ETAD range tiles and pooled worker streams");
    }
    backgeocoding_->SetUseConstrainedMesh(mesh == "gpu");
    const auto elevation_coordinates = ReadEnvironment("ALUS_BACKGEOCODING_SKIP_UNUSED_ELEVATION_COORDINATES");
    if (!elevation_coordinates.empty() && elevation_coordinates != "0" && elevation_coordinates != "1") {
        throw std::invalid_argument("ALUS_BACKGEOCODING_SKIP_UNUSED_ELEVATION_COORDINATES must be 0 or 1");
    }
    if (elevation_coordinates == "1" && mesh != "gpu") {
        throw std::invalid_argument("Skipping unused elevation coordinates is being evaluated with the GPU mesh");
    }
    backgeocoding_->SetSkipUnusedElevationCoordinates(elevation_coordinates == "1");
    if (!mesh.empty()) {
        LOGI << "Backgeocoding mesh: " << (mesh == "gpu" ? "GPU cell-constrained" : "CPU global");
    }
    const auto pipeline_override = ReadEnvironment("ALUS_BACKGEOCODING_TILE_PIPELINE");
    if (!pipeline_override.empty() && pipeline_override != "0" && pipeline_override != "1") {
        throw std::invalid_argument("ALUS_BACKGEOCODING_TILE_PIPELINE must be 0 or 1");
    }
    const bool use_tile_pipeline = pipeline_override == "1";
    if (use_tile_pipeline && (!use_worker_streams || pool == nullptr || pinned_staging)) {
        throw std::invalid_argument("The tile pipeline requires worker streams and pooled scratch, without pinned staging");
    }
    int tile_width = BackgeocodingTileWidth(samples_per_burst_, lines_per_burst_, schedule.full_burst);
    const auto width_override = ReadEnvironment("ALUS_BACKGEOCODING_RANGE_WIDTH");
    if (!width_override.empty()) {
        const auto parsed = std::from_chars(width_override.data(), width_override.data() + width_override.size(),
                                            tile_width);
        if (parsed.ec != std::errc{} || parsed.ptr != width_override.data() + width_override.size() ||
            tile_width < 1 || tile_width > samples_per_burst_ || schedule.full_burst || HasEtadCorrection()) {
            throw std::invalid_argument("Invalid range width override");
        }
    }
    const auto share_positions = ReadEnvironment("ALUS_COH_SHARE_POSITIONS");
    if (!share_positions.empty() && share_positions != "0" && share_positions != "1") {
        throw std::invalid_argument("ALUS_COH_SHARE_POSITIONS must be 0 or 1");
    }
    if (share_positions == "1" && (mesh != "gpu" || elevation_coordinates != "1" || column_override == "1")) {
        throw std::invalid_argument("Position sharing requires the fast-unmasked GPU mesh and standard launch layout");
    }
    backgeocoding_->SetSharedPositionWidth(share_positions == "1" ? tile_width : 0);
    if (burst_sink_ && (!use_worker_streams || use_tile_pipeline || HasEtadCorrection())) {
        throw std::invalid_argument("Native transport requires non-ETAD worker streams and the tile worker path");
    }
    if (!tiling.empty() || !worker_override.empty()) {
        LOGI << "Backgeocoding benchmark schedule: " << (schedule.full_burst ? "burst" : "range")
             << ", tile width " << tile_width << ", workers " << schedule.workers;
    }

    std::vector<BackgeocodingController::BackgeocodingWorker> workers;
    std::vector<WorkerParams> pipeline_tiles;
    int worker_count = 0;
    params.index = 0;

    for (int burst_index = 0; burst_index < num_of_bursts_; burst_index++) {
        const int first_line_idx = burst_index * lines_per_burst_;

        for (int sample_index = 0; sample_index < samples_per_burst_;) {
            const int actual_width = std::min(tile_width, samples_per_burst_ - sample_index);
            params.index++;
            params.master_input_area = {sample_index, first_line_idx, actual_width, lines_per_burst_};
            params.slave_burst_index = burst_index + slave_burst_offset;
            params.master_burst_index = burst_index;
            worker_count++;
            if (use_tile_pipeline) {
                pipeline_tiles.push_back(params);
            } else {
                workers.emplace_back(params, this);
            }
            sample_index += actual_width;
        }
    }
    if (use_tile_pipeline) {
        RunTilePipeline(pipeline_tiles, schedule.workers, device, pool);
        return;
    }

    ThreadSafeTileQueue<BackgeocodingWorker> queue(std::move(workers));
    std::vector<std::thread> threads_vec;

    const int n_worker_threads = schedule.workers;
    threads_vec.reserve(n_worker_threads);

    for (int i = 0; i < n_worker_threads; i++) {
        threads_vec.emplace_back([this, &queue, reuse_scratch, use_worker_streams, device, pool, pinned_staging]() {
            BackgeocodingWorker::Scratch scratch;
            cudaStream_t stream = nullptr;
            try {
                if (use_worker_streams) {
                    CHECK_CUDA_ERR(cudaSetDevice(device));
                    CHECK_CUDA_ERR(cudaStreamCreateWithFlags(&stream, cudaStreamNonBlocking));
                }
                BackgeocodingWorker worker;
                while (queue.PopFront(worker)) {
                    worker.Work(reuse_scratch ? &scratch : nullptr, stream, pool, pinned_staging);
                }
            } catch (...) {
                RegisterException(std::current_exception());
            }
            if (stream != nullptr) {
                REPORT_WHEN_CUDA_ERR(cudaStreamSynchronize(stream));
                REPORT_WHEN_CUDA_ERR(cudaStreamDestroy(stream));
            }
        });
    }

    for (auto& thread : threads_vec) {
        thread.join();
    }
    LOGV << "Final block reached.";
    if (const auto errors = exceptions_thrown_.load(); errors != 0) {
        LOGW << "Backgeocoding had " << errors << " exceptions thrown. Passing on the first one.";
        std::rethrow_exception(exceptions_.at(0));
    }
}

void BackgeocodingController::Initialize() {
    if (master_product_ == nullptr || slave_product_ == nullptr) {
        LOGE << "master or slave product is null. Skipping backgeocoding initialization function.";
        return;
    }

    // do I need this?
    // checkSourceProductValidity();

    // for now, implemented in a different way.
    /*mSU = new Sentinel1Utils(masterProduct);
    mSubSwath = mSU.getSubSwath();
    mSU.computeDopplerRate();
    mSU.computeReferenceTime();

    for(Product product : sourceProduct) {
        if(product.equals(masterProduct))
            continue;
        slaveDataList.add(new SlaveData(product));
    }*/

    /*
    outputToFile("c:\\output\\mSensorPosition.dat", mSU.getOrbit().sensorPosition);
    outputToFile("c:\\output\\mSensorVelocity.dat", mSU.getOrbit().sensorVelocity);
    outputToFile("c:\\output\\sSensorPosition.dat", sSU.getOrbit().sensorPosition);
    outputToFile("c:\\output\\sSensorVelocity.dat", sSU.getOrbit().sensorVelocity);
    */

    s1tbx::Sentinel1Utils* master_utils = backgeocoding_->GetMasterUtils();

    std::vector<std::string> m_sub_swath_names = master_utils->GetSubSwathNames();
    // std::vector<std::string> m_polarizations = master_utils->GetPolarizations();

    // TODO(unknown): not checking any of that. Is it needed?
    /*for(SlaveData slaveData : slaveDataList) {
        final String[] sSubSwathNames = slaveData.sSU.getSubSwathNames();
        if (mSubSwathNames.length != 1 || sSubSwathNames.length != 1) {
            throw new OperatorException("Split product is expected.");
        }

        if (!mSubSwathNames[0].equals(sSubSwathNames[0])) {
            throw new OperatorException("Same sub-swath is expected.");
        }

        final String[] sPolarizations = slaveData.sSU.getPolarizations();
        if (!StringUtils.containsIgnoreCase(sPolarizations, mPolarizations[0])) {
            throw new OperatorException("Same polarization is expected.");
        }
    }*/

    // subSwathIndex = 1; // subSwathIndex is always 1 because of split product
    swath_index_str_ = m_sub_swath_names.at(0).substr(0, 3);

    // Currently only supported dem is srtm3
    // Currently only supports bilinear resampling
    /*if (externalDEMFile == null) {
        DEMFactory.checkIfDEMInstalled(demName);
    }

    DEMFactory.validateDEM(demName, masterProduct);

    selectedResampling = ResamplingFactory.createResampling(resamplingType);
    if(selectedResampling == null) {
        throw new OperatorException("Resampling method "+ resamplingType + " is invalid");
    }*/

    // TODO(unknown): implement this to create an output product.
    /*createTargetProduct();

    std::vector<std::string> masterProductBands;
    for (std::string bandName : master_product_->GetBandNames()) {
        if (master_product_->GetBand(bandName) instanceof VirtualBand) {
            continue;
        }
        masterProductBands.push_back(bandName + mst_suffix_);
    }

    StackUtils.saveMasterProductBandNames(targetProduct,
                                          masterProductBands.toArray(new String[masterProductBands.size()]));
    StackUtils.saveSlaveProductNames(sourceProduct, targetProduct,
                                     masterProduct, targetBandToSlaveBandMap);

    updateTargetProductMetadata();

    final Band masterBandI = getBand(masterProduct, "i_", swathIndexStr, mSU.getPolarizations()[0]);
    if(masterBandI != null && masterBandI.isNoDataValueUsed()) {
        noDataValue = masterBandI.getNoDataValue();
    }*/
}

void BackgeocodingController::CopySlaveMetadata(std::shared_ptr<snapengine::Product>& slaveProduct) {
    std::shared_ptr<snapengine::MetadataElement> target_slave_metadata_root =
        snapengine::AbstractMetadata::GetSlaveMetadata(target_product_->GetMetadataRoot());
    std::shared_ptr<snapengine::MetadataElement> slv_abs_metadata =
        snapengine::AbstractMetadata::GetAbstractedMetadata(slaveProduct);
    if (slv_abs_metadata != nullptr) {
        std::string time_stamp = snapengine::StackUtils::CreateBandTimeStamp(slaveProduct);
        LOGV << "backgeocoding made a timestamp" << time_stamp;
        std::shared_ptr<snapengine::MetadataElement> target_slave_metadata =
            std::make_shared<snapengine::MetadataElement>(slaveProduct->GetName() + time_stamp);
        target_slave_metadata_root->AddElement(target_slave_metadata);
        snapengine::ProductUtils::CopyMetadata(slv_abs_metadata, target_slave_metadata);
    }
}

/**
 * Update target product metadata.
 */
void BackgeocodingController::UpdateTargetProductMetadata() {
    std::shared_ptr<snapengine::MetadataElement> abs_tgt =
        snapengine::AbstractMetadata::GetAbstractedMetadata(target_product_);
    snapengine::AbstractMetadata::SetAttribute(abs_tgt, snapengine::AbstractMetadata::COREGISTERED_STACK, 1);

    // TODO(unknown): not entirely sure if needed
    /*std::shared_ptr<snapengine::MetadataElement> inputElem = ProductInformation::GetInputProducts(target_product_);
    for(SlaveData slaveData : slaveDataList) {
        std::shared_ptr<snapengine::MetadataElement> slvInputElem =
    ProductInformation.getInputProducts(slaveData.slaveProduct); final MetadataAttribute[] slvInputProductAttrbList =
    slvInputElem.getAttributes(); for (MetadataAttribute attrib : slvInputProductAttrbList) {
            std::shared_ptr<snapengine::MetadataElement> inputAttrb = AbstractMetadata.addAbstractedAttribute(
                inputElem, "InputProduct", ProductData.TYPE_ASCII, "", "");
            inputAttrb.getData().setElems(attrib.getData().getElemString());
        }
    }*/

    // TODO(unknown): not sure if anything gets hurt by this.
    // CreateStackOp.getBaselines(sourceProduct, target_product_);
}
}  // namespace alus::backgeocoding
