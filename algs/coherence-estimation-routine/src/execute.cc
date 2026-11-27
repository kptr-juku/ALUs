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

#include "execute.h"

#include <algorithm>
#include <filesystem>
#include <future>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iterator>
#include <limits>
#include <memory>
#include <optional>
#include <sstream>
#include <string>

#include <boost/algorithm/string/join.hpp>

#include "abstract_metadata.h"
#include "algorithm_exception.h"
#include "alus_log.h"
#include "aoi_burst_extract.h"
#include "backgeocoding_geometry.h"
#include "coh_tiles_generator.h"
#include "coh_window.h"
#include "coherence_calc_cuda.h"
#include "coherence_burst_sink.h"
#include "coherence_mosaic.h"
#include "coregistration_controller.h"
#include "cuda_algorithm_runner.h"
#include "dem_assistant.h"
#include "etad_preparation.h"
#include "gdal_image_reader.h"
#include "gdal_image_writer.h"
#include "gdal_management.h"
#include "gdal_tile_writer.h"
#include "gdal_util.h"
#include "meta_data.h"
#include "metadata_record.h"
#include "product.h"
#include "s1tbx-io/sentinel1/sentinel1_product_reader_plug_in.h"
#include "sentinel1_etad_product.h"
#include "slc_metadata.h"
#include "snap-core/core/util/alus_utils.h"
#include "snap-core/core/util/system_utils.h"
#include "terrain_correction.h"
#include "terrain_correction_metadata.h"
#include "timeline_dataset_metadata.h"
#include "topsar_deburst_op.h"
#include "topsar_merge.h"
#include "topsar_split.h"

namespace {
constexpr size_t GPU_DEVICE_TIMEOUT_SECONDS{10};
constexpr size_t GDAL_CACHE_SIZE{static_cast<size_t>(10e9)};  // full merge with 3 swaths
constexpr size_t FULL_SUBSWATH_BURST_INDEX_START{alus::topsarsplit::TopsarSplit::BURST_INDEX_OFFSET};
constexpr size_t FULL_SUBSWATH_BURST_INDEX_END{9999};

struct TimelineDataset {
    std::filesystem::path path;
    boost::posix_time::ptime date_time;
    std::string orbit_source;
    std::vector<std::string> swath_selection;
    std::vector<std::shared_ptr<alus::topsarsplit::TopsarSplit>> splits;
};

/** Log a small pre-deburst neighborhood at an optional terrain-correction source location. */
void TraceRadarNeighborhood(const std::string& swath, const alus::s1tbx::SubSwathInfo& info,
                            const std::vector<GDALDataset*>& coreg, GDALDataset* coherence) {
    const auto* setting = std::getenv("ALUS_COH_TRACE_RADAR");
    if (setting == nullptr) {
        return;
    }
    double slant_metres, azimuth_days;
    char separator;
    std::istringstream input(setting);
    if (!(input >> slant_metres >> separator >> azimuth_days) || separator != ',' ||
        !std::isfinite(slant_metres) || !std::isfinite(azimuth_days)) {
        throw std::invalid_argument("ALUS_COH_TRACE_RADAR must be slant_metres,azimuth_days_since_2000");
    }
    input >> std::ws;
    if (!input.eof()) {
        throw std::invalid_argument("Unexpected trailing text in ALUS_COH_TRACE_RADAR");
    }
    constexpr double LIGHT_SPEED = 299792458.0;
    constexpr double SECONDS_PER_DAY = 86400.0;
    const double range_sample = (slant_metres - info.slr_time_to_first_pixel_ * LIGHT_SPEED) /
                                info.range_pixel_spacing_;
    if (range_sample < 0 || range_sample >= info.samples_per_burst_) {
        return;
    }
    const double azimuth_seconds = azimuth_days * SECONDS_PER_DAY;
    const int tile_width = alus::backgeocoding::BackgeocodingTileWidth(info.samples_per_burst_,
                                                                    info.lines_per_burst_, false);
    for (int burst = 0; burst < info.num_of_bursts_; ++burst) {
        const double burst_line = (azimuth_seconds - info.burst_first_line_time_.at(burst)) /
                                  info.azimuth_time_interval_;
        if (burst_line < 0 || burst_line >= info.lines_per_burst_) {
            continue;
        }
        const int col = static_cast<int>(std::round(range_sample));
        const int row = burst * info.lines_per_burst_ + static_cast<int>(std::round(burst_line));
        const int x0 = std::max(0, col - 8);
        const int x1 = std::min(coherence->GetRasterXSize(), col + 9);
        const int y0 = std::max(burst * info.lines_per_burst_, row - 3);
        const int y1 = std::min(coherence->GetRasterYSize(), std::min((burst + 1) * info.lines_per_burst_, row + 4));
        const int width = x1 - x0;
        const int height = y1 - y0;
        if (width <= 0 || height <= 0) {
            continue;
        }
        const auto read = [&](GDALDataset* dataset) {
            std::vector<float> data(static_cast<size_t>(width) * height);
            CHECK_GDAL_ERROR(dataset->GetRasterBand(1)->RasterIO(GF_Read, x0, y0, width, height, data.data(),
                                                               width, height, GDT_Float32, 0, 0));
            return data;
        };
        const auto secondary_i = read(coreg.at(2));
        const auto secondary_q = read(coreg.at(3));
        const auto values = read(coherence);
        std::ostringstream trace;
        trace << std::setprecision(10) << "Radar neighborhood: " << swath << " burst=" << burst + 1
              << " burst_line=" << burst_line << " range=" << range_sample << " range_tile_width=" << tile_width
              << " range_tile_offset=" << col % tile_width << " window=" << x0 << ',' << y0 << ',' << width << ','
              << height << " samples(x,y,secondary_i,secondary_q,coherence)=";
        for (int j = 0; j < height; ++j) {
            for (int i = 0; i < width; ++i) {
                const size_t offset = static_cast<size_t>(j) * width + i;
                trace << '(' << x0 + i << ',' << y0 + j << ',' << secondary_i[offset] << ',' << secondary_q[offset]
                      << ',' << values[offset] << ')';
            }
        }
        LOGI << trace.str();
    }
}
}  // namespace

namespace alus::coherenceestimationroutine {

Execute::Execute(Parameters params, const std::vector<std::string>& dem_files)
    : params_{std::move(params)}, dem_files_{dem_files} {
    alus::gdalmanagement::Initialize();
    alus::gdalmanagement::SetCacheMax(GDAL_CACHE_SIZE);
    params_.aoi = ConditionAoi(params_.aoi);
}

void Execute::CalcSingleCoherence(const std::vector<std::shared_ptr<alus::topsarsplit::TopsarSplit>>& reference_splits,
                                  const std::vector<std::shared_ptr<alus::topsarsplit::TopsarSplit>>& secondary_splits,
                                  const std::vector<std::string>& reference_swath_selection,
                                  const std::vector<std::string>& secondary_swath_selection,
                                  const std::string& reference_name, dem::Assistant* dem_assistant) {
    std::string result_stem{};
    std::string predefined_end_result_name{};
    std::string output_folder{};

    const std::string polarisation_upper = boost::algorithm::to_upper_copy(params_.polarisation);

    if (std::filesystem::is_directory(std::filesystem::path(params_.output))) {
        // For example "/tmp/" is given. Result would be "/tmp/MAIN_SCENE_ID_Orb_Split_Stack_Coh_TC.tif"
        output_folder = params_.output + "/";
        result_stem = reference_name;
    } else {
        output_folder = std::filesystem::path(params_.output).parent_path().string() + "/";
        predefined_end_result_name = params_.output;
        result_stem = std::filesystem::path(params_.output).stem().string();
    }

    std::vector<std::shared_ptr<snapengine::Product>> deb_products;
    std::vector<std::string> processed_swaths;
    const auto* d_elevation_tiles = dem_assistant->GetElevationManager()->GetBuffers();
    const size_t elevation_tiles_length = dem_assistant->GetElevationManager()->GetTileCount();
    const auto* d_elevation_tiles_prop = dem_assistant->GetElevationManager()->GetProperties();
    const auto& elevation_tiles_host_prop = dem_assistant->GetElevationManager()->GetPropertiesValue();
    const auto elevation_tile_type = dem_assistant->GetType();
    const auto* d_egm96_values = dem_assistant->GetEgm96Manager()->GetDeviceValues();

    const bool apply_etad = !params_.etad_reference.empty();
    const char* mosaic_setting = std::getenv("ALUS_COH_MOSAIC");
    const std::string_view mosaic_mode = mosaic_setting ? mosaic_setting : "legacy";
    if (mosaic_mode != "legacy" && mosaic_mode != "host" && mosaic_mode != "device")
        throw std::invalid_argument("ALUS_COH_MOSAIC must be legacy, host or device");
    std::unique_ptr<CoherenceMosaic> mosaic;
    std::shared_ptr<snapengine::Product> mosaic_target;
    std::unique_ptr<GDALDataset, decltype(&GDALClose)> mosaic_descriptor(nullptr, GDALClose);
    if (mosaic_mode != "legacy") {
        if (apply_etad || params_.wif || reference_swath_selection != std::vector<std::string>{"IW1","IW2","IW3"} ||
            secondary_swath_selection != reference_swath_selection || std::getenv("ALUS_COH_TRACE_RADAR") ||
            std::getenv("ALUS_TC_TRACE_PIXEL"))
            throw std::invalid_argument("Mosaic trial expects three common IWs, no ETAD, per-pixel traces or --wif");
        std::vector<std::pair<std::vector<int>, std::vector<int>>> axes;
        for (size_t i = 0; i < reference_splits.size(); ++i) {
            auto deb = s1tbx::TOPSARDeburstOp::CreateTOPSARDeburstOp(reference_splits[i]->GetTargetProduct());
            auto target = deb->GetTargetProduct();
            for (const auto& band : target->GetBands()) target->RemoveBand(band);
            target->AddBand("coh_" + reference_swath_selection[i] + "_" + polarisation_upper,
                            snapengine::ProductData::TYPE_FLOAT32);
            axes.push_back(deb->CoherenceSourceAxes());
            deb_products.push_back(target);
        }
        topsarmerge::TopsarMergeOperator merge(deb_products, std::vector<std::string>(3, polarisation_upper),
                                               256, 256, output_folder + result_stem + "_mrg");
        mosaic_target = merge.GetTargetProduct();
        const int w = mosaic_target->GetSceneRasterWidth(), h = mosaic_target->GetSceneRasterHeight();
        const char* strip_setting = std::getenv("ALUS_COH_MOSAIC_STRIP");
        const int strip_width = strip_setting ? std::stoi(strip_setting) : 2048;
        if (strip_width < 1 || strip_width > w) throw std::invalid_argument("Invalid mosaic strip width");
        mosaic = std::make_unique<CoherenceMosaic>(w, h, mosaic_mode == "device", strip_width,
                                                  merge.PlanCoherenceCopies(axes));
        // Only dimensions and band metadata are consumed by TC when the raster reader is supplied.
        mosaic_descriptor.reset(GetGDALDriverManager()->GetDriverByName("VRT")->Create("", w, h, 1, GDT_Float32, nullptr));
        CHECK_GDAL_PTR(mosaic_descriptor.get());
        // The original unlabeled GDAL MEM band returns zero when TC requests its numeric background.
        CHECK_GDAL_ERROR(mosaic_descriptor->GetRasterBand(1)->SetNoDataValue(0));
    }
    std::optional<s1sar::etad::Sentinel1EtadProduct> reference_etad;
    std::optional<s1sar::etad::Sentinel1EtadProduct> secondary_etad;
    if (apply_etad) {
        reference_etad.emplace(s1sar::etad::Sentinel1EtadProduct::Open(params_.etad_reference));
        secondary_etad.emplace(s1sar::etad::Sentinel1EtadProduct::Open(params_.etad_secondary));
        metadata_.AddWhenMissing(common::metadata::sentinel1::ETAD_CORRECTION_APPLIED, "1");
        metadata_.AddWhenMissing(common::metadata::sentinel1::ETAD_GEOMETRY_APPLIED, "0");
        metadata_.AddWhenMissing(common::metadata::sentinel1::ETAD_PHASE_APPLIED, "1");
        metadata_.AddWhenMissing(common::metadata::sentinel1::ETAD_AZIMUTH_APPLIED, "0");
        metadata_.AddWhenMissing(common::metadata::sentinel1::ETAD_CORRECTION_FLAG, "1");
        metadata_.AddWhenMissing(common::metadata::sentinel1::ETAD_PRODUCT_REFERENCE, reference_etad->GetName());
        metadata_.AddWhenMissing(common::metadata::sentinel1::ETAD_PRODUCT_SECONDARY, secondary_etad->GetName());
    }

    for (size_t reference_index = 0; reference_index < reference_splits.size(); reference_index++) {
        const auto& reference_swath = reference_swath_selection.at(reference_index);
        const auto secondary_swath =
            std::find(secondary_swath_selection.begin(), secondary_swath_selection.end(), reference_swath);
        if (secondary_swath == secondary_swath_selection.end()) {
            LOGW << "Skipping reference swath, no coverage in secondary " << reference_swath;
            continue;
        }
        const auto secondary_index =
            static_cast<size_t>(std::distance(secondary_swath_selection.begin(), secondary_swath));
        const std::string& swath = reference_swath;
        processed_swaths.push_back(swath);
        std::shared_ptr<snapengine::Product> main_product{};
        std::shared_ptr<snapengine::Product> secondary_product{};

        std::string cor_output_file = output_folder + result_stem + "_";
        if (reference_swath_selection.size() > 1U) {
            cor_output_file += swath + "_";
        }
        cor_output_file += apply_etad ? "Orb_etad_Stack" : "Orb_Stack";

        const char* setting = std::getenv("ALUS_COH_TRANSPORT");
        const std::string_view transport = setting ? setting : "gdal";
        if (transport != "gdal" && transport != "host" && transport != "device") {
            throw std::invalid_argument("ALUS_COH_TRANSPORT must be gdal, host or device");
        }
        const bool native = transport != "gdal";
        if (native && mosaic) throw std::invalid_argument("Mosaic trials use GDAL coregistration transport");
        if (native && (apply_etad || params_.wif || std::getenv("ALUS_COH_TRACE_RADAR"))) {
            throw std::invalid_argument("Native transport prototype requires non-ETAD processing without raster dumps");
        }
        std::optional<coregistration::Coregistration> coreg(std::in_place);
        auto produce = [&] {
            coreg->DoWork(d_egm96_values, {d_elevation_tiles, elevation_tiles_length},
                         params_.mask_out_area_without_elevation, d_elevation_tiles_prop, elevation_tiles_host_prop,
                         elevation_tile_type);
        };
        std::vector<GDALDataset*> coreg_output_datasets;
        {
            const auto coreg_start = std::chrono::steady_clock::now();

            std::shared_ptr<const s1sar::etad::PreparedPair> etad_pair;
            if (apply_etad) {
                const auto& reference_split = reference_splits.at(reference_index);
                const auto& secondary_split = secondary_splits.at(secondary_index);
                const auto reference_slc =
                    s1sar::slc::ReadMetadata(params_.input_reference, swath, params_.polarisation);
                const auto secondary_slc =
                    s1sar::slc::ReadMetadata(params_.input_secondary, swath, params_.polarisation);
                const s1sar::etad::BurstSelection reference_selection{
                    reference_split->GetFirstBurstIndex() - topsarsplit::TopsarSplit::BURST_INDEX_OFFSET,
                    reference_split->GetLastBurstIndex() - reference_split->GetFirstBurstIndex() + 1,
                };
                const s1sar::etad::BurstSelection secondary_selection{
                    secondary_split->GetFirstBurstIndex() - topsarsplit::TopsarSplit::BURST_INDEX_OFFSET,
                    secondary_split->GetLastBurstIndex() - secondary_split->GetFirstBurstIndex() + 1,
                };
                auto prepared_pair = std::make_shared<s1sar::etad::PreparedPair>();
                prepared_pair->reference = std::make_shared<s1sar::etad::PreparedAcquisition>(
                    s1sar::etad::PrepareInSar(reference_slc, reference_selection, reference_etad.value()));
                prepared_pair->secondary = std::make_shared<s1sar::etad::PreparedAcquisition>(
                    s1sar::etad::PrepareInSar(secondary_slc, secondary_selection, secondary_etad.value()));
                etad_pair = std::move(prepared_pair);
            }

            coreg->Initialize(reference_splits.at(reference_index), secondary_splits.at(secondary_index), etad_pair,
                             native);

            if (!native) produce();
            main_product = coreg->GetReferenceProduct();
            secondary_product = coreg->GetSecondaryProduct();
            if (!native) {
                auto coreg_target_dataset = coreg->GetTargetDataset();
                coreg_output_datasets = coreg_target_dataset->GetDataset();
                coreg_target_dataset->ReleaseDataset();
            }
            LOGI << "S-1 TOPS Coregistration done - "
                 << std::chrono::duration_cast<std::chrono::milliseconds>(
                        (std::chrono::steady_clock::now() - coreg_start))
                        .count()
                 << "ms";
            metadata_.AddWhenMissing(common::metadata::sentinel1::BACKGEOCODING_NO_ELEVATION_MASK,
                                     common::metadata::CreateBooleanValue(params_.mask_out_area_without_elevation));
            if (params_.wif) {
                LOGI << "Coregstration output base @ " << cor_output_file;
                GeoTiffWriteFile(coreg_output_datasets.at(0), cor_output_file + "_mst_I");
                GeoTiffWriteFile(coreg_output_datasets.at(1), cor_output_file + "_mst_Q");
                GeoTiffWriteFile(coreg_output_datasets.at(2), cor_output_file + "_slave_I");
                GeoTiffWriteFile(coreg_output_datasets.at(3), cor_output_file + "_slave_Q");
                if (apply_etad) {
                    auto* etad_dataset = coreg_output_datasets.at(4);
                    auto* etad_band = etad_dataset->GetRasterBand(1);
                    etad_band->SetDescription("etad_ifg");
                    CHECK_GDAL_ERROR(etad_band->SetUnitType("radian"));
                    CHECK_GDAL_ERROR(etad_band->SetNoDataValue(std::numeric_limits<float>::quiet_NaN()));
                    AddMetadataTo(etad_dataset, metadata_);
                    const auto& reference_split = reference_splits.at(reference_index);
                    const auto& secondary_split = secondary_splits.at(secondary_index);
                    std::string reference_bursts = std::to_string(reference_split->GetFirstBurstIndex());
                    if (reference_split->GetLastBurstIndex() != reference_split->GetFirstBurstIndex()) {
                        reference_bursts += "-" + std::to_string(reference_split->GetLastBurstIndex());
                    }
                    std::string secondary_bursts = std::to_string(secondary_split->GetFirstBurstIndex());
                    if (secondary_split->GetLastBurstIndex() != secondary_split->GetFirstBurstIndex()) {
                        secondary_bursts += "-" + std::to_string(secondary_split->GetLastBurstIndex());
                    }
                    const std::string etad_output_file =
                        output_folder + result_stem + "_" + swath + "_" + polarisation_upper + "_ref_b" +
                        reference_bursts + "_sec_b" + secondary_bursts + "_Orb_etad_Stack_ifg.tif";
                    GeoTiffWriteFile(etad_dataset, etad_output_file);
                    LOGI << "ETAD interferometric phase output @ " << etad_output_file;
                }
            }
        }

        if (!native) coreg.reset();
        std::string coh_output_file = boost::filesystem::path(cor_output_file).replace_extension("").string() +
                                      "_coh.tif";
        GDALDataset* coh_dataset = nullptr;
        {
            const auto coh_start = std::chrono::steady_clock::now();
            s1tbx::Sentinel1Utils su(main_product);
            const bool near_range_on_left = su.GetSubSwath().at(0)->IsNearRangeOnLeft();
            const double avg_incidence_angle = su.GetSubSwath().at(0)->CalcAvgIncidenceAngle();

            alus::coherence_cuda::MetaData meta_master{
                near_range_on_left, snapengine::AbstractMetadata::GetAbstractedMetadata(main_product),
                static_cast<int>(params_.orbit_degree), avg_incidence_angle};
            alus::coherence_cuda::MetaData meta_slave{
                near_range_on_left, snapengine::AbstractMetadata::GetAbstractedMetadata(secondary_product),
                static_cast<int>(params_.orbit_degree), avg_incidence_angle};

            metadata_.Add(common::metadata::sentinel1::SENSING_START,
                          snapengine::AbstractMetadata::GetAbstractedMetadata(main_product)
                              ->GetAttributeUtc(alus::snapengine::AbstractMetadata::FIRST_LINE_TIME)
                              ->ToString());
            metadata_.Add(common::metadata::sentinel1::SENSING_END,
                          snapengine::AbstractMetadata::GetAbstractedMetadata(secondary_product)
                              ->GetAttributeUtc(alus::snapengine::AbstractMetadata::LAST_LINE_TIME)
                              ->ToString());
            meta_master.FillBurstInfo(&su);

            std::vector<int> band_map_out{1};
            int band_count_out = 1;

            auto coh_az_win = static_cast<int>(params_.az_window);
            if (params_.az_window == 0) {
                // derived from pixel spacings
                coh_az_win = static_cast<int>(
                    std::round(static_cast<double>(params_.rg_window) * meta_master.GetRangeAzimuthSpacingRatio()));
            }
            LOGI << "coherence window:(" << params_.rg_window << ", " << coh_az_win << ")";

            if (params_.subtract_flat_earth) {
                LOGI << "substract flat earth phase: " << params_.srp_polynomial_degree << ", "
                     << params_.srp_number_points << ", " << params_.orbit_degree;
            }

            alus::coherence_cuda::GdalTileReader coh_data_reader{coreg_output_datasets};
            const int width = native ? main_product->GetSceneRasterWidth() : coh_data_reader.GetBandXSize();
            const int height = native ? main_product->GetSceneRasterHeight() : coh_data_reader.GetBandYSize();
            alus::BandParams band_params{band_map_out, band_count_out, width, height, 0, 0};

            alus::coherence_cuda::GdalTileWriter coh_data_writer{
                GetGDALDriverManager()->GetDriverByName(mosaic ? "VRT" : "MEM"), band_params, {}, {}};

            const auto total_dimension_edge = 4096;
            const auto x_range_tile_size = static_cast<int>(
                (static_cast<double>(params_.rg_window) / static_cast<double>(params_.rg_window + coh_az_win)) *
                total_dimension_edge);
            const int lines_per_burst = su.subswath_.at(0)->lines_per_burst_;
            const auto y_az_tile_size = lines_per_burst;
            alus::coherence_cuda::CohTilesGenerator tiles_generator{width, height,
                                                                    x_range_tile_size,
                                                                    y_az_tile_size,
                                                                    static_cast<int>(params_.rg_window),
                                                                    coh_az_win,
                                                                    lines_per_burst};

            alus::coherence_cuda::CohWindow coh_window{static_cast<int>(params_.rg_window), coh_az_win};
            alus::coherence_cuda::CohCuda coherence{static_cast<int>(params_.srp_number_points),
                                                    static_cast<int>(params_.srp_polynomial_degree),
                                                    params_.subtract_flat_earth,
                                                    coh_window,
                                                    static_cast<int>(params_.orbit_degree),
                                                    meta_master,
                                                    meta_slave,
                                                    apply_etad};

            alus::coherence_cuda::CUDAAlgorithmRunner cuda_algo_runner{&coh_data_reader, &coh_data_writer,
                                                                       &tiles_generator, &coherence};
            if (native) {
                const char* slots_env = std::getenv("ALUS_COH_BURST_SLOTS");
                const std::string_view slots = slots_env ? slots_env : "1";
                if (slots != "1" && slots != "2") throw std::invalid_argument("ALUS_COH_BURST_SLOTS must be 1 or 2");
                CoherenceBurstSink sink(transport == "device", width, lines_per_burst, tiles_generator.GetTiles(),
                                        coherence, coh_data_writer, slots == "2" ? 2 : 1);
                coreg->SetBurstSink(&sink);
                produce();
                coreg->SetBurstSink(nullptr);
                coreg.reset();
            } else {
                if (mosaic) {
                    mosaic->Prepare(reference_index);
                    cuda_algo_runner.SetOutputSink([&](const Tile& tile, const float* device, float* host, cudaStream_t stream) {
                        mosaic->Publish(reference_index, tile, device, host, stream);
                    });
                }
                cuda_algo_runner.Run();
            }
            coh_dataset = coh_data_writer.GetGdalDataset();
            coh_data_writer.ReleaseGdalDataset();
            TraceRadarNeighborhood(swath, *su.subswath_.at(0), coreg_output_datasets, coh_dataset);
            LOGI << "Coherence done - "
                 << std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::steady_clock::now() - coh_start)
                        .count()
                 << "ms";
            metadata_.AddOrAppend(common::metadata::sentinel1::COH_WIN_RG, std::to_string(params_.rg_window));
            metadata_.AddOrAppend(common::metadata::sentinel1::COH_WIN_AZ, std::to_string(coh_az_win));
            metadata_.AddWhenMissing(common::metadata::sentinel1::SRP_NUMBER_POINTS,
                                     std::to_string(params_.srp_number_points));
            metadata_.AddWhenMissing(common::metadata::sentinel1::SRP_POLYNOMIAL_DEGREE,
                                     std::to_string(params_.srp_polynomial_degree));
            metadata_.AddWhenMissing(common::metadata::sentinel1::ORBIT_DEGREE, std::to_string(params_.orbit_degree));
            metadata_.AddWhenMissing(common::metadata::sentinel1::SUBTRACT_FLAT_EARTH_PHASE,
                                     common::metadata::CreateBooleanValue(params_.subtract_flat_earth));

            if (params_.wif) {
                LOGI << "Coherence output @ " << coh_output_file;
                AddMetadataTo(coh_dataset, metadata_);
                GeoTiffWriteFile(coh_dataset, coh_output_file);
            }
        }

        // deburst
        if (mosaic) {
            GDALClose(coh_dataset);
            continue;
        }
        const auto deb_start = std::chrono::steady_clock::now();
        auto data_reader = std::make_shared<alus::snapengine::custom::GdalImageReader>();
        data_reader->TakeExternalDataset(coh_dataset);
        main_product->SetImageReader(data_reader);
        {
            const auto& bands = main_product->GetBands();
            for (const auto& band : bands) {
                main_product->RemoveBand(band);
            }
        }

        std::string band_name = "coh_";
        band_name += swath;
        band_name += "_";
        band_name += polarisation_upper;

        main_product->AddBand(std::make_shared<snapengine::Band>(band_name, snapengine::ProductData::TYPE_FLOAT32,
                                                                 main_product->GetSceneRasterWidth(),
                                                                 main_product->GetSceneRasterHeight()));
        auto deburst_op = alus::s1tbx::TOPSARDeburstOp::CreateTOPSARDeburstOp(main_product);
        auto debursted_product = deburst_op->GetTargetProduct();
        std::string deb_output_file = boost::filesystem::path(coh_output_file).replace_extension("").string() +
                                      "_deb.tif";
        auto data_writer = std::make_shared<alus::snapengine::custom::GdalImageWriter>();
        data_writer->Open(deb_output_file, deburst_op->GetTargetProduct()->GetSceneRasterWidth(),
                          deburst_op->GetTargetProduct()->GetSceneRasterHeight(), data_reader->GetGeoTransform(),
                          data_reader->GetDataProjection(), true);
        debursted_product->SetImageWriter(data_writer);
        deburst_op->Compute();
        LOGI << "TOPSAR Deburst done - "
             << std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::steady_clock::now() - deb_start)
                    .count()
             << "ms";

        if (params_.wif) {
            LOGI << "Deburst output @ " << deb_output_file;
            GeoTiffWriteFile(data_writer->GetDataset(), deb_output_file);
        }
        auto deb_reader = std::make_shared<alus::snapengine::custom::GdalImageReader>();
        deb_reader->TakeExternalDataset(data_writer->GetDataset());
        data_writer->ReleaseDataset();
        debursted_product->SetImageReader(deb_reader);
        deb_products.push_back(debursted_product);
    }

    if (deb_products.empty()) {
        THROW_ALGORITHM_EXCEPTION(ALG_NAME, "Reference and secondary products have no common subswaths.");
    }
    metadata_.AddWhenMissing(common::metadata::sentinel1::AREA_SELECTION,
                             params_.aoi.empty() ? boost::algorithm::join(processed_swaths, " ") : params_.aoi);

    std::shared_ptr<snapengine::Product> tc_input;

    std::string output_file = output_folder + result_stem + "_";
    if (mosaic) {
        tc_input = mosaic_target;
        output_file += "Orb_Stack_coh_deb_mrg_IW1_IW2_IW3";
    } else if (deb_products.size() == 1) {
        tc_input = deb_products.front();
        output_file += (apply_etad ? "Orb_etad_Stack_" : "Orb_Stack_") +
                       s1tbx::Sentinel1Utils(deb_products.front()).GetSubSwathNames().front() + "_coh_deb";
    } else {
        std::string sw_names{};
        for (size_t i{}; i < deb_products.size(); i++) {
            const auto sw = s1tbx::Sentinel1Utils(deb_products.at(i)).GetSubSwathNames().front();
            sw_names += sw;
            if (i + 1 < deb_products.size()) {
                sw_names += "_";
            }
        }
        output_file += (apply_etad ? "Orb_etad_Stack_coh_deb_mrg_" : "Orb_Stack_coh_deb_mrg_") + sw_names;
        // Merge
        auto merge_start = std::chrono::steady_clock::now();
        std::vector<std::string> merge_polarisations(deb_products.size(), polarisation_upper);

        auto data_writer = std::make_shared<snapengine::custom::GdalImageWriter>();

        // TODO NB! merge not tile size independent - it has been decreased from 1024 since larger tile sizes introduce
        // a bug - https://github.com/cgi-estonia-space/ALUs/issues/18
        const size_t merge_tile_size = 256;  // Up until 256 merge operation processing time got smaller significantly.
        topsarmerge::TopsarMergeOperator merge(deb_products, merge_polarisations, merge_tile_size, merge_tile_size,
                                               output_file);

        auto target = merge.GetTargetProduct();

        data_writer->Open(target->GetFileLocation().generic_path().string(), target->GetSceneRasterWidth(),
                          target->GetSceneRasterHeight(), {}, {}, true);
        target->SetImageWriter(data_writer);

        merge.Compute();

        if (params_.wif) {
            LOGI << "Merge output @ " << output_file;
            GeoTiffWriteFile(data_writer->GetDataset(), output_file);
        }

        auto merge_prod = merge.GetTargetProduct();
        tc_input = merge_prod;

        LOGI << "Merge done - "
             << std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::steady_clock::now() - merge_start)
                    .count()
             << "ms";
    }

    // TC
    const auto tc_start = std::chrono::steady_clock::now();
    terraincorrection::Metadata metadata(tc_input);

    const int selected_band{1};

    // unfortunately have to assume this downcast is valid, because TC does not use the ImageWriter interface
    GDALDataset* tc_in_dataset = nullptr;
    if (mosaic) {
        tc_in_dataset = mosaic_descriptor.get();
    } else if (deb_products.size() > 1U) {
        tc_in_dataset =
            std::dynamic_pointer_cast<snapengine::custom::GdalImageWriter>(tc_input->GetImageWriter())->GetDataset();
    } else {
        tc_in_dataset =
            std::dynamic_pointer_cast<snapengine::custom::GdalImageReader>(tc_input->GetImageReader())->GetDataset();
    }
    const auto total_dimension_edge = 4096;
    const auto x_tile_size =
        static_cast<int>((tc_in_dataset->GetRasterXSize() /
                          static_cast<double>(tc_in_dataset->GetRasterXSize() + tc_in_dataset->GetRasterYSize())) *
                         total_dimension_edge);
    const auto y_tile_size = total_dimension_edge - x_tile_size;

    terraincorrection::TerrainCorrection tc(tc_in_dataset, metadata.GetMetadata(), metadata.GetLatTiePointGrid(),
                                            metadata.GetLonTiePointGrid(), d_elevation_tiles, elevation_tiles_length,
                                            d_elevation_tiles_prop, elevation_tile_type, elevation_tiles_host_prop,
                                            selected_band, false, params_.pixel_dimension_m,
                                            params_.pixel_dimension_deg);
    std::string tc_output_file = predefined_end_result_name.empty()
                                     ? boost::filesystem::path(output_file).replace_extension("").string() + "_tc.tif"
                                     : predefined_end_result_name;
    tc.RegisterMetadata(metadata_);
    if (const auto* dump = std::getenv("ALUS_COH_DUMP_MOSAIC")) {
        if (mosaic) mosaic->Dump(dump);
        else {
            auto* copy = GetGDALDriverManager()->GetDriverByName("GTiff")->CreateCopy(
                dump, tc_in_dataset, false, nullptr, nullptr, nullptr);
            CHECK_GDAL_PTR(copy);
            GDALClose(copy);
        }
    }
    if (mosaic) tc.SetSourceReader([&](Rectangle r, float* dst, cudaStream_t stream) { mosaic->Read(r, dst, stream); });
    tc.ExecuteTerrainCorrection(tc_output_file, x_tile_size, y_tile_size);
    if (mosaic) mosaic->Report();
    LOGI << "Terrain correction done - "
         << std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::steady_clock::now() - tc_start).count()
         << "ms";
    LOGI << "Algorithm completed, output file @ " << tc_output_file;
    if (std::getenv("ALUS_COH_TAIL_DIAGNOSTIC")) {
        LOGI << "Tail: begin GPU sync";
        CHECK_CUDA_ERR(cudaDeviceSynchronize());
        LOGI << "Tail: begin output flush";
        tc.GetOutputDataset().second->FlushCache();
        LOGI << "Tail: output flushed; releasing TC and products";
    }
}

void Execute::RunSinglePair(alus::cuda::CudaInit& cuda_init, size_t) {
    alus::snapengine::SystemUtils::SetAuxDataPath(params_.orbit_dir + "/");
    std::shared_ptr<dem::Assistant> dem_assistant{nullptr};
    auto cuda_init_dem_load = std::async(std::launch::async, [&dem_assistant, &cuda_init, this]() {
        // Eagerly load DEM files in case there will be only single GPU - this will speed up things.
        dem_assistant = dem::Assistant::CreateFormattedDemTilesOnGpuFrom(this->dem_files_);
        dem_assistant->GetElevationManager()->TransferToDevice();

        while (!cuda_init.IsFinished())
            ;
        cuda_init.CheckErrors();

        // Here load DEM files onto other GPU devices too if support added.
    });

    std::vector<std::string> reference_swath_selection;
    std::vector<std::string> secondary_swath_selection;
    std::vector<std::shared_ptr<alus::topsarsplit::TopsarSplit>> reference_splits;
    std::vector<std::shared_ptr<alus::topsarsplit::TopsarSplit>> secondary_splits;

    if (!params_.orbit_reference.empty()) {
        snapengine::AlusUtils::SetOrbitFilePath(params_.orbit_reference);
    }
    SplitApplyOrbit(params_.input_reference, params_.burst_index_start_reference, params_.burst_index_last_reference,
                    reference_splits, reference_swath_selection);
    if (!params_.orbit_secondary.empty()) {
        snapengine::AlusUtils::SetOrbitFilePath(params_.orbit_secondary);
    }
    SplitApplyOrbit(params_.input_secondary, params_.burst_index_start_secondary, params_.burst_index_last_secondary,
                    secondary_splits, secondary_swath_selection);

    if (cuda_init_dem_load.wait_for(std::chrono::seconds(GPU_DEVICE_TIMEOUT_SECONDS)) == std::future_status::timeout) {
        THROW_ALGORITHM_EXCEPTION(ALG_NAME, "CUDA device init and DEM loading has exceeded timeout");
    }
    cuda_init_dem_load.get();
    const auto cuda_device = cuda_init.GetDevices().front();
    cuda_device.Set();
    LOGI << "Using '" << cuda_device.GetName() << "' device nr " << cuda_device.GetDeviceNr() << " for calculations";

    const std::string reference_name = reference_splits.front()->GetTargetProduct()->GetName();
    CalcSingleCoherence(reference_splits, secondary_splits, reference_swath_selection, secondary_swath_selection,
                        reference_name, dem_assistant.get());
    if (std::getenv("ALUS_COH_TAIL_DIAGNOSTIC")) LOGI << "Tail: pair products released; begin DEM release";
    dem_assistant->GetElevationManager()->ReleaseFromDevice();
    if (std::getenv("ALUS_COH_TAIL_DIAGNOSTIC")) LOGI << "Tail: DEM released; begin split cleanup";
}

void Execute::RunTimeline(alus::cuda::CudaInit& cuda_init, size_t) {
    auto timeline_start = boost::posix_time::ptime(boost::gregorian::date_from_iso_string(params_.timeline_start));
    auto timeline_end = boost::posix_time::ptime(boost::gregorian::date_from_iso_string(params_.timeline_end));
    alus::snapengine::SystemUtils::SetAuxDataPath(params_.orbit_dir + "/");
    std::shared_ptr<dem::Assistant> dem_assistant{nullptr};
    auto cuda_init_dem_load = std::async(std::launch::async, [&dem_assistant, &cuda_init, this]() {
        // Eagerly load DEM files in case there will be only single GPU - this will speed up things.
        dem_assistant = dem::Assistant::CreateFormattedDemTilesOnGpuFrom(this->dem_files_);
        dem_assistant->GetElevationManager()->TransferToDevice();

        while (!cuda_init.IsFinished())
            ;
        cuda_init.CheckErrors();

        // Here load DEM files onto other GPU devices too if support added.
    });

    std::vector<TimelineDataset> datasets;
    for (auto const& dir_entry : std::filesystem::directory_iterator{params_.timeline_input}) {
        const auto& path = dir_entry.path();
        const std::string filename = dir_entry.path().filename();
        std::vector<std::string> split_filename;
        boost::algorithm::split(split_filename, filename, boost::is_any_of("_"), boost::algorithm::token_compress_on);

        if (split_filename.size() < 5U) {
            LOGD << filename << " filtered out - not a valid SAFE folder";
            continue;
        }
        // https://sentinels.copernicus.eu/web/sentinel/user-guides/sentinel-1-sar/naming-conventions
        const auto& mission = split_filename.at(0);
        const auto& type = split_filename.at(2);
        const auto& start_time_str = split_filename.at(4);

        if ((mission != "S1A" && mission != "S1B" && mission != "S1C" && mission != "S1D") || type != "SLC") {
            LOGD << filename << " filtered out - not SLC and/or S1A/S1B/S1C/S1D";
            continue;
        }

        if (!params_.timeline_mission.empty()) {
            if (mission != params_.timeline_mission) {
                LOGD << filename << " filtered out by mission";
                continue;
            }
        }

        const auto scene_time = boost::posix_time::from_iso_string(start_time_str);
        if (scene_time < timeline_start || scene_time > timeline_end) {
            LOGD << filename << " filtered out by date";
            continue;
        }

        if (params_.timeline_relative_orbit.has_value() || params_.timeline_orbit_direction.has_value()) {
            const auto timeline_metadata = GetTimelineDatasetMetadata(path);
            if (params_.timeline_relative_orbit.has_value() &&
                timeline_metadata.relative_orbit != params_.timeline_relative_orbit) {
                LOGD << filename << " filtered out by relative orbit";
                continue;
            }
            if (params_.timeline_orbit_direction.has_value() &&
                timeline_metadata.orbit_direction != params_.timeline_orbit_direction) {
                LOGD << filename << " filtered out by orbit direction";
                continue;
            }
        }

        LOGI << "Dataset " << filename << " selected for timeline";

        datasets.push_back({path, scene_time, {}, {}, {}});
    }

    if (datasets.size() < 2U) {
        THROW_ALGORITHM_EXCEPTION(ALG_NAME, "Not enough valid SAFE datasets found for coherence timeline");
    }

    std::sort(datasets.begin(), datasets.end(),
              [](const TimelineDataset& a, const TimelineDataset& b) { return a.date_time < b.date_time; });

    bool gpu_init_done = false;
    const size_t total_datasets = datasets.size();
    size_t load_cnt = 0;
    size_t calc_index = 0;
    while (calc_index < total_datasets - 1) {
        metadata_ = common::metadata::Container();
        if (load_cnt != 0U) {
            metadata_.AddOrAppend(common::metadata::sentinel1::ORBIT_SOURCE,
                                  datasets.at(calc_index).orbit_source);
        }

        while (load_cnt < 2 && ((calc_index + load_cnt) < total_datasets)) {
            auto& load_ds = datasets.at(calc_index + load_cnt);
            LOGD << "Loading " << load_ds.path.filename();
            load_ds.orbit_source =
                SplitApplyOrbit(load_ds.path.string(), FULL_SUBSWATH_BURST_INDEX_START, FULL_SUBSWATH_BURST_INDEX_END,
                                load_ds.splits, load_ds.swath_selection);
            load_cnt++;
        }

        if (!gpu_init_done) {
            if (cuda_init_dem_load.wait_for(std::chrono::seconds(GPU_DEVICE_TIMEOUT_SECONDS)) ==
                std::future_status::timeout) {
                THROW_ALGORITHM_EXCEPTION(ALG_NAME, "CUDA device init and DEM loading has exceeded timeout");
            }
            cuda_init_dem_load.get();
            const auto cuda_device = cuda_init.GetDevices().front();
            cuda_device.Set();
            LOGD << "Using '" << cuda_device.GetName() << "' device nr " << cuda_device.GetDeviceNr()
                 << " for calculations";
            gpu_init_done = true;
        }

        const auto& reference_scene = datasets.at(calc_index);
        const auto& secondary_scene = datasets.at(calc_index + 1);
        const std::string reference_name = reference_scene.path.filename().stem().string();
        LOGI << "Calculating pair - " << reference_name << " " << secondary_scene.path.filename().stem().string();
        CalcSingleCoherence(reference_scene.splits, secondary_scene.splits, reference_scene.swath_selection,
                            secondary_scene.swath_selection, reference_name, dem_assistant.get());
        calc_index++;
        auto& free = datasets.at(calc_index - 1);
        LOGD << "Freeing " << free.path.filename();
        free.splits.clear();
        load_cnt--;
    }

    dem_assistant->GetElevationManager()->ReleaseFromDevice();
}

std::string Execute::SplitApplyOrbit(const std::string& path, size_t burst_index_start, size_t burst_index_end,
                                     std::vector<std::shared_ptr<alus::topsarsplit::TopsarSplit>>& splits,
                                     std::vector<std::string>& swath_selection) {
    auto reader_plug_in = std::make_shared<alus::s1tbx::Sentinel1ProductReaderPlugIn>();
    auto reader = reader_plug_in->CreateReaderInstance();
    auto product = reader->ReadProductNodes(boost::filesystem::canonical(path), nullptr);
    const auto available_swaths = s1tbx::Sentinel1Utils::GetSubSwathNames(product);

    if (!params_.subswath.empty()) {
        swath_selection = {params_.subswath};
        std::unique_ptr<topsarsplit::TopsarSplit> split;
        if (!params_.aoi.empty()) {
            split = std::make_unique<topsarsplit::TopsarSplit>(product, params_.subswath, params_.polarisation,
                                                               params_.aoi);
        } else {
            if (burst_index_start == burst_index_end && burst_index_start < FULL_SUBSWATH_BURST_INDEX_START) {
                burst_index_start = FULL_SUBSWATH_BURST_INDEX_START;
                burst_index_end = FULL_SUBSWATH_BURST_INDEX_END;
            }
            split = std::make_unique<topsarsplit::TopsarSplit>(product, params_.subswath, params_.polarisation,
                                                               burst_index_start, burst_index_end);
        }
        split->Initialize();
        splits.push_back(std::move(split));
    } else if (params_.aoi.empty()) {
        swath_selection = available_swaths;
        for (const auto& swath : swath_selection) {
            splits.push_back(std::make_unique<topsarsplit::TopsarSplit>(product, swath, params_.polarisation));
            splits.back()->Initialize();
        }
    } else {
        // search for valid swaths with AOI
        topsarsplit::Aoi aoi_poly;
        boost::geometry::read_wkt(params_.aoi, aoi_poly);
        for (const auto& swath : available_swaths) {
            auto swath_split = std::make_unique<topsarsplit::TopsarSplit>(product, swath, params_.polarisation);
            swath_split->Initialize();

            auto swath_poly = topsarsplit::ExtractSwathPolygon(swath_split->GetTargetProduct());

            if (topsarsplit::IsWithinSwath(aoi_poly, swath_poly)) {
                splits.clear();
                splits.push_back(
                    std::make_unique<topsarsplit::TopsarSplit>(product, swath, params_.polarisation, params_.aoi));
                splits.back()->Initialize();
                swath_selection = {swath};
                break;
            }
            if (topsarsplit::IsCovered(swath_poly, aoi_poly)) {
                splits.push_back(
                    std::make_unique<topsarsplit::TopsarSplit>(product, swath, params_.polarisation, params_.aoi));
                splits.back()->Initialize();
                swath_selection.emplace_back(swath);
            }
        }

        LOGI << product->GetName() << " swath selection = " << boost::algorithm::join(swath_selection, " ");
    }

    if (swath_selection.empty()) {
        THROW_ALGORITHM_EXCEPTION(ALG_NAME,
                                  "Specified AOI and/or swath arguments result in no subswaths to be processed.");
    }

    auto product_path = std::filesystem::path(product->GetFileLocation().string());
    if (product_path.filename() == "manifest.safe") {
        LOGV << "Sentinel-1 product location points to '" << product_path.string()
             << "'; using its parent directory as the SAFE raster root";
        product_path.remove_filename();
    }

    std::string orbit_source;
    for (const auto& split : splits) {
        split->OpenPixelReader(product_path.string());
        auto orbit_op = std::make_unique<s1tbx::ApplyOrbitFileOp>(split->GetTargetProduct(), true);
        if (params_.orbit_dir.empty() && !snapengine::AlusUtils::IsOrbitFileAssigned()) {
            LOGI << "No orbital information update for " << split->GetTargetProduct()->GetName() << " "
                 << split->GetSubswath();
            orbit_op->InitializeWithoutUpdate();
            if (orbit_source.empty()) {
                orbit_source = "SAFE";
                metadata_.AddOrAppend(common::metadata::sentinel1::ORBIT_SOURCE, orbit_source);
            }
        } else {
            orbit_op->Initialize();
            if (orbit_source.empty()) {
                orbit_source = orbit_op->GetFilename();
                metadata_.AddOrAppend(common::metadata::sentinel1::ORBIT_SOURCE, orbit_source);
            }
        }
    }
    return orbit_source;
}

std::string Execute::ConditionAoi(const std::string& aoi) const {
    if (aoi.empty() or !std::filesystem::exists(aoi)) {
        return aoi;
    }

    return alus::ConvertToWkt(aoi);
}

Execute::~Execute() { alus::gdalmanagement::Deinitialize(); }

}  // namespace alus::coherenceestimationroutine
