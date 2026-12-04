# Extract module for uraster - contains remap workflow functions
import os
import platform
import sys
import time
import traceback
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import cpu_count
from typing import Any, Dict, List, Optional, Tuple, Union

import numpy as np
from osgeo import gdal, ogr, osr

gdal.UseExceptions()
from pyearth.gis.gdal.gdal_vector_format_support import get_vector_driver_from_filename
from pyearth.toolbox.management.raster.resample import resample_raster

try:
    from pyearth.gis.spatialref.convert_between_degree_and_meter import (
        degree_to_meter,
        meter_to_degree,
    )
except ImportError:
    try:
        from pyearth.system.define_global_variables import earth_radius
    except ImportError:
        earth_radius = 6378137.0

    def degree_to_meter(resolution_degree, latitude=0.0, **kwargs):
        res_arr = np.asarray(resolution_degree, dtype=float)
        lat_arr = np.asarray(latitude, dtype=float)
        radius = earth_radius * np.cos(np.radians(lat_arr))
        res_m = res_arr * (2.0 * np.pi * radius) / 360.0
        return float(res_m) if np.ndim(res_m) == 0 else res_m

    def meter_to_degree(resolution_meter, latitude=0.0, **kwargs):
        res_arr = np.asarray(resolution_meter, dtype=float)
        lat_arr = np.asarray(latitude, dtype=float)
        radius = earth_radius * np.cos(np.radians(lat_arr))
        res_deg = res_arr * 360.0 / (2.0 * np.pi * radius)
        return float(res_deg) if np.ndim(res_deg) == 0 else res_deg


from uraster.classes.sraster import SRaster
from uraster.utility import (
    DEFAULT_POLAR_LATITUDE_THRESHOLD,
    get_polar_spatial_reference,
    get_polygon_list,
    get_safe_max_workers,
    get_unique_values_from_rasters,
    is_polar_cap_polygon,
    is_polar_cell,
    setup_logger,
)

logger = setup_logger(__name__.split(".")[-1])
crs = "EPSG:4326"

# Initialize GDAL drivers with error handling
try:
    pDriver_geojson = ogr.GetDriverByName("GeoJSON")
    pDriver_shp = ogr.GetDriverByName("ESRI Shapefile")
    if pDriver_geojson is None or pDriver_shp is None:
        raise RuntimeError("Failed to initialize required GDAL drivers")
except Exception as e:
    logger.error(f"Error initializing GDAL drivers: {e}")
    raise

# Constants for processing thresholds
IDL_LONGITUDE_THRESHOLD = 100  # Degrees - threshold for detecting IDL crossing
WARP_TIMEOUT_SECONDS = 30  # Seconds - timeout for GDAL Warp operations
PROGRESS_REPORT_INTERVAL = 5  # Report progress every N features
MAX_CONSECUTIVE_FAILURES = 10  # Maximum consecutive failures before stopping
HEARTBEAT_INTERVAL = 5  # Seconds between heartbeat logs during long operations


# Define a custom error handler
def custom_error_handler(err_class, err_num, err_msg):
    if "NaN or Infinity value found" in err_msg:
        # Log the warning or handle it
        print(f"Custom Warning: {err_msg}")
    else:
        # Let other errors pass through
        print(f"GDAL Error [{err_num}]: {err_msg}")


def _set_feature_field(feature, field_name: str, value, is_integer: bool = False):
    """Set feature field value or set to NULL if value is None or NaN."""
    if value is None or (isinstance(value, (float, np.floating)) and np.isnan(value)):
        if hasattr(feature, "SetFieldNull"):
            feature.SetFieldNull(field_name)
        else:
            feature.SetField(field_name, None)
    else:
        if is_integer:
            feature.SetField(field_name, int(value))
        else:
            feature.SetField(field_name, float(value))


def _determine_optimal_resampling(
    dArea_min: float,
    dPixelWidth: float,
    dPixelHeight: float,
    iFlag_verbose_in: bool = False,
    dResolution_ratio_threshold: float = 2.0,
    is_geographic: bool = True,
    dLinear_units: float = 1.0,
) -> Tuple[bool, Optional[float]]:
    """
    Determine whether the source raster is too coarse relative to the mesh and
    should be resampled to a finer resolution (using nearest-neighbor resampling)
    prior to extraction.

    Compares the characteristic mesh cell size (sqrt(dArea_min), in meters) with
    the raster pixel resolution (converted to meters based on CRS). When the
    mesh-to-raster resolution ratio is below ``dResolution_ratio_threshold``
    (default 2.0), computes an integer subdivision factor
    ``k = ceil(pixel_size / target_size)`` so each source pixel splits into
    exactly ``k x k`` sub-pixels with aligned pixel edges, returning
    ``(True, pixel_size / k)``.

    Args:
        dArea_min (float): Minimum area of mesh cells in square meters.
        dPixelWidth (float): Raster pixel width in native CRS units (degrees or linear).
        dPixelHeight (float): Raster pixel height in native CRS units (absolute value).
        iFlag_verbose_in (bool, optional): If True, log detailed resolution analysis.
            Default is False.
        dResolution_ratio_threshold (float, optional): Minimum desired ratio of
            mesh cell size to raster pixel size. If ``mesh / raster < threshold``,
            upfront nearest-neighbor resampling is recommended. Default is 2.0.
        is_geographic (bool, optional): If True, raster coordinates are in degrees.
            Default is True.
        dLinear_units (float, optional): Linear units scale factor for projected raster
            (meters per unit, e.g. 1.0 for meters, 0.3048 for feet). Default is 1.0.

    Returns:
        Tuple[bool, Optional[float]]: ``(bNeed_resample, dTarget_res)``
            - ``bNeed_resample``: True if raster should be resampled finer with ``near``.
            - ``dTarget_res``: Target pixel size in native raster units (or None if no
              resampling is needed).

    Raises:
        ValueError: If input parameters are invalid.
    """
    # Input validation
    if not isinstance(dArea_min, (int, float)) or dArea_min <= 0:
        raise ValueError(f"dArea_min must be a positive number, got {dArea_min}")

    if not isinstance(dPixelWidth, (int, float)) or dPixelWidth == 0:
        raise ValueError(f"dPixelWidth must be a non-zero number, got {dPixelWidth}")

    if not isinstance(dPixelHeight, (int, float)) or dPixelHeight == 0:
        raise ValueError(f"dPixelHeight must be a non-zero number, got {dPixelHeight}")

    if (
        not isinstance(dResolution_ratio_threshold, (int, float))
        or dResolution_ratio_threshold <= 0
    ):
        raise ValueError(
            f"dResolution_ratio_threshold must be positive, got {dResolution_ratio_threshold}"
        )

    try:
        # Characteristic mesh cell dimension in meters (approximate square root of area)
        dMesh_characteristic_size_m = np.sqrt(dArea_min)

        # Use the coarser of the two raster dimensions
        dRaster_resolution = max(abs(dPixelWidth), abs(dPixelHeight))

        factor = dLinear_units if dLinear_units > 0 else 1.0
        if is_geographic:
            dRaster_resolution_m = degree_to_meter(dRaster_resolution)
            dMesh_characteristic_size_units = meter_to_degree(
                dMesh_characteristic_size_m
            )
        else:
            dRaster_resolution_m = dRaster_resolution * factor
            dMesh_characteristic_size_units = dMesh_characteristic_size_m / factor

        dResolution_ratio = dMesh_characteristic_size_m / dRaster_resolution_m

        if iFlag_verbose_in:
            logger.info("=" * 60)
            logger.info("Resolution Comparison Analysis:")
            if is_geographic:
                logger.info(
                    f"  Raster resolution: {dRaster_resolution:.6f} degrees ({dRaster_resolution_m/1000.0:.2f} km at equator)"
                )
                logger.info(
                    f"  Mesh characteristic size: {dMesh_characteristic_size_units:.6f} degrees ({dMesh_characteristic_size_m/1000.0:.2f} km at equator)"
                )
            else:
                logger.info(
                    f"  Raster resolution: {dRaster_resolution:.2f} units ({dRaster_resolution_m:.2f} m)"
                )
                logger.info(
                    f"  Mesh characteristic size: {dMesh_characteristic_size_units:.2f} units ({dMesh_characteristic_size_m:.2f} m)"
                )
            logger.info(f"  Resolution ratio (mesh/raster): {dResolution_ratio:.2f}")
            logger.info(f"  Minimum ratio threshold: {dResolution_ratio_threshold:.2f}")

        # Decision logic: if raster is too coarse compared to mesh, resample raster
        # finer using nearest-neighbor before extraction with a whole-number
        # subdivision factor k so every source pixel splits into exactly k x k
        # sub-pixels with aligned boundaries (preserving discrete class fractions
        # and avoiding tie-breaking bias).
        # Use a small relative tolerance (1e-3) so exact-multiple geographic grids
        # (e.g., 1.0 deg cell over 0.5 deg pixels where spherical cos(lat) makes
        # ratio ~1.99996) do not spuriously trigger resampling.
        if dResolution_ratio < dResolution_ratio_threshold * (1.0 - 1e-3):
            target_res_m = dMesh_characteristic_size_m / dResolution_ratio_threshold
            if is_geographic:
                target_res_units = meter_to_degree(target_res_m)
            else:
                target_res_units = target_res_m / factor

            k = max(2, int(np.ceil(dRaster_resolution / target_res_units)))
            dTarget_res = dRaster_resolution / k
            if iFlag_verbose_in:
                logger.info(
                    f"Raster is too coarse relative to mesh (ratio: {dResolution_ratio:.2f} < {dResolution_ratio_threshold:.2f}); "
                    f"will resample raster by integer factor {k}x to {dTarget_res:.6f} using NEAREST NEIGHBOR before extraction"
                )
                logger.info("=" * 60)
            return True, float(dTarget_res)

        if iFlag_verbose_in:
            logger.info(
                f"Raster resolution is sufficient relative to mesh (ratio: {dResolution_ratio:.2f} >= {dResolution_ratio_threshold:.2f}); "
                "no upfront resampling needed"
            )
            logger.info("=" * 60)
        return False, None

    except Exception as e:
        logger.error(f"Error in _determine_optimal_resampling: {e}")
        logger.error(f"Traceback: {traceback.format_exc()}")
        return False, None


def _extract_valid_polygons(geom: ogr.Geometry) -> List[ogr.Geometry]:
    """Flatten geometry to 2D, repair if invalid, and return non-empty valid POLYGON parts."""
    if geom is None:
        return []

    g = geom.Clone()
    g.FlattenTo2D()
    if not g.IsValid():
        repaired = None
        if hasattr(g, "MakeValid"):
            try:
                repaired = g.MakeValid()
            except Exception:
                repaired = None
        if repaired is None or not repaired.IsValid():
            try:
                repaired = g.Buffer(0)
            except Exception:
                repaired = None
        if repaired is not None:
            repaired.FlattenTo2D()
            g = repaired

    if g is None or g.IsEmpty():
        return []

    polygons: List[ogr.Geometry] = []
    gname = g.GetGeometryName()
    if gname == "POLYGON":
        if g.IsValid() and not g.IsEmpty() and g.GetArea() > 0:
            polygons.append(g)
    elif gname in ("MULTIPOLYGON", "GEOMETRYCOLLECTION"):
        for idx in range(g.GetGeometryCount()):
            sub = g.GetGeometryRef(idx)
            if sub is None or sub.IsEmpty():
                continue
            sub_clone = sub.Clone()
            sub_clone.FlattenTo2D()
            if sub_clone.GetGeometryName() == "POLYGON":
                if not sub_clone.IsValid():
                    try:
                        sub_clone = sub_clone.Buffer(0)
                    except Exception:
                        continue
                if (
                    sub_clone is not None
                    and sub_clone.GetGeometryName() == "POLYGON"
                    and sub_clone.IsValid()
                    and not sub_clone.IsEmpty()
                    and sub_clone.GetArea() > 0
                ):
                    polygons.append(sub_clone)
            elif sub_clone.GetGeometryName() == "MULTIPOLYGON":
                polygons.extend(_extract_valid_polygons(sub_clone))
    return polygons


def _clip_single_polygon(
    iFeature_idx: int,
    iCellid: Union[int, str],
    sWkt: str,
    aFilename_source_raster: List[str],
    gdal_warp_options_base: Dict[str, Any],
    dMissing_value: float,
    iFlag_verbose_in: bool = False,
) -> Tuple[int, Union[int, str], bool, Union[np.ndarray, str]]:
    """
    Clip raster to a single polygon geometry using GDAL Warp cutline and return valid 1D pixel array.
    """
    if not isinstance(sWkt, str) or not sWkt.strip():
        return iFeature_idx, iCellid, False, "Invalid WKT string provided"

    if not isinstance(aFilename_source_raster, list) or not aFilename_source_raster:
        return iFeature_idx, iCellid, False, "Invalid or empty raster filename list"

    if not isinstance(gdal_warp_options_base, dict):
        return iFeature_idx, iCellid, False, "Invalid GDAL warp options dictionary"

    pPolygonWKT_file = None
    srs_wgs84 = None
    srs_polar = None
    coord_trans = None
    polygon_polar = None
    pFeature_clip = None
    pLayer_clip = None
    pDataset_clip = None
    pDataset_warp = None
    polygon = None

    try:
        srs_wgs84 = osr.SpatialReference()
        srs_wgs84.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
        srs_wgs84.ImportFromEPSG(4326)

        polygon = ogr.CreateGeometryFromWkt(sWkt)
        if polygon is None:
            return (
                iFeature_idx,
                iCellid,
                False,
                f"Failed to create geometry from WKT for feature {iCellid}",
            )

        # Polar cap polygons wrap 360° around the pole and must be projected into
        # Polar Stereographic BEFORE planar validity checks/Buffer(0), otherwise
        # planar WGS84 Buffer(0) collapses the cap ring.
        is_cap, cap_hemisphere = is_polar_cap_polygon(polygon)

        if not is_cap and not polygon.IsValid():
            logger.warning(f"Invalid geometry for feature {iCellid}, attempting to fix")
            polygon = polygon.Buffer(0)
            if not polygon or not polygon.IsValid():
                return (
                    iFeature_idx,
                    iCellid,
                    False,
                    f"Cannot fix invalid geometry for feature {iCellid}",
                )

        # Determine the mesh spatial reference
        srs_mesh = srs_wgs84
        cutline_srs_val = gdal_warp_options_base.get("cutlineSRS")
        if cutline_srs_val:
            srs_mesh = osr.SpatialReference()
            srs_mesh.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
            try:
                srs_mesh.ImportFromWkt(cutline_srs_val)
            except Exception:
                srs_mesh = srs_wgs84

        polar_threshold = gdal_warp_options_base.get(
            "dLatitude_polar_threshold", DEFAULT_POLAR_LATITUDE_THRESHOLD
        )

        # Check if cell is in polar region (Arctic or Antarctic)
        polar_hemisphere: Optional[str]
        if is_cap and cap_hemisphere in ("north", "south"):
            is_polar, polar_hemisphere = True, cap_hemisphere
        else:
            is_polar, polar_hemisphere = is_polar_cell(
                polygon, srs_mesh=srs_mesh, polar_lat_threshold=polar_threshold
            )

        gdal_warp_options = gdal_warp_options_base.copy()
        # Remove custom helper keys not recognized by GDAL Warp
        gdal_warp_options.pop("dLatitude_polar_threshold", None)
        dRaster_res_m = gdal_warp_options.pop("dRaster_resolution_meter", None)
        gdal_warp_options.pop("is_raster_geographic", None)
        base_warp_options = gdal_warp_options.copy()

        srs_cutline = srs_mesh
        polygon_to_clip = polygon
        used_polar = False

        # On-the-fly projection switching for polar cells
        if is_polar and polar_hemisphere in ("north", "south"):
            try:
                srs_polar = get_polar_spatial_reference(polar_hemisphere)
                coord_trans = osr.CoordinateTransformation(srs_mesh, srs_polar)
                polygon_polar = polygon.Clone()
                status = polygon_polar.Transform(coord_trans)
                if status == 0:
                    valid_polar_parts = _extract_valid_polygons(polygon_polar)
                    if valid_polar_parts:
                        polygon_to_clip = polygon_polar
                        srs_cutline = srs_polar
                        wkt_polar = srs_polar.ExportToWkt()
                        gdal_warp_options["dstSRS"] = wkt_polar
                        gdal_warp_options["cutlineSRS"] = wkt_polar
                        used_polar = True

                        # Convert resolution to meters for polar stereographic projection
                        if dRaster_res_m is not None and dRaster_res_m > 0:
                            gdal_warp_options["xRes"] = float(dRaster_res_m)
                            gdal_warp_options["yRes"] = float(dRaster_res_m)
                        else:
                            base_xres = gdal_warp_options.get("xRes")
                            base_yres = gdal_warp_options.get("yRes")
                            if base_xres is not None and base_xres < 5.0:
                                lat_std = 71.0 if polar_hemisphere == "north" else -71.0
                                gdal_warp_options["xRes"] = abs(
                                    float(degree_to_meter(base_xres, latitude=lat_std))
                                )
                                gdal_warp_options["yRes"] = abs(
                                    float(
                                        degree_to_meter(
                                            (
                                                base_yres
                                                if base_yres is not None
                                                else base_xres
                                            ),
                                            latitude=lat_std,
                                        )
                                    )
                                )

                        if iFlag_verbose_in:
                            logger.info(
                                f"Feature {iCellid}: switched on the fly to {polar_hemisphere.capitalize()} Polar projection (EPSG:{srs_polar.GetAuthorityCode(None)})"
                            )
            except Exception as e_polar:
                logger.warning(
                    f"Could not transform feature {iCellid} to polar projection: {e_polar}; using base projection"
                )
                srs_cutline = srs_mesh
                polygon_to_clip = polygon
                used_polar = False

        def _warp_with_cutline(geom_cutline, srs_target, warp_opts, suffix=""):
            cutline_path = f"/vsimem/polygon_wkt_{iCellid}_{iFeature_idx}{suffix}.shp"
            valid_polys = _extract_valid_polygons(geom_cutline)
            if not valid_polys:
                raise RuntimeError("No valid polygon geometry available for cutline")

            ds_clip = pDriver_shp.CreateDataSource(cutline_path)
            if ds_clip is None:
                raise RuntimeError(
                    f"Failed to create temporary dataset for feature {iCellid}"
                )
            try:
                lyr_clip = ds_clip.CreateLayer(
                    "polygon", geom_type=ogr.wkbPolygon, srs=srs_target
                )
                if lyr_clip is None:
                    raise RuntimeError(f"Failed to create layer for feature {iCellid}")
                for poly_part in valid_polys:
                    feat_clip = ogr.Feature(lyr_clip.GetLayerDefn())
                    feat_clip.SetGeometry(poly_part)
                    lyr_clip.CreateFeature(feat_clip)
                    feat_clip = None
                ds_clip.FlushCache()
            finally:
                lyr_clip = None
                ds_clip = None

            opts_run = warp_opts.copy()
            opts_run["cutlineDSName"] = cutline_path
            try:
                pWrapOption = gdal.WarpOptions(**opts_run)
                gdal.PushErrorHandler(custom_error_handler)
                try:
                    ds_warp = gdal.Warp(
                        "", aFilename_source_raster, options=pWrapOption
                    )
                finally:
                    gdal.PopErrorHandler()
                return ds_warp
            finally:
                for ext in (".shp", ".shx", ".dbf", ".prj", ".cpg"):
                    try:
                        gdal.Unlink(cutline_path[:-4] + ext)
                    except Exception:
                        pass

        def _extract_valid(ds_warp):
            if ds_warp is None:
                return None
            arr_clip = ds_warp.ReadAsArray()
            if arr_clip is None or arr_clip.size == 0:
                return np.array([], dtype=np.float32)
            arr_copy = arr_clip.copy()
            if isinstance(dMissing_value, (int, float)) and np.isnan(dMissing_value):
                mask = ~np.isnan(arr_copy)
            else:
                mask = arr_copy != dMissing_value
            return arr_copy[mask]

        def _run_warp(warp_opts_cur, warp_opts_base_cur, suffix=""):
            try:
                return _warp_with_cutline(
                    polygon_to_clip, srs_cutline, warp_opts_cur, suffix=suffix
                )
            except Exception as e_warp:
                if used_polar:
                    logger.warning(
                        f"Polar warp failed for feature {iCellid} ({e_warp}); falling back to base projection"
                    )
                    return _warp_with_cutline(
                        polygon,
                        srs_mesh,
                        warp_opts_base_cur,
                        suffix=f"{suffix}_fallback",
                    )
                raise

        warp_start_time = time.time()
        pDataset_warp = _run_warp(gdal_warp_options, base_warp_options)

        if pDataset_warp is None:
            return (
                iFeature_idx,
                iCellid,
                False,
                f"GDAL Warp failed for feature {iCellid}",
            )

        valid_data = _extract_valid(pDataset_warp)

        # Fallback: if pixel-center clipping returned no valid pixels (e.g. a narrow
        # cell falling between pixel centers), retry once with CUTLINE_ALL_TOUCHED=TRUE.
        if valid_data is not None and valid_data.size == 0:
            cur_warp_opts = gdal_warp_options.get("warpOptions") or []
            if "CUTLINE_ALL_TOUCHED=TRUE" not in cur_warp_opts:
                pDataset_warp = None
                opts_touched = gdal_warp_options.copy()
                opts_touched["warpOptions"] = ["CUTLINE_ALL_TOUCHED=TRUE"]
                base_touched = base_warp_options.copy()
                base_touched["warpOptions"] = ["CUTLINE_ALL_TOUCHED=TRUE"]
                try:
                    pDataset_warp = _run_warp(
                        opts_touched, base_touched, suffix="_alltouched"
                    )
                    if pDataset_warp is not None:
                        valid_data = _extract_valid(pDataset_warp)
                except Exception:
                    pass

        warp_duration = time.time() - warp_start_time

        if iFlag_verbose_in:
            logger.info(
                f"GDAL Warp completed for feature {iCellid} in {warp_duration:.2f} seconds"
            )

        if valid_data is None:
            valid_data = np.array([], dtype=np.float32)

        return iFeature_idx, iCellid, True, valid_data

    except Exception as e:
        error_msg = f"Error processing feature {iCellid}: {str(e)}"
        logger.error(error_msg)
        logger.error(f"Traceback: {traceback.format_exc()}")
        return iFeature_idx, iCellid, False, error_msg

    finally:
        try:
            if pDataset_warp is not None:
                pDataset_warp = None
        except Exception:
            pass
        try:
            if pFeature_clip is not None:
                pFeature_clip = None
        except Exception:
            pass
        try:
            if pLayer_clip is not None:
                pLayer_clip = None
        except Exception:
            pass
        try:
            if pDataset_clip is not None:
                pDataset_clip = None
        except Exception:
            pass
        try:
            if polygon is not None:
                polygon = None
        except Exception:
            pass
        try:
            if srs_wgs84 is not None:
                srs_wgs84 = None
        except Exception:
            pass
        try:
            if srs_polar is not None:
                srs_polar = None
        except Exception:
            pass
        try:
            if coord_trans is not None:
                coord_trans = None
        except Exception:
            pass
        try:
            if polygon_polar is not None:
                polygon_polar = None
        except Exception:
            pass
        try:
            if pPolygonWKT_file is not None:
                gdal.Unlink(pPolygonWKT_file)
        except Exception:
            pass


def _process_single_polygon(
    iFeature_idx: int,
    iCellid: Union[int, str],
    sWkt: str,
    aFilename_source_raster: List[str],
    gdal_warp_options_base: Dict[str, Any],
    dMissing_value: float,
    iFlag_discrete_in: bool = False,
    iFlag_verbose_in: bool = False,
    aUnique_value: Optional[List[float]] = None,
) -> Tuple[int, Union[int, str], bool, Union[Dict[str, Any], str]]:
    """
    Process a single polygon with GDAL Warp operation and calculate statistics.
    """
    feat_idx, cid, success, payload = _clip_single_polygon(
        iFeature_idx,
        iCellid,
        sWkt,
        aFilename_source_raster,
        gdal_warp_options_base,
        dMissing_value,
        iFlag_verbose_in,
    )
    if not success or not isinstance(payload, np.ndarray):
        return feat_idx, cid, False, str(payload)

    valid_data: np.ndarray = payload
    try:
        stats: Dict[str, Any]
        if len(valid_data) == 0:
            if iFlag_discrete_in == 1:
                stats = {"mode": None, "count": 0}
            else:
                stats = {
                    "mean": None,
                    "min": None,
                    "max": None,
                    "std": None,
                    "count": 0,
                }
            if iFlag_verbose_in:
                logger.info(f"No valid data found for feature {iCellid}")
        else:
            if iFlag_discrete_in:
                local_values, local_counts = np.unique(valid_data, return_counts=True)
                mode_index = np.argmax(local_counts)
                stats = {
                    "mode": local_values[mode_index],
                    "count": int(len(valid_data)),
                }
                if aUnique_value is not None:
                    total_valid_pixels = len(valid_data)
                    for val in aUnique_value:
                        val_idx = np.where(local_values == val)[0]
                        if len(val_idx) > 0:
                            percentage = (
                                float(local_counts[val_idx[0]])
                                / total_valid_pixels
                                * 100.0
                            )
                        else:
                            percentage = 0.0
                        stats[f"percentage_{val}"] = percentage
                else:
                    for val, cnt in zip(local_values, local_counts):
                        stats[f"percentage_{val}"] = (
                            float(cnt) / len(valid_data) * 100.0
                        )
            else:
                stats = {
                    "mean": float(np.mean(valid_data)),
                    "min": float(np.min(valid_data)),
                    "max": float(np.max(valid_data)),
                    "std": float(np.std(valid_data)),
                    "count": int(len(valid_data)),
                }
            if iFlag_verbose_in:
                logger.info(
                    f"Computed stats for feature {iCellid}: {stats['count']} valid pixels"
                )

        return iFeature_idx, iCellid, True, stats

    except Exception as stats_error:
        logger.error(f"Error computing statistics for feature {iCellid}: {stats_error}")
        return (
            iFeature_idx,
            iCellid,
            False,
            f"Statistics computation failed: {str(stats_error)}",
        )


def _merge_raster_parts(
    data_arrays: List[np.ndarray],
    transforms: List[Any],
    feature_id: Union[int, str],
    dMissing_value: float,
    iFlag_verbose_in: bool = False,
) -> Tuple[Optional[np.ndarray], Optional[Any]]:
    """
    Merge multiple raster arrays from IDL-split polygons into a single data array.

    Extracts all valid (non-missing) data values from multiple raster arrays
    and concatenates them into a single 1D array for statistics calculation.

    Args:
        data_arrays (List[np.ndarray]): List of numpy arrays from different polygon parts
        transforms (List[Any]): List of geotransforms (one per data array)
        feature_id (Union[int, str]): Feature identifier for logging
        dMissing_value (float): Missing/NoData value to exclude from results
        iFlag_verbose_in (bool, optional): If True, print detailed progress messages.
            If False, only print error messages. Default is False.

    Returns:
        Tuple[Optional[np.ndarray], Optional[Any]]: (merged_1D_array, first_transform)
        - merged_1D_array: 1D array containing all valid data values, None on failure
        - first_transform: Geotransform from first polygon part (dummy value), None on failure

    Raises:
        ValueError: If input parameters are invalid
    """
    # Input validation
    if not isinstance(data_arrays, list) or not data_arrays:
        logger.error(f"Invalid or empty data_arrays for feature {feature_id}")
        return None, None

    if not isinstance(transforms, list) or len(transforms) != len(data_arrays):
        logger.error(f"Transforms list length mismatch for feature {feature_id}")
        return None, None

    try:
        # Handle single array case
        if len(data_arrays) == 1:
            data_array = data_arrays[0]

            if not isinstance(data_array, np.ndarray):
                logger.error(f"Invalid data array type for feature {feature_id}")
                return None, None

            if data_array.size == 0:
                logger.warning(f"Empty data array for feature {feature_id}")
                return np.array([]), transforms[0] if transforms else None

            # Extract valid data with proper handling of NaN missing values
            if np.isnan(dMissing_value):
                valid_mask = ~np.isnan(data_array)
            else:
                valid_mask = data_array != dMissing_value

            valid_data = data_array[valid_mask]

            if valid_data.size > 0:
                result_data = valid_data.flatten()
            else:
                result_data = np.array([])

            if iFlag_verbose_in:
                logger.info(
                    f"Single array processed for feature {feature_id}: {result_data.size} valid pixels"
                )

            return result_data, transforms[0] if transforms else None

        # Handle multiple arrays case
        all_valid_data = []
        total_pixels = 0

        for i, data_array in enumerate(data_arrays):
            if not isinstance(data_array, np.ndarray):
                logger.warning(
                    f"Skipping invalid data array {i} for feature {feature_id}"
                )
                continue

            if data_array.size == 0:
                logger.warning(
                    f"Skipping empty data array {i} for feature {feature_id}"
                )
                continue

            # Extract all valid (non-nodata) values with proper NaN handling
            try:
                if np.isnan(dMissing_value):
                    valid_mask = ~np.isnan(data_array)
                else:
                    valid_mask = data_array != dMissing_value

                valid_data = data_array[valid_mask]

                if valid_data.size > 0:
                    all_valid_data.append(valid_data.flatten())
                    total_pixels += valid_data.size

                    if iFlag_verbose_in:
                        logger.debug(
                            f"Array {i} for feature {feature_id}: {valid_data.size} valid pixels"
                        )

            except Exception as array_error:
                logger.warning(
                    f"Error processing array {i} for feature {feature_id}: {array_error}"
                )
                continue

        if not all_valid_data:
            logger.warning(
                f"No valid data found in any part for IDL feature {feature_id}"
            )
            return np.array([]), transforms[0] if transforms else None

        # Concatenate all valid data into a single 1D array
        try:
            merged_data = np.concatenate(all_valid_data)

            if iFlag_verbose_in:
                logger.info(
                    f"Successfully merged {len(data_arrays)} raster parts for feature {feature_id}: "
                    f"{merged_data.size} valid pixels from {total_pixels} total pixels"
                )

            return merged_data, transforms[0] if transforms else None

        except Exception as concat_error:
            logger.error(
                f"Error concatenating arrays for feature {feature_id}: {concat_error}"
            )
            return None, None

    except Exception as e:
        logger.error(f"Error merging raster parts for feature {feature_id}: {str(e)}")
        logger.error(f"Traceback: {traceback.format_exc()}")
        return None, None


def _process_multipolygon_idl(
    iFeature_idx: int,
    iCellid: Union[int, str],
    sWkt: str,
    aFilename_source_raster: List[str],
    gdal_warp_options_base: Dict[str, Any],
    dMissing_value: float,
    iFlag_discrete_in: bool = False,
    iFlag_verbose_in: bool = False,
    aUnique_value: Optional[List[float]] = None,
) -> Tuple[Optional[np.ndarray], Optional[Any]]:
    """
    Process a multipolygon that crosses the International Date Line (IDL).

    Handles IDL-crossing features by processing each polygon part separately
    and merging the results into a single data array for statistics calculation.

    Args:
        feature_idx (int): Index of the feature being processed
        feature_id (Union[int, str]): Feature identifier for logging
        wkt (str): Well-Known Text representation of the multipolygon geometry
        aFilename_source_raster (List[str]): List of source raster filenames
        gdal_warp_options_base (Dict[str, Any]): Base GDAL warp options dictionary
        dMissing_value (float): Missing/NoData value for the raster
        iFlag_discrete_in (bool, optional): Flag for discrete data processing. Default is False.
        iFlag_verbose_in (bool, optional): If True, print detailed progress messages.
            If False, only print error messages. Default is False.
        aUnique_value (Optional[List[float]], optional): List of all unique values found across
            the entire raster dataset. Required for consistent percentage calculations in discrete mode.

    Returns:
        Tuple[Optional[np.ndarray], Optional[Any]]: (merged_data_array, merged_geotransform)
        - merged_data_array: 1D array containing all valid data values, None on failure
        - merged_geotransform: Geotransform from first polygon part (dummy value), None on failure

    Raises:
        ValueError: If input parameters are invalid
    """
    # Input validation
    if not isinstance(sWkt, str) or not sWkt.strip():
        logger.error(f"Invalid WKT string for multipolygon feature {iCellid}")
        return None, None

    if not isinstance(aFilename_source_raster, list) or not aFilename_source_raster:
        logger.error(f"Invalid raster filename list for multipolygon feature {iCellid}")
        return None, None

    multipolygon = None
    try:
        # Create and validate multipolygon geometry
        multipolygon = ogr.CreateGeometryFromWkt(sWkt)
        if multipolygon is None:
            logger.error(
                f"Failed to create multipolygon geometry from WKT for feature {iCellid}"
            )
            return None, None

        if not multipolygon.IsValid():
            logger.warning(
                f"Invalid multipolygon geometry for feature {iCellid}, attempting to fix"
            )
            multipolygon = multipolygon.Buffer(0)  # Attempt to fix
            if not multipolygon.IsValid():
                logger.error(
                    f"Cannot fix invalid multipolygon geometry for feature {iCellid}"
                )
                return None, None

        nGeometries = multipolygon.GetGeometryCount()
        if nGeometries == 0:
            logger.warning(f"Multipolygon has no geometry parts for feature {iCellid}")
            return None, None

        if iFlag_verbose_in:
            logger.info(
                f"Processing {nGeometries} polygon parts for IDL-crossing feature {iCellid}"
            )

        merged_data_arrays = []
        merged_transforms: List[Optional[Any]] = []
        successful_parts = 0

        # Process each polygon part separately
        for iPart in range(nGeometries):
            try:
                polygon_part = multipolygon.GetGeometryRef(iPart)
                if polygon_part is None:
                    logger.warning(
                        f"Polygon part {iPart} is None for feature {iCellid}"
                    )
                    continue

                if not polygon_part.IsValid():
                    logger.warning(
                        f"Invalid polygon part {iPart} for feature {iCellid}, attempting to fix"
                    )
                    polygon_part = polygon_part.Buffer(0)
                    if not polygon_part.IsValid():
                        logger.warning(
                            f"Cannot fix polygon part {iPart} for feature {iCellid}, skipping"
                        )
                        continue

                # Process this polygon part - convert geometry to WKT
                polygon_part_wkt = polygon_part.ExportToWkt()
                if not polygon_part_wkt:
                    logger.warning(
                        f"Failed to export WKT for polygon part {iPart} of feature {iCellid}"
                    )
                    continue

                part_result = _process_single_polygon(
                    iFeature_idx,
                    f"{iCellid}_part{iPart}",
                    polygon_part_wkt,
                    aFilename_source_raster,
                    gdal_warp_options_base,
                    dMissing_value,
                    iFlag_discrete_in=iFlag_discrete_in,
                    iFlag_verbose_in=iFlag_verbose_in,
                    aUnique_value=aUnique_value,
                )

                if len(part_result) != 4 or not part_result[2]:
                    logger.warning(
                        f"Failed to process polygon part {iPart} of feature {iCellid}: {part_result[3] if len(part_result) > 3 else 'Unknown error'}"
                    )
                    continue

                # Extract the stats from the result and convert to data array for merging
                part_stats = part_result[3]
                if iFlag_discrete_in:
                    # For discrete data, we need to reconstruct the data array based on percentage information
                    if (
                        isinstance(part_stats, dict)
                        and "count" in part_stats
                        and part_stats["count"] > 0
                    ):
                        if aUnique_value is not None:
                            part_data_list = []
                            total_count = part_stats["count"]
                            # Reconstruct data based on percentages for each unique value
                            for val in aUnique_value:
                                percentage_key = f"percentage_{val}"
                                if percentage_key in part_stats:
                                    percentage = part_stats[percentage_key]
                                    # Calculate count for this value based on percentage
                                    val_count = int(
                                        np.round(percentage * total_count / 100.0)
                                    )
                                    if val_count > 0:
                                        # Add this many instances of the value
                                        part_data_list.extend([val] * val_count)

                            if part_data_list:
                                part_data = np.array(part_data_list)
                                merged_data_arrays.append(part_data)
                                merged_transforms.append(None)
                                successful_parts += 1

                                if iFlag_verbose_in:
                                    logger.debug(
                                        f"Successfully processed discrete part {iPart} of feature {iCellid}: {len(part_data_list)} reconstructed pixels"
                                    )
                            else:
                                if iFlag_verbose_in:
                                    logger.debug(
                                        f"Part {iPart} of feature {iCellid} has no reconstructable discrete data"
                                    )
                        else:
                            # Fallback: use mode value repeated 'count' times
                            mode_val = part_stats.get("mode", 0)
                            part_data = np.full(part_stats["count"], mode_val)
                            merged_data_arrays.append(part_data)
                            merged_transforms.append(None)
                            successful_parts += 1
                    else:
                        if iFlag_verbose_in:
                            logger.debug(
                                f"Part {iPart} of feature {iCellid} has no valid discrete data"
                            )
                else:
                    if (
                        isinstance(part_stats, dict)
                        and "count" in part_stats
                        and "mean" in part_stats
                    ):
                        if part_stats["count"] > 0 and not np.isnan(part_stats["mean"]):
                            # Create a dummy array with the mean value repeated 'count' times
                            # This preserves the statistical properties for merging
                            part_data = np.full(part_stats["count"], part_stats["mean"])
                            merged_data_arrays.append(part_data)
                            # Transform not needed for statistics
                            merged_transforms.append(None)
                            successful_parts += 1

                            if iFlag_verbose_in:
                                logger.debug(
                                    f"Successfully processed part {iPart} of feature {iCellid}: {part_stats['count']} pixels"
                                )
                        else:
                            if iFlag_verbose_in:
                                logger.debug(
                                    f"Part {iPart} of feature {iCellid} has no valid data"
                                )
                    else:
                        logger.warning(
                            f"Invalid stats returned for polygon part {iPart} of feature {iCellid}: {type(part_stats)}"
                        )
                        continue

            except Exception as part_error:
                logger.warning(
                    f"Error processing polygon part {iPart} of feature {iCellid}: {part_error}"
                )
                continue

        if not merged_data_arrays:
            logger.warning(
                f"No polygon parts could be processed for IDL feature {iCellid}"
            )
            return np.array([]), None

        if iFlag_verbose_in:
            logger.info(
                f"Successfully processed {successful_parts}/{nGeometries} parts for IDL feature {iCellid}"
            )

        # Merge the data arrays and transforms
        merged_data, merged_transform = _merge_raster_parts(
            merged_data_arrays,
            merged_transforms,
            iCellid,
            dMissing_value,
            iFlag_verbose_in,
        )

        return merged_data, merged_transform

    except Exception as e:
        logger.error(f"Error processing multipolygon IDL feature {iCellid}: {str(e)}")
        logger.error(f"Traceback: {traceback.format_exc()}")
        return None, None

    finally:
        # Clean up geometry
        try:
            if multipolygon is not None:
                multipolygon = None
        except Exception as e:
            logger.warning(
                f"Error cleaning up multipolygon geometry for feature {iCellid}: {e}"
            )


def _process_task(
    args: Tuple[
        int,
        Union[int, str],
        str,
        List[str],
        Dict[str, Any],
        float,
        bool,
        bool,
        Optional[List[float]],
    ],
) -> Tuple[int, Union[int, str], bool, Union[Dict[str, Any], str]]:
    """
    Module-level worker function for multiprocessing polygon processing.

    Processes a single polygon or multipolygon feature by determining its geometry type
    and calling the appropriate processing function. This function is designed to be
    used with multiprocessing pools.

    Args:
        args (Tuple): Tuple containing:
            - feature_idx (int): Index of the feature being processed
            - cellid (Union[int, str]): Cell identifier for the feature
            - wkt (str): Well-Known Text representation of the geometry
            - aFilename_source_raster (List[str]): List of source raster files
            - gdal_warp_options_base (Dict[str, Any]): GDAL warp options dictionary
            - dMissing_value (float): Missing/NoData value for the raster
            - iFlag_discrete_in (bool): Discrete data processing flag
            - iFlag_verbose_in (bool): Verbose logging flag
            - aUnique_value (Optional[List[float]]): List of all unique values in the raster dataset

    Returns:
        Tuple[int, Union[int, str], bool, Union[Dict[str, float], str]]:
            (feature_idx, cellid, success_flag, stats_dict_or_error_message)
            - feature_idx: Original feature index
            - cellid: Original cell identifier
            - success_flag: True if processing succeeded, False otherwise
            - stats_dict_or_error_message: Statistics dictionary on success, error message on failure

    Note:
        This function handles both POLYGON and MULTIPOLYGON geometries, with special
        handling for International Date Line crossing multipolygons.
    """
    # Unpack arguments with validation
    try:
        (
            feature_idx,
            cellid,
            wkt,
            aFilename_source_raster,
            gdal_warp_options_base,
            dMissing_value,
            iFlag_discrete_in,
            iFlag_verbose_in,
            aUnique_value,
        ) = args
    except (ValueError, TypeError) as e:
        logger.error(f"Invalid arguments passed to _process_task: {e}")
        return -1, "unknown", False, f"Invalid arguments: {str(e)}"

    # Input validation
    if not isinstance(wkt, str) or not wkt.strip():
        return feature_idx, cellid, False, "Invalid WKT string provided"

    if not isinstance(aFilename_source_raster, list) or not aFilename_source_raster:
        return feature_idx, cellid, False, "Invalid or empty raster filename list"

    pPolygon = None
    try:
        # Create and validate geometry
        pPolygon = ogr.CreateGeometryFromWkt(wkt)
        if pPolygon is None:
            return (
                feature_idx,
                cellid,
                False,
                f"Failed to create geometry from WKT for feature {cellid}",
            )

        is_cap, _ = is_polar_cap_polygon(pPolygon)
        if not is_cap and (
            not pPolygon.IsValid() or pPolygon.GetGeometryName() == "GEOMETRYCOLLECTION"
        ):
            if not pPolygon.IsValid():
                logger.warning(
                    f"Invalid geometry for feature {cellid}, attempting to fix"
                )
            valid_polys = _extract_valid_polygons(pPolygon)
            if not valid_polys:
                return (
                    feature_idx,
                    cellid,
                    False,
                    f"Cannot fix invalid geometry for feature {cellid}",
                )
            if len(valid_polys) == 1:
                pPolygon = valid_polys[0]
            else:
                mp = ogr.Geometry(ogr.wkbMultiPolygon)
                for poly_part in valid_polys:
                    mp.AddGeometry(poly_part)
                pPolygon = mp
            wkt = pPolygon.ExportToWkt()

        sGeometry_type = pPolygon.GetGeometryName()

        if iFlag_verbose_in:
            logger.debug(f"Processing {sGeometry_type} geometry for feature {cellid}")

        if sGeometry_type == "POLYGON":
            return _process_single_polygon(
                feature_idx,
                cellid,
                wkt,
                aFilename_source_raster,
                gdal_warp_options_base,
                dMissing_value,
                iFlag_discrete_in,
                iFlag_verbose_in,
                aUnique_value,
            )

        elif sGeometry_type == "MULTIPOLYGON":
            merged_data, merged_transform = _process_multipolygon_idl(
                feature_idx,
                cellid,
                wkt,
                aFilename_source_raster,
                gdal_warp_options_base,
                dMissing_value,
                iFlag_discrete_in,
                iFlag_verbose_in,
                aUnique_value,
            )

            if merged_data is None or (
                isinstance(merged_data, np.ndarray) and merged_data.size == 0
            ):
                # Handle both None and empty array cases - still process as valid but with no data
                logger.warning(
                    f"Multipolygon feature {cellid} has no valid data, but will be included in output"
                )
                # Create empty stats for consistency
                stats: Dict[str, Any]
                if iFlag_discrete_in:
                    stats = {"mode": None, "count": 0}
                    # Add zero percentages for all unique values
                    if aUnique_value is not None:
                        for val in aUnique_value:
                            stats[f"percentage_{val}"] = 0.0
                else:
                    stats = {
                        "mean": None,
                        "min": None,
                        "max": None,
                        "std": None,
                        "count": 0,
                    }
                return feature_idx, cellid, True, stats

            # Calculate statistics for multipolygon data with improved error handling
            try:
                # Handle different missing value types
                if np.isnan(dMissing_value):
                    valid_mask = ~np.isnan(merged_data)
                else:
                    valid_mask = merged_data != dMissing_value

                valid_data = merged_data[valid_mask]

                if len(valid_data) == 0:
                    if iFlag_discrete_in:
                        # Handle case for discrete data with no valid pixels
                        stats = {"mode": None, "count": 0}
                        # Add zero percentages for all unique values
                        if aUnique_value is not None:
                            for val in aUnique_value:
                                stats[f"percentage_{val}"] = 0.0
                    else:
                        stats = {
                            "mean": None,
                            "min": None,
                            "max": None,
                            "std": None,
                            "count": 0,
                        }
                    return feature_idx, cellid, True, stats

                if iFlag_discrete_in:
                    # Handle discrete data statistics
                    local_values, local_counts = np.unique(
                        valid_data, return_counts=True
                    )
                    mode_index = np.argmax(local_counts)

                    stats = {
                        "mode": local_values[mode_index],
                        "count": int(len(valid_data)),
                    }

                    # Calculate percentages for ALL unique values (consistent across polygons)
                    if aUnique_value is not None:
                        total_valid_pixels = len(valid_data)
                        for val in aUnique_value:
                            # Check if this unique value exists in the current multipolygon
                            val_idx = np.where(local_values == val)[0]
                            if len(val_idx) > 0:
                                # Value found in this multipolygon
                                percentage = (
                                    float(local_counts[val_idx[0]])
                                    / total_valid_pixels
                                    * 100.0
                                )
                            else:
                                # Value not found in this multipolygon - 0%
                                percentage = 0.0
                            stats[f"percentage_{val}"] = percentage
                    else:
                        # Fallback: only calculate percentages for locally found values
                        for val, cnt in zip(local_values, local_counts):
                            stats[f"percentage_{val}"] = (
                                float(cnt) / len(valid_data) * 100.0
                            )
                else:
                    # Handle continuous data statistics
                    stats = {
                        "mean": float(np.mean(valid_data)),
                        "min": float(np.min(valid_data)),
                        "max": float(np.max(valid_data)),
                        "std": float(np.std(valid_data)),
                        "count": int(len(valid_data)),
                    }

                if iFlag_verbose_in:
                    logger.debug(
                        f"Computed multipolygon stats for feature {cellid}: {stats['count']} valid pixels"
                    )

                return feature_idx, cellid, True, stats

            except Exception as stats_error:
                logger.error(
                    f"Error computing multipolygon statistics for feature {cellid}: {stats_error}"
                )
                return (
                    feature_idx,
                    cellid,
                    False,
                    f"Statistics computation failed: {str(stats_error)}",
                )
        else:
            logger.error(
                f"Unsupported geometry type for feature {cellid}: {sGeometry_type}"
            )
            return (
                feature_idx,
                cellid,
                False,
                f"Unsupported geometry type: {sGeometry_type}",
            )

    except TimeoutError as e:
        logger.error(f"Timeout processing feature {cellid}: {e}")
        return feature_idx, cellid, False, f"Timeout: {str(e)}"
    except Exception as e:
        logger.error(f"Error processing feature {cellid}: {e}")
        logger.error(f"Traceback: {traceback.format_exc()}")
        return feature_idx, cellid, False, f"Error: {str(e)}"

    finally:
        # Clean up geometry
        try:
            if pPolygon is not None:
                pPolygon = None
        except Exception as e:
            logger.warning(f"Error cleaning up geometry for feature {cellid}: {e}")


def _process_extract_task(
    args: Tuple[
        int,
        Union[int, str],
        str,
        List[str],
        Dict[str, Any],
        float,
        bool,
    ],
) -> Tuple[int, Union[int, str], bool, Union[np.ndarray, str]]:
    """
    Module-level worker function for multiprocessing raster extraction.
    Clips raster to polygon and returns raw valid 1D pixel array.
    """
    try:
        (
            feature_idx,
            cellid,
            wkt,
            aFilename_source_raster,
            gdal_warp_options_base,
            dMissing_value,
            iFlag_verbose_in,
        ) = args
    except (ValueError, TypeError) as e:
        logger.error(f"Invalid arguments passed to _process_extract_task: {e}")
        return -1, "unknown", False, f"Invalid arguments: {str(e)}"

    if not isinstance(wkt, str) or not wkt.strip():
        return feature_idx, cellid, False, "Invalid WKT string provided"

    if not isinstance(aFilename_source_raster, list) or not aFilename_source_raster:
        return feature_idx, cellid, False, "Invalid or empty raster filename list"

    pPolygon = None
    try:
        pPolygon = ogr.CreateGeometryFromWkt(wkt)
        if pPolygon is None:
            return (
                feature_idx,
                cellid,
                False,
                f"Failed to create geometry from WKT for feature {cellid}",
            )

        if not pPolygon.IsValid():
            pPolygon = pPolygon.Buffer(0)
            if pPolygon is None or not pPolygon.IsValid():
                return (
                    feature_idx,
                    cellid,
                    False,
                    f"Cannot fix invalid geometry for feature {cellid}",
                )

        sGeometry_type = pPolygon.GetGeometryName()

        if sGeometry_type == "POLYGON":
            return _clip_single_polygon(
                feature_idx,
                cellid,
                wkt,
                aFilename_source_raster,
                gdal_warp_options_base,
                dMissing_value,
                iFlag_verbose_in,
            )
        elif sGeometry_type == "MULTIPOLYGON":
            merged_data, _ = _process_multipolygon_idl(
                feature_idx,
                cellid,
                wkt,
                aFilename_source_raster,
                gdal_warp_options_base,
                dMissing_value,
                False,
                iFlag_verbose_in,
                None,
            )
            if merged_data is None:
                return feature_idx, cellid, True, np.array([], dtype=np.float32)

            if isinstance(dMissing_value, (int, float)) and np.isnan(dMissing_value):
                valid_mask = ~np.isnan(merged_data)
            else:
                valid_mask = merged_data != dMissing_value

            valid_data = merged_data[valid_mask]
            return feature_idx, cellid, True, valid_data
        else:
            return _clip_single_polygon(
                feature_idx,
                cellid,
                wkt,
                aFilename_source_raster,
                gdal_warp_options_base,
                dMissing_value,
                iFlag_verbose_in,
            )
    except Exception as e:
        error_msg = f"Error extracting feature {cellid}: {str(e)}"
        logger.error(error_msg)
        return feature_idx, cellid, False, error_msg
    finally:
        try:
            if pPolygon is not None:
                pPolygon = None
        except Exception:
            pass


def run_remap(
    sFilename_target_mesh,
    sFilename_source_mesh,
    aFilename_source_raster,
    dArea_min=None,
    iFlag_remap_method_in=1,
    iFlag_stat_in=True,
    iFlag_save_clipped_raster_in=0,
    sFolder_raster_out_in=None,
    iFlag_discrete_in=False,
    iFlag_verbose_in=False,
    iFeature_parallel_threshold=10000,
    sField_unique_id="cellid",
    n_workers=None,
    iFlag_polar_in=0,
    dLatitude_polar_threshold=DEFAULT_POLAR_LATITUDE_THRESHOLD,
    dResolution_ratio_threshold=2.0,
):
    """
    Perform zonal statistics by clipping raster data to mesh polygons.

    Main processing method that extracts raster values for each mesh cell polygon
    and computes statistics (mean, min, max, std, sum, count).

    Args:

        sFilename_vector_out (str): Output vector file path with computed statistics
        sFilename_source_mesh_in (str, optional): Input mesh polygon file.
            Defaults to configured target mesh.
        aFilename_source_raster_in (list, optional): List of source raster files.
            Defaults to configured source rasters.
        iFlag_stat_in (bool, optional): Flag to compute statistics (True=yes, False=no).
            Default is True.
        iFlag_save_clipped_raster_in (int, optional): Flag to save clipped rasters (1=yes, 0=no).
            Default is 0.
        sFolder_raster_out_in (str, optional): Output folder for clipped rasters.
            Required if iFlag_save_clipped_raster_in=1.
        sFormat_in (str, optional): GDAL raster format. Default is 'GTiff'.
        iFlag_verbose_in (bool, optional): If True, print detailed progress messages.
            If False, only print error messages. Default is False.

    Returns:
        None

    Note:
        - Handles IDL-crossing polygons automatically
        - Generates failure report for problematic features
        - Supports multiple input rasters (uses first in list)
    """
    if iFlag_remap_method_in not in [1, 2, 3]:
        logger.error(
            "Invalid remap method specified. Must be 1 (nearest), 2 (bilinear), or 3 (weighted average)."
        )
        return
    iFlag_remap_method = iFlag_remap_method_in

    if iFlag_verbose_in:
        logger.info("run_remap: Starting input file validation...")
    # check input files
    for idx, sFilename_raster in enumerate(aFilename_source_raster):
        if iFlag_verbose_in:
            logger.info(
                f"Checking raster file {idx+1}/{len(aFilename_source_raster)}: {os.path.basename(sFilename_raster)}"
            )
        if os.path.exists(sFilename_raster):
            pass
        else:
            logger.error("The raster file does not exist!")
            return

    if iFlag_verbose_in:
        logger.info(
            f"Checking source mesh file: {os.path.basename(sFilename_source_mesh)}"
        )
    if os.path.exists(sFilename_source_mesh):
        pass
    else:
        logger.error("The vector mesh file does not exist!")
        return
    if iFlag_verbose_in:
        logger.info("Input file validation completed successfully")

    # Determine output vector format from filename extension
    pDriver_vector = get_vector_driver_from_filename(sFilename_target_mesh)

    if os.path.exists(sFilename_target_mesh):
        # remove the file using the vector driver
        # use os to delete first
        try:
            os.remove(sFilename_target_mesh)
        except OSError as e:
            logger.error(f"Error deleting file {sFilename_target_mesh}: {e}")
            # fall back to driver delete if os remove fails
            pDriver_vector.DeleteDataSource(sFilename_target_mesh)

    # get the raster file extension
    # just use the first raster to get the extension
    sFilename_raster = aFilename_source_raster[0]
    sExtension = os.path.splitext(sFilename_raster)[1].lstrip(".")
    sName = os.path.basename(sFilename_raster)
    sRasterName_no_extension = os.path.splitext(sName)[0]

    if iFlag_verbose_in:
        logger.info(
            "run_remap: Reading raster metadata and determining processing bounds..."
        )

    # get the highest resolution raster to determine the pixel size
    dPixelWidth = None
    pPixelHeight = None
    sRaster_source_srs = None
    for sFilename_raster in aFilename_source_raster:
        # use SRaster class to read the raster info
        pRaster = SRaster(sFilename_in=sFilename_raster)
        pRaster.read_metadata()
        if dPixelWidth is None or pRaster.dResolution_x < dPixelWidth:
            dPixelWidth = pRaster.dResolution_x
        if pPixelHeight is None or abs(pRaster.dResolution_y) < abs(pPixelHeight):
            pPixelHeight = pRaster.dResolution_y
        if sRaster_source_srs is None and pRaster.pSpatialRef_wkt:
            sRaster_source_srs = pRaster.pSpatialRef_wkt
        dMissing_value = pRaster.dNoData

    pSpatialRef_raster = osr.SpatialReference()
    if sRaster_source_srs is not None:
        if sRaster_source_srs.startswith("GEOGCS") or sRaster_source_srs.startswith(
            "PROJCS"
        ):
            try:
                pSpatialRef_raster.ImportFromWkt(sRaster_source_srs)
            except Exception:
                pSpatialRef_raster.ImportFromEPSG(4326)
        else:
            try:
                pSpatialRef_raster.SetFromUserInput(sRaster_source_srs)
            except Exception:
                pSpatialRef_raster.ImportFromEPSG(4326)
    else:
        pSpatialRef_raster.ImportFromEPSG(4326)

    try:
        sRaster_source_srs = pSpatialRef_raster.ExportToWkt()
    except Exception:
        pass

    is_raster_geographic = True
    if hasattr(pSpatialRef_raster, "IsGeographic"):
        try:
            is_raster_geographic = bool(pSpatialRef_raster.IsGeographic())
        except Exception:
            is_raster_geographic = True

    raster_linear_units = 1.0
    if hasattr(pSpatialRef_raster, "GetLinearUnits"):
        try:
            units = pSpatialRef_raster.GetLinearUnits()
            if units > 0:
                raster_linear_units = float(units)
        except Exception:
            raster_linear_units = 1.0

    if iFlag_verbose_in:
        logger.info("run_remap: Opening mesh dataset and analyzing features...")

    aPolygon, aArea, sProjection_source_wkt = get_polygon_list(
        sFilename_source_mesh, iFlag_verbose_in, sField_unique_id
    )
    if aPolygon is None or len(aPolygon) == 0:
        logger.error("Failed to load polygon features from mesh dataset")
        return

    # If dArea_min was not supplied or is non-positive, compute it from the mesh polygons
    if dArea_min is None or dArea_min <= 0:
        valid_areas = [a for a in aArea if a > 0]
        if valid_areas:
            dArea_min = float(min(valid_areas))
        else:
            dArea_min = 1.0

    pSpatialRef_target = osr.SpatialReference()
    if sProjection_source_wkt:
        pSpatialRef_target.ImportFromWkt(sProjection_source_wkt)
    else:
        pSpatialRef_target.ImportFromEPSG(4326)

    # Map user-specified remap method to GDAL Warp resampling algorithm
    if iFlag_remap_method == 1:
        sRemap_method = "near"
    elif iFlag_remap_method == 2:
        sRemap_method = "bilinear"
    elif iFlag_remap_method == 3:
        sRemap_method = "average"
    else:
        sRemap_method = "near"
    if iFlag_verbose_in:
        logger.info(f"Using remap method: {sRemap_method}")

    # Check if raster resolution is too coarse compared to mesh cell resolution.
    # When mesh/raster resolution ratio < dResolution_ratio_threshold, resample the
    # source raster upfront to a finer resolution using nearest-neighbor resampling
    # so every mesh cell contains sufficient pixel centers before extraction.
    dMesh_characteristic_size = np.sqrt(dArea_min)
    dRaster_resolution = max(abs(dPixelWidth), abs(pPixelHeight))

    if is_raster_geographic:
        dRaster_resolution_meter = degree_to_meter(dRaster_resolution)
        dMesh_characteristic_size_units = meter_to_degree(dMesh_characteristic_size)
    else:
        dRaster_resolution_meter = dRaster_resolution * raster_linear_units
        dMesh_characteristic_size_units = (
            dMesh_characteristic_size / raster_linear_units
        )

    bNeed_resample, dTarget_res = _determine_optimal_resampling(
        dArea_min,
        dPixelWidth,
        abs(pPixelHeight),
        iFlag_verbose_in,
        dResolution_ratio_threshold=dResolution_ratio_threshold,
        is_geographic=is_raster_geographic,
        dLinear_units=raster_linear_units,
    )

    aFilename_to_process = list(aFilename_source_raster)
    aTemporary_resampled_files = []

    if bNeed_resample and dTarget_res is not None:
        sResample_alg = "near"

        if iFlag_verbose_in:
            if is_raster_geographic:
                logger.info(
                    f"Raster resolution ({dRaster_resolution:.6f} deg / {dRaster_resolution_meter:.1f} m) "
                    f"is too coarse for mesh ({dMesh_characteristic_size_units:.6f} deg / {dMesh_characteristic_size:.1f} m). "
                    f"Resampling source raster to {dTarget_res:.6f} degrees via pyearth.resample_raster (near) before extraction..."
                )
            else:
                logger.info(
                    f"Raster resolution ({dRaster_resolution:.2f} units / {dRaster_resolution_meter:.1f} m) "
                    f"is too coarse for mesh ({dMesh_characteristic_size_units:.2f} units / {dMesh_characteristic_size:.1f} m). "
                    f"Resampling source raster to {dTarget_res:.2f} units via pyearth.resample_raster (near) before extraction..."
                )

        aFilename_to_process = []
        base_dir = os.path.dirname(os.path.abspath(sFilename_target_mesh))
        if not os.path.exists(base_dir):
            base_dir = os.path.dirname(os.path.abspath(sFilename_source_mesh))

        for idx_r, sFilename_r in enumerate(aFilename_source_raster):
            base_name = os.path.splitext(os.path.basename(sFilename_r))[0]
            sFilename_resampled = os.path.join(
                base_dir, f"_temp_resampled_{base_name}_{idx_r}_{os.getpid()}.tif"
            )

            pRaster_src = SRaster(sFilename_in=sFilename_r)
            pRaster_src.read_metadata()
            iData_type = (
                pRaster_src.eType if pRaster_src.eType is not None else gdal.GDT_Float32
            )
            dNoData_src = (
                pRaster_src.dNoData if pRaster_src.dNoData is not None else -9999.0
            )

            if dMissing_value is None and dNoData_src is not None:
                dMissing_value = dNoData_src

            resample_raster(
                sFilename_r,
                sFilename_resampled,
                abs(dTarget_res),
                abs(dTarget_res),
                pProjection_target_in=sRaster_source_srs,
                iData_type=iData_type,
                sResampleAlg=sResample_alg,
                dMissing_value_source=dNoData_src,
                dMissing_value_target=dNoData_src,
                iFlag_overwrite=True,
                iFlag_verbose=iFlag_verbose_in,
            )

            aFilename_to_process.append(sFilename_resampled)
            aTemporary_resampled_files.append(sFilename_resampled)

        dPixelWidth = dTarget_res
        pPixelHeight = dTarget_res
        dRaster_resolution_meter = (
            degree_to_meter(dTarget_res)
            if is_raster_geographic
            else dTarget_res * raster_linear_units
        )

    # create a polygon feature to save the output
    # Use wkbUnknown when multipolygons are present (except ESRI Shapefile, which
    # stores both Polygon and MultiPolygon under wkbPolygon) so drivers like
    # GeoJSON/FlatGeobuf/GPKG preserve MultiPolygon geometries cleanly.
    pDataset_out = pDriver_vector.CreateDataSource(sFilename_target_mesh)
    has_multipolygon = any(
        isinstance(wkt, str) and wkt.lstrip().upper().startswith("MULTIPOLYGON")
        for _, wkt in aPolygon
    )
    out_geom_type = (
        ogr.wkbUnknown
        if has_multipolygon and pDriver_vector.GetName() != "ESRI Shapefile"
        else ogr.wkbPolygon
    )
    pLayer_out = pDataset_out.CreateLayer("uraster", pSpatialRef_target, out_geom_type)
    pLayer_defn_out = pLayer_out.GetLayerDefn()
    pFeature_out = ogr.Feature(pLayer_defn_out)

    # add id, area and mean, min, max, std of the raster
    pLayer_out.CreateField(ogr.FieldDefn(sField_unique_id, ogr.OFTInteger))
    # define a field
    pField = ogr.FieldDefn("area", ogr.OFTReal)
    pField.SetWidth(32)
    pField.SetPrecision(2)
    pLayer_out.CreateField(pField)

    # in the future, we will also copy other attributes from the input geojson file
    if iFlag_discrete_in:
        # we might need to get the unique values first to create the fields
        aUnique_value = get_unique_values_from_rasters(
            aFilename_to_process,
            dMissing_value,
            band_index=1,
            iFlag_verbose_in=iFlag_verbose_in,
        )
        nValues = len(aUnique_value)
        logger.info(f"Found {nValues} unique values in raster")
        pLayer_out.CreateField(ogr.FieldDefn("mode", ogr.OFTInteger))
        pLayer_out.CreateField(ogr.FieldDefn("count", ogr.OFTInteger))
        for val in aUnique_value:
            field_name = f"percentage_{int(val)}"
            pLayer_out.CreateField(ogr.FieldDefn(field_name, ogr.OFTReal))
    else:
        pLayer_out.CreateField(ogr.FieldDefn("mean", ogr.OFTReal))
        if iFlag_stat_in:
            pLayer_out.CreateField(ogr.FieldDefn("min", ogr.OFTReal))
            pLayer_out.CreateField(ogr.FieldDefn("max", ogr.OFTReal))
            pLayer_out.CreateField(ogr.FieldDefn("std", ogr.OFTReal))
        else:
            pass

    options = ["COMPRESS=DEFLATE", "PREDICTOR=2"]  # reserved for future use

    # Pre-compute GDAL options to avoid repeated object creation
    # sRemap_method was already determined above based on resolution comparison
    gdal_warp_options_base = {
        "cropToCutline": True,
        "xRes": dPixelWidth,
        "yRes": abs(pPixelHeight),
        "dstSRS": sRaster_source_srs,
        "format": "MEM",
        "resampleAlg": sRemap_method,
        "srcSRS": sRaster_source_srs,
        "cutlineSRS": pSpatialRef_target.ExportToWkt(),
        "warpOptions": ["CUTLINE_ALL_TOUCHED=FALSE"],
        "dLatitude_polar_threshold": dLatitude_polar_threshold,
        "dRaster_resolution_meter": dRaster_resolution_meter,
        "is_raster_geographic": is_raster_geographic,
    }

    logger.info("run_remap: Starting main feature processing loop...")

    # use multiprocessing to speed up the processing
    start_time = time.time()
    successful_features = 0
    failed_features = []

    # Prepare a serializable copy of warp options (convert CRS objects to WKT if needed)
    gdal_warp_options_serial = gdal_warp_options_base.copy()
    for key in ["dstSRS", "srcSRS", "cutlineSRS"]:
        if key in gdal_warp_options_serial and hasattr(
            gdal_warp_options_serial[key], "ExportToWkt"
        ):
            try:
                gdal_warp_options_serial[key] = gdal_warp_options_serial[
                    key
                ].ExportToWkt()
            except Exception:
                gdal_warp_options_serial[key] = str(gdal_warp_options_serial[key])

    n_features = len(aPolygon)

    # Detect if running in Jupyter/IPython notebook environment.
    # Import lazily: pyearthviz3d is an optional (3D-visualization) dependency,
    # so the core remap must not require it. Absent it, assume not-a-notebook.
    try:
        from pyearthviz3d.geovista.utility import is_running_in_notebook

        in_notebook = is_running_in_notebook()
    except Exception:
        in_notebook = False

    # Handle notebook environment multiprocessing limitations
    if in_notebook:
        logger.info("Detected Jupyter notebook environment")
        import multiprocessing

        current_method = multiprocessing.get_start_method(allow_none=True)

        if current_method == "spawn" or (
            current_method is None and platform.system() in ["Darwin", "Windows"]
        ):
            # 'spawn' method doesn't work well in notebooks
            logger.warning(
                f"Current multiprocessing start method is '{current_method or 'spawn (default)'}' "
                "which is incompatible with Jupyter notebooks"
            )
            logger.warning(
                "Attempting to switch to 'fork' method for notebook compatibility "
                "(Note: 'fork' has known limitations with GDAL)"
            )

            try:
                # Try to set fork method
                multiprocessing.set_start_method("fork", force=True)
                logger.info("Successfully set multiprocessing method to 'fork'")
                logger.warning(
                    "Using 'fork' method: be aware of potential GDAL thread-safety issues. "
                    "For production use, consider running as a standalone script with 'spawn' method."
                )
            except RuntimeError as e:
                # Cannot change start method (already set)
                logger.warning(f"Could not change multiprocessing start method: {e}")
                logger.warning(
                    f"Forcing serial processing for notebook safety. "
                    f"To enable parallel processing, restart the kernel and set multiprocessing "
                    f"start method to 'fork' before importing uraster."
                )
                # Force serial processing by making threshold very high
                iFeature_parallel_threshold = n_features + 1
        elif current_method == "fork":
            logger.info(
                f"Multiprocessing start method is 'fork' - compatible with notebooks but "
                f"has known thread-safety limitations with GDAL"
            )
        else:
            logger.info(f"Multiprocessing start method: {current_method}")

    max_workers = get_safe_max_workers(n_workers, n_features)
    logger.info(
        f"Preparing to process {n_features} features (parallel threshold={iFeature_parallel_threshold}, workers={max_workers})"
    )

    # Build ordered task list (keeps original order)
    tasks = []
    # Pass aUnique_value only if discrete mode is enabled
    unique_values_param = aUnique_value if iFlag_discrete_in else None
    for idx, (cellid, wkt) in enumerate(aPolygon):
        tasks.append(
            (
                idx,
                cellid,
                wkt,
                aFilename_to_process,
                gdal_warp_options_serial,
                dMissing_value,
                iFlag_discrete_in,
                iFlag_verbose_in,
                unique_values_param,
            )
        )

    # Choose serial or parallel processing based on threshold and safe worker count
    if n_features <= iFeature_parallel_threshold or max_workers <= 1:
        if max_workers <= 1:
            logger.info("Worker count is 1; using serial processing")
        else:
            logger.info(
                f"Feature count ({n_features}) <= threshold ({iFeature_parallel_threshold}); using serial processing"
            )
        for task in tasks:
            feature_idx, cellid, success, payload = _process_task(task)
            if not success:
                failed_features.append(
                    {"feature_id": cellid, "error": payload, "envelope": None}
                )
                if iFlag_verbose_in:
                    logger.warning(f"Feature {cellid} failed: {payload}")
                continue

            # payload is stats dict
            stats = payload
            try:
                # write feature geometry and attributes to output layer
                pFeature_out = ogr.Feature(pLayer_defn_out)
                # set geometry from WKT (flatten to 2D to match 2D output layer)
                geom = ogr.CreateGeometryFromWkt(aPolygon[feature_idx][1])
                if geom is not None:
                    geom.FlattenTo2D()
                pFeature_out.SetGeometry(geom)
                pFeature_out.SetField(sField_unique_id, int(cellid))
                pFeature_out.SetField("area", aArea[feature_idx])
                if iFlag_discrete_in:
                    # Populate the 'mode' field with the mode (most frequent value) or NULL if empty
                    mode_val = stats.get("mode", None)
                    _set_feature_field(pFeature_out, "mode", mode_val, is_integer=True)
                    pFeature_out.SetField("count", int(stats.get("count", 0)))
                    # Populate the percentage fields for each unique value
                    for val in aUnique_value:
                        field_name = f"percentage_{int(val)}"
                        percentage = stats.get(f"percentage_{val}", 0.0)
                        pFeature_out.SetField(field_name, float(percentage))
                else:
                    _set_feature_field(pFeature_out, "mean", stats.get("mean", None))
                    if iFlag_stat_in:
                        _set_feature_field(pFeature_out, "min", stats.get("min", None))
                        _set_feature_field(pFeature_out, "max", stats.get("max", None))
                        _set_feature_field(pFeature_out, "std", stats.get("std", None))
                pLayer_out.CreateFeature(pFeature_out)
                pFeature_out = None
                successful_features += 1
            except Exception as e:
                failed_features.append(
                    {"feature_id": cellid, "error": str(e), "envelope": None}
                )
                logger.error(f"Failed writing feature {cellid}: {e}")
    else:
        logger.info(
            f"Feature count ({n_features}) > threshold ({iFeature_parallel_threshold}); using multiprocessing with {max_workers} workers"
        )
        # Use ProcessPoolExecutor.map to preserve task order in results
        with ProcessPoolExecutor(max_workers=max_workers) as exe:
            # exe.map will yield results in same order as tasks
            for result in exe.map(_process_task, tasks):
                feature_idx, cellid, success, payload = result

                if not success:
                    failed_features.append(
                        {"feature_id": cellid, "error": payload, "envelope": None}
                    )
                    if iFlag_verbose_in:
                        logger.warning(f"Feature {cellid} failed: {payload}")
                    continue

                # payload is stats dict
                stats = payload
                try:
                    # write feature geometry and attributes to output layer
                    pFeature_out = ogr.Feature(pLayer_defn_out)
                    # set geometry from WKT (flatten to 2D to match 2D output layer)
                    geom = ogr.CreateGeometryFromWkt(aPolygon[feature_idx][1])
                    if geom is not None:
                        geom.FlattenTo2D()
                    pFeature_out.SetGeometry(geom)
                    pFeature_out.SetField(sField_unique_id, int(cellid))
                    pFeature_out.SetField("area", aArea[feature_idx])
                    if iFlag_discrete_in:
                        # Populate the 'mode' field with the mode (most frequent value) or NULL if empty
                        mode_val = stats.get("mode", None)
                        _set_feature_field(
                            pFeature_out, "mode", mode_val, is_integer=True
                        )
                        pFeature_out.SetField("count", int(stats.get("count", 0)))
                        # Populate the percentage fields for each unique value
                        for val in aUnique_value:
                            field_name = f"percentage_{int(val)}"
                            percentage = stats.get(f"percentage_{val}", 0.0)
                            pFeature_out.SetField(field_name, float(percentage))
                    else:
                        _set_feature_field(
                            pFeature_out, "mean", stats.get("mean", None)
                        )
                        if iFlag_stat_in:
                            _set_feature_field(
                                pFeature_out, "min", stats.get("min", None)
                            )
                            _set_feature_field(
                                pFeature_out, "max", stats.get("max", None)
                            )
                            _set_feature_field(
                                pFeature_out, "std", stats.get("std", None)
                            )
                    pLayer_out.CreateFeature(pFeature_out)
                    pFeature_out = None
                    successful_features += 1
                except Exception as e:
                    failed_features.append(
                        {"feature_id": cellid, "error": str(e), "envelope": None}
                    )
                    logger.error(f"Failed writing feature {cellid}: {e}")

    # end multiprocessing block

    # flush and close output
    pDataset_out.FlushCache()
    pDataset_out = None

    # Clean up spatial reference objects to prevent memory leaks
    pSpatialRef_target = None

    # Report processing summary
    total_time = time.time() - start_time
    if iFlag_verbose_in:
        logger.info(f"Processing completed in {total_time:.2f} seconds")
        logger.info(f"Successfully processed: {successful_features} features")
        logger.info(f"Failed features: {len(failed_features)}")

    if failed_features:
        if iFlag_verbose_in:
            logger.warning("Failed features summary:")
            for failed in failed_features[:10]:  # Show first 10 failures
                logger.warning(f"  Feature {failed['feature_id']}: {failed['error']}")
            if len(failed_features) > 10:
                logger.warning(f"  ... and {len(failed_features) - 10} more failures")

        # Save failure report to file
        # Generate failure report filename by replacing extension with '_failures.log'
        base_name = os.path.splitext(sFilename_target_mesh)[0]
        failure_report_file = f"{base_name}_failures.log"
        try:
            with open(failure_report_file, "w") as f:
                f.write(f"Processing failure report - {time.ctime()}\n")
                f.write(f"Total features processed: {len(aPolygon)}\n")
                f.write(f"Successful: {successful_features}\n")
                f.write(f"Failed: {len(failed_features)}\n\n")
                for failed in failed_features:
                    f.write(f"Feature {failed['feature_id']}: {failed['error']}\n")
                    f.write(f"  Envelope: {failed['envelope']}\n\n")
            if iFlag_verbose_in:
                logger.info(f"Failure report saved to: {failure_report_file}")
        except Exception as e:
            logger.error(f"Could not save failure report: {e}")

    # Clean up temporary resampled raster files if any were generated
    for sTempFile in aTemporary_resampled_files:
        if os.path.exists(sTempFile):
            try:
                os.remove(sTempFile)
            except OSError as e:
                logger.warning(
                    f"Could not remove temporary resampled file {sTempFile}: {e}"
                )

    return


def extract_raster_by_polygon(
    wkt: str,
    aFilename_source_raster: List[str],
    sProjection_target_wkt: str = "EPSG:4326",
    dMissing_value: Optional[float] = None,
    iFlag_verbose_in: bool = False,
) -> np.ndarray:
    """
    Extract raw valid raster pixel data array for a single polygon WKT.

    Parameters
    ----------
    wkt : str
        Well-Known Text geometry of the polygon.
    aFilename_source_raster : List[str]
        List of raster file paths.
    sProjection_target_wkt : str
        Spatial reference WKT or EPSG string for cutline. Default is "EPSG:4326".
    dMissing_value : Optional[float]
        NoData value to mask out. If None, read from raster metadata.
    iFlag_verbose_in : bool
        Verbose logging flag.

    Returns
    -------
    np.ndarray
        1D NumPy array of valid pixels falling within the polygon.
    """
    if not isinstance(aFilename_source_raster, list):
        aFilename_source_raster = [aFilename_source_raster]

    pRaster = SRaster(sFilename_in=aFilename_source_raster[0])
    pRaster.read_metadata()
    dPixelWidth = pRaster.dResolution_x
    pPixelHeight = pRaster.dResolution_y
    sRaster_source_srs = pRaster.pSpatialRef_wkt or "EPSG:4326"
    if dMissing_value is None:
        dMissing_value = pRaster.dNoData if pRaster.dNoData is not None else -9999.0

    gdal_warp_options = {
        "cropToCutline": True,
        "xRes": dPixelWidth,
        "yRes": abs(pPixelHeight),
        "dstSRS": sRaster_source_srs,
        "format": "MEM",
        "resampleAlg": "near",
        "srcSRS": sRaster_source_srs,
        "cutlineSRS": sProjection_target_wkt,
        "warpOptions": ["CUTLINE_ALL_TOUCHED=FALSE"],
    }

    _, _, success, res = _clip_single_polygon(
        0,
        0,
        wkt,
        aFilename_source_raster,
        gdal_warp_options,
        dMissing_value,
        iFlag_verbose_in,
    )
    if success and isinstance(res, np.ndarray):
        return res
    return np.array([], dtype=np.float32)


def extract_raster_by_mesh(
    sFilename_source_mesh: str,
    aFilename_source_raster: List[str],
    dArea_min: Optional[float] = None,
    iFlag_remap_method_in: int = 1,
    sField_unique_id: str = "cellid",
    n_workers: Optional[int] = None,
    iFeature_parallel_threshold: int = 10000,
    iFlag_verbose_in: bool = False,
    iFlag_polar_in: int = 0,
    dLatitude_polar_threshold: float = DEFAULT_POLAR_LATITUDE_THRESHOLD,
    dResolution_ratio_threshold: float = 2.0,
) -> Dict[Union[int, str], np.ndarray]:
    """
    Extract raw valid raster pixel arrays for each polygon in the mesh.

    Parameters
    ----------
    sFilename_source_mesh : str
        Input mesh polygon file (GeoJSON, FlatGeobuf, Shapefile, etc.).
    aFilename_source_raster : List[str]
        List of source raster filenames (e.g. DEM GeoTIFFs).
    dArea_min : Optional[float]
        Minimum polygon area in square degrees. If None, computed from mesh.
    iFlag_remap_method_in : int
        Remap method (1=nearest, 2=bilinear, 3=average). Default is 1.
    sField_unique_id : str
        Unique identifier field for each mesh cell. Default is "cellid".
    n_workers : Optional[int]
        Number of parallel workers. If None, auto-detected safely.
    iFeature_parallel_threshold : int
        Threshold number of features to trigger multiprocessing. Default is 10000.
    iFlag_verbose_in : bool
        Verbose logging flag.

    Returns
    -------
    Dict[Union[int, str], np.ndarray]
        Mapping from cell ID to 1D NumPy array of valid pixel values inside each polygon.
    """
    if iFlag_remap_method_in not in [1, 2, 3]:
        logger.error(
            "Invalid remap method specified. Must be 1 (nearest), 2 (bilinear), or 3 (weighted average)."
        )
        return {}

    iFlag_remap_method = iFlag_remap_method_in

    for idx, sFilename_raster in enumerate(aFilename_source_raster):
        if not os.path.exists(sFilename_raster):
            logger.error(f"The raster file does not exist: {sFilename_raster}")
            return {}

    if not os.path.exists(sFilename_source_mesh):
        logger.error(f"The vector mesh file does not exist: {sFilename_source_mesh}")
        return {}

    dPixelWidth: Optional[float] = None
    pPixelHeight: Optional[float] = None
    sRaster_source_srs: Optional[str] = None
    dMissing_value: Optional[float] = None
    for sFilename_raster in aFilename_source_raster:
        pRaster = SRaster(sFilename_in=sFilename_raster)
        pRaster.read_metadata()
        if pRaster.dResolution_x is not None:
            if dPixelWidth is None or pRaster.dResolution_x < dPixelWidth:
                dPixelWidth = pRaster.dResolution_x
        if pRaster.dResolution_y is not None:
            if pPixelHeight is None or abs(pRaster.dResolution_y) < abs(pPixelHeight):
                pPixelHeight = pRaster.dResolution_y
        if sRaster_source_srs is None and pRaster.pSpatialRef_wkt:
            sRaster_source_srs = pRaster.pSpatialRef_wkt
        if pRaster.dNoData is not None:
            dMissing_value = pRaster.dNoData

    pSpatialRef_raster = osr.SpatialReference()
    if sRaster_source_srs is not None:
        if sRaster_source_srs.startswith("GEOGCS") or sRaster_source_srs.startswith(
            "PROJCS"
        ):
            try:
                pSpatialRef_raster.ImportFromWkt(sRaster_source_srs)
            except Exception:
                pSpatialRef_raster.ImportFromEPSG(4326)
        else:
            try:
                pSpatialRef_raster.SetFromUserInput(sRaster_source_srs)
            except Exception:
                pSpatialRef_raster.ImportFromEPSG(4326)
    else:
        pSpatialRef_raster.ImportFromEPSG(4326)

    try:
        sRaster_source_srs = pSpatialRef_raster.ExportToWkt()
    except Exception:
        pass

    is_raster_geographic = True
    if hasattr(pSpatialRef_raster, "IsGeographic"):
        try:
            is_raster_geographic = bool(pSpatialRef_raster.IsGeographic())
        except Exception:
            is_raster_geographic = True

    raster_linear_units = 1.0
    if hasattr(pSpatialRef_raster, "GetLinearUnits"):
        try:
            units = pSpatialRef_raster.GetLinearUnits()
            if units > 0:
                raster_linear_units = float(units)
        except Exception:
            raster_linear_units = 1.0

    if dPixelWidth is None or pPixelHeight is None:
        logger.error("Could not determine raster pixel resolution")
        return {}

    dMissing_value_val: float = (
        float(dMissing_value) if dMissing_value is not None else -9999.0
    )

    polygon_data = get_polygon_list(
        sFilename_source_mesh, iFlag_verbose_in, sField_unique_id
    )
    if polygon_data is None:
        logger.error("Failed to load polygon features from mesh dataset")
        return {}

    aPolygon, aArea, sProjection_source_wkt = polygon_data
    if len(aPolygon) == 0:
        logger.error("Failed to load polygon features from mesh dataset")
        return {}

    if dArea_min is None or dArea_min <= 0:
        valid_areas = [a for a in aArea if a > 0]
        if valid_areas:
            dArea_min = float(min(valid_areas))
        else:
            dArea_min = 1.0

    pSpatialRef_target = osr.SpatialReference()
    if sProjection_source_wkt:
        pSpatialRef_target.ImportFromWkt(sProjection_source_wkt)
    else:
        pSpatialRef_target.ImportFromEPSG(4326)

    if iFlag_remap_method == 1:
        sRemap_method = "near"
    elif iFlag_remap_method == 2:
        sRemap_method = "bilinear"
    elif iFlag_remap_method == 3:
        sRemap_method = "average"
    else:
        sRemap_method = "near"

    dMesh_characteristic_size = np.sqrt(dArea_min)
    dRaster_resolution = max(abs(dPixelWidth), abs(pPixelHeight))

    if is_raster_geographic:
        dRaster_resolution_meter = degree_to_meter(dRaster_resolution)
        dMesh_characteristic_size_units = meter_to_degree(dMesh_characteristic_size)
    else:
        dRaster_resolution_meter = dRaster_resolution * raster_linear_units
        dMesh_characteristic_size_units = (
            dMesh_characteristic_size / raster_linear_units
        )

    bNeed_resample, dTarget_res = _determine_optimal_resampling(
        dArea_min,
        dPixelWidth,
        abs(pPixelHeight),
        iFlag_verbose_in,
        dResolution_ratio_threshold=dResolution_ratio_threshold,
        is_geographic=is_raster_geographic,
        dLinear_units=raster_linear_units,
    )

    aFilename_to_process = list(aFilename_source_raster)
    aTemporary_resampled_files = []

    if bNeed_resample and dTarget_res is not None:
        sResample_alg = "near"
        aFilename_to_process = []
        base_dir = os.path.dirname(os.path.abspath(sFilename_source_mesh))

        for idx_r, sFilename_r in enumerate(aFilename_source_raster):
            base_name = os.path.splitext(os.path.basename(sFilename_r))[0]
            sFilename_resampled = os.path.join(
                base_dir, f"_temp_resampled_{base_name}_{idx_r}_{os.getpid()}.tif"
            )
            pRaster_src = SRaster(sFilename_in=sFilename_r)
            pRaster_src.read_metadata()
            iData_type = (
                pRaster_src.eType if pRaster_src.eType is not None else gdal.GDT_Float32
            )
            dNoData_src = (
                pRaster_src.dNoData if pRaster_src.dNoData is not None else -9999.0
            )
            if dMissing_value is None and dNoData_src is not None:
                dMissing_value = dNoData_src
                dMissing_value_val = float(dNoData_src)
            resample_raster(
                sFilename_r,
                sFilename_resampled,
                abs(dTarget_res),
                abs(dTarget_res),
                pProjection_target_in=sRaster_source_srs,
                iData_type=iData_type,
                sResampleAlg=sResample_alg,
                dMissing_value_source=dNoData_src,
                dMissing_value_target=dNoData_src,
                iFlag_overwrite=True,
                iFlag_verbose=iFlag_verbose_in,
            )
            aFilename_to_process.append(sFilename_resampled)
            aTemporary_resampled_files.append(sFilename_resampled)

        dPixelWidth = dTarget_res
        pPixelHeight = dTarget_res
        dRaster_resolution_meter = (
            degree_to_meter(dTarget_res)
            if is_raster_geographic
            else dTarget_res * raster_linear_units
        )

    gdal_warp_options_base = {
        "cropToCutline": True,
        "xRes": dPixelWidth,
        "yRes": abs(pPixelHeight),
        "dstSRS": sRaster_source_srs,
        "format": "MEM",
        "resampleAlg": sRemap_method,
        "srcSRS": sRaster_source_srs,
        "cutlineSRS": pSpatialRef_target.ExportToWkt(),
        "warpOptions": ["CUTLINE_ALL_TOUCHED=FALSE"],
        "dLatitude_polar_threshold": dLatitude_polar_threshold,
        "dRaster_resolution_meter": dRaster_resolution_meter,
        "is_raster_geographic": is_raster_geographic,
    }

    gdal_warp_options_serial = gdal_warp_options_base.copy()
    for key in ["dstSRS", "srcSRS", "cutlineSRS"]:
        if key in gdal_warp_options_serial and hasattr(
            gdal_warp_options_serial[key], "ExportToWkt"
        ):
            try:
                gdal_warp_options_serial[key] = gdal_warp_options_serial[
                    key
                ].ExportToWkt()
            except Exception:
                gdal_warp_options_serial[key] = str(gdal_warp_options_serial[key])

    n_features = len(aPolygon)
    max_workers = get_safe_max_workers(n_workers, n_features)

    tasks: List[
        Tuple[
            int,
            Union[int, str],
            str,
            List[str],
            Dict[str, Any],
            float,
            bool,
        ]
    ] = []
    for idx, (cellid, wkt) in enumerate(aPolygon):
        tasks.append(
            (
                idx,
                cellid,
                wkt,
                aFilename_to_process,
                gdal_warp_options_serial,
                dMissing_value_val,
                iFlag_verbose_in,
            )
        )

    results_dict: Dict[Union[int, str], np.ndarray] = {}

    try:
        if n_features <= iFeature_parallel_threshold or max_workers <= 1:
            for task in tasks:
                _, cellid, success, payload = _process_extract_task(task)
                if success and isinstance(payload, np.ndarray):
                    results_dict[cellid] = payload
                else:
                    results_dict[cellid] = np.array([], dtype=np.float32)
        else:
            with ProcessPoolExecutor(max_workers=max_workers) as exe:
                for result in exe.map(_process_extract_task, tasks):
                    _, cellid, success, payload = result
                    if success and isinstance(payload, np.ndarray):
                        results_dict[cellid] = payload
                    else:
                        results_dict[cellid] = np.array([], dtype=np.float32)
    finally:
        for sTempFile in aTemporary_resampled_files:
            if os.path.exists(sTempFile):
                try:
                    os.remove(sTempFile)
                except OSError:
                    pass

    return results_dict
