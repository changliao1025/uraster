import logging
import os
import traceback
from typing import Any, Dict, List, Optional, Tuple, Union

import numpy as np
from numpy.typing import NDArray
from osgeo import gdal, ogr, osr
from pyearth.gis.gdal.gdal_vector_format_support import get_vector_driver_from_filename
from pyearth.gis.geometry.calculate_polygon_area import calculate_polygon_area
from pyearth.gis.geometry.extract_unique_vertices_and_connectivity import (
    extract_unique_vertices_and_connectivity,
)
from pyearth.gis.idl_handler import IdlHandler, IdlResult, IdlStrategy
from pyearth.gis.location.get_geometry_coordinates import get_geometry_coordinates

try:
    from pyearth.gis.polar_handler import polygon_includes_pole
except ImportError:
    polygon_includes_pole = None

from uraster.classes.sraster import SRaster

gdal.UseExceptions()


crs = "EPSG:4326"
POLAR_NORTH_EPSG = 3995  # WGS 84 / Arctic Polar Stereographic
POLAR_SOUTH_EPSG = 3031  # WGS 84 / Antarctic Polar Stereographic
DEFAULT_POLAR_LATITUDE_THRESHOLD = 60.0  # Degrees


def is_polar_spatial_reference(
    srs: Union[osr.SpatialReference, str, None],
) -> Tuple[bool, Optional[str]]:
    """
    Check if a spatial reference corresponds to a polar projection.

    Args:
        srs: Spatial reference as osr.SpatialReference, WKT string, or EPSG string.

    Returns:
        Tuple[bool, Optional[str]]: (is_polar, hemisphere) where hemisphere is
            'north', 'south', or None.
    """
    if srs is None:
        return False, None

    sr = osr.SpatialReference()
    sr.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
    if isinstance(srs, str):
        if not srs.strip():
            return False, None
        if srs.startswith("GEOGCS") or srs.startswith("PROJCS"):
            try:
                sr.ImportFromWkt(srs)
            except Exception:
                return False, None
        else:
            try:
                sr.SetFromUserInput(srs)
            except Exception:
                return False, None
    elif isinstance(srs, osr.SpatialReference):
        sr = srs.Clone()
        sr.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
    else:
        return False, None

    if not sr.IsProjected():
        return False, None

    # Check known polar EPSG codes
    code = sr.GetAuthorityCode(None) or sr.GetAttrValue("AUTHORITY", 1)
    if code is not None:
        code_str = str(code).strip()
        if code_str in (
            "3995",
            "3413",
            "3408",
            "5938",
            "3571",
            "3572",
            "3573",
            "3574",
            "3575",
            "3576",
        ):
            return True, "north"
        if code_str in ("3031", "3412", "3409", "3976"):
            return True, "south"

    # Check projection name and latitude parameters
    proj_name = sr.GetAttrValue("PROJECTION") or ""
    proj_lower = proj_name.lower()
    if "polar_stereographic" in proj_lower or "stereographic" in proj_lower:
        lat_origin = None
        for param in (osr.SRS_PP_LATITUDE_OF_ORIGIN, osr.SRS_PP_STANDARD_PARALLEL_1):
            try:
                val = sr.GetProjParm(param)
                if val is not None and abs(val) > 1e-6:
                    lat_origin = val
                    break
            except Exception:
                pass
        if lat_origin is not None:
            if lat_origin > 0:
                return True, "north"
            elif lat_origin < 0:
                return True, "south"

    return False, None


def get_polar_spatial_reference(
    hemisphere: str = "north",
) -> osr.SpatialReference:
    """
    Get a standard polar spatial reference (EPSG:3995 for Arctic, EPSG:3031 for Antarctic).

    Args:
        hemisphere (str): 'north' for Arctic or 'south' for Antarctic.

    Returns:
        osr.SpatialReference: Polar stereographic spatial reference.
    """
    sr = osr.SpatialReference()
    sr.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
    if hemisphere.lower() == "south":
        sr.ImportFromEPSG(POLAR_SOUTH_EPSG)
    else:
        sr.ImportFromEPSG(POLAR_NORTH_EPSG)
    return sr


def is_polar_cell(
    polygon: ogr.Geometry,
    srs_mesh: Optional[osr.SpatialReference] = None,
    polar_lat_threshold: float = DEFAULT_POLAR_LATITUDE_THRESHOLD,
) -> Tuple[bool, Optional[str]]:
    """
    Determine if a polygon cell is in a polar region (Arctic or Antarctic) and requires polar projection.

    Args:
        polygon: ogr.Geometry polygon feature.
        srs_mesh: Optional spatial reference of the mesh. Defaults to WGS84.
        polar_lat_threshold: Latitude threshold in degrees (default 60.0).

    Returns:
        Tuple[bool, Optional[str]]: (is_polar, hemisphere) where hemisphere is
            'north', 'south', or None.
    """
    if polygon is None:
        return False, None

    # Ensure we inspect latitude in geographic coordinates
    is_geo = True
    if srs_mesh is not None and hasattr(srs_mesh, "IsGeographic"):
        is_geo = bool(srs_mesh.IsGeographic())

    geom = polygon
    if not is_geo and srs_mesh is not None:
        try:
            srs_wgs84 = osr.SpatialReference()
            srs_wgs84.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
            srs_wgs84.ImportFromEPSG(4326)
            trans = osr.CoordinateTransformation(srs_mesh, srs_wgs84)
            geom = polygon.Clone()
            geom.Transform(trans)
        except Exception:
            geom = polygon

    envelope = geom.GetEnvelope()  # (minX, maxX, minY, maxY)
    min_lat, max_lat = envelope[2], envelope[3]

    centroid = geom.Centroid()
    centroid_lat = (
        centroid.GetY() if centroid is not None else 0.5 * (min_lat + max_lat)
    )

    # Check for North Pole inclusion or high northern latitude
    if centroid_lat >= polar_lat_threshold or max_lat >= 80.0:
        return True, "north"

    # Check for South Pole inclusion or high southern latitude
    if centroid_lat <= -polar_lat_threshold or min_lat <= -80.0:
        return True, "south"

    # Delegate pole-enclosure detection to is_polar_cap_polygon
    return is_polar_cap_polygon(geom)


def is_polar_cap_polygon(
    geom_or_coords: Union[ogr.Geometry, np.ndarray, None],
    polar_cap_lat_threshold: float = 88.0,
) -> Tuple[bool, Optional[str]]:
    """
    Detect whether a polygon encloses the North or South Pole (polar cap cell).

    Uses ``pyearth.gis.polar_handler.polygon_includes_pole`` when available, with a
    fallback check for polygons whose vertices all lie beyond ``polar_cap_lat_threshold``.

    Returns:
        Tuple[bool, Optional[str]]: ``(True, "north"|"south")`` if the polygon is a
        polar cap, otherwise ``(False, None)``.
    """
    if geom_or_coords is None:
        return False, None

    coords = None
    if isinstance(geom_or_coords, ogr.Geometry):
        if geom_or_coords.GetGeometryName() not in ("POLYGON", "wkbPolygon"):
            return False, None
        ring = geom_or_coords.GetGeometryRef(0)
        if ring is None or ring.GetPointCount() < 3:
            return False, None
        coords = np.asarray(ring.GetPoints(), dtype=float)[:, :2]
    else:
        arr = np.asarray(geom_or_coords, dtype=float)
        if arr.ndim == 2 and arr.shape[1] >= 2 and len(arr) >= 3:
            coords = arr[:, :2]

    if coords is None or len(coords) < 3:
        return False, None

    lats = coords[:, 1]
    if polygon_includes_pole is not None:
        try:
            if polygon_includes_pole(coords, pole="north"):
                return True, "north"
            if polygon_includes_pole(coords, pole="south"):
                return True, "south"
        except Exception:
            pass

    if np.min(np.abs(lats)) > polar_cap_lat_threshold:
        return True, ("north" if float(np.mean(lats)) >= 0.0 else "south")

    return False, None


# Utility functions for common operations


def setup_logger(module_name: str):
    # Use the module name to create a unique log file
    log_file = f"{module_name}.log"

    # Create a logger for this module
    logger = logging.getLogger(module_name)
    logger.setLevel(logging.INFO)

    # Create a file handler for the log file
    file_handler = logging.FileHandler(log_file)
    file_handler.setLevel(logging.INFO)

    # Create a console handler (optional)
    console_handler = logging.StreamHandler()
    console_handler.setLevel(logging.INFO)

    # Define the log format
    formatter = logging.Formatter(
        "%(asctime)s - %(name)s - %(levelname)s - %(message)s"
    )
    file_handler.setFormatter(formatter)
    console_handler.setFormatter(formatter)

    # Add the handlers to the logger
    logger.addHandler(file_handler)
    logger.addHandler(console_handler)

    return logger


# Set up the logger for this module
logger = setup_logger(__name__.split(".")[-1])


def check_geometry_validity(
    sFilename_source_mesh: str, iFlag_verbose_in: bool = False
) -> bool:
    """
    Comprehensive check of all geometries in a mesh vector file.

    Consolidates all polygon geometry validation including:
    - Coordinate range validation (-180 to 180 for lon, -90 to 90 for lat)
    - OGR geometry validity checks
    - International Date Line crossing detection
    - Multipolygon part validation
    - Minimum vertex count checks

    Args:
        sFilename_source_mesh (str): Path to the source mesh vector file
        iFlag_verbose_in (bool): If True, print detailed progress messages

    Returns:
        bool: True if all geometries are valid, False otherwise
    """
    try:
        pDataset = ogr.Open(sFilename_source_mesh, 0)  # Read-only
        if pDataset is None:
            logger.error(f"Failed to open file: {sFilename_source_mesh}")
            return False

        if iFlag_verbose_in:
            logger.info(f"Successfully opened mesh file: {sFilename_source_mesh}")

        # Get the first layer
        pLayer = pDataset.GetLayer(0)
        if pLayer is None:
            logger.error("Failed to get layer from the dataset.")
            pDataset = None
            return False

        # Get layer information
        pLayerDefn = pLayer.GetLayerDefn()
        if pLayerDefn is None:
            logger.error("Failed to get layer definition.")
            pDataset = None
            return False

        nFeatures = pLayer.GetFeatureCount()
        if nFeatures == 0:
            logger.warning("Layer contains no features.")
            pDataset = None
            return False

        if iFlag_verbose_in:
            logger.info(f"Validating geometries for {nFeatures} features...")

        # Process features with comprehensive validation
        pLayer.ResetReading()
        iFeature_index = 0
        invalid_geometry_count = 0
        valid_geometry_count = 0

        for pFeature in pLayer:
            if pFeature is None:
                invalid_geometry_count += 1
                iFeature_index += 1
                continue

            pGeometry = pFeature.GetGeometryRef()
            if pGeometry is None:
                logger.warning(f"Feature {iFeature_index} has no geometry")
                invalid_geometry_count += 1
                iFeature_index += 1
                continue

            # Skip GDAL geometry validation as it cannot handle IDL-crossing cells
            sGeometry_type = pGeometry.GetGeometryName()
            if sGeometry_type == "POLYGON":
                if not _validate_polygon_geometry(
                    pGeometry, iFeature_index, iFlag_verbose_in
                ):
                    invalid_geometry_count += 1
                else:
                    valid_geometry_count += 1

            elif sGeometry_type == "MULTIPOLYGON":
                if not _validate_multipolygon_geometry(
                    pGeometry, iFeature_index, iFlag_verbose_in
                ):
                    invalid_geometry_count += 1
                else:
                    valid_geometry_count += 1

            elif sGeometry_type in ["POINT", "LINESTRING"]:
                logger.warning(
                    f"Feature {iFeature_index}: Geometry type {sGeometry_type} not supported for mesh processing"
                )
                invalid_geometry_count += 1

            else:
                logger.warning(
                    f"Feature {iFeature_index}: Unknown geometry type {sGeometry_type}"
                )
                invalid_geometry_count += 1

            iFeature_index += 1

        # Cleanup
        pDataset = None

        # Report validation results
        total_features = valid_geometry_count + invalid_geometry_count
        success_rate = (
            (valid_geometry_count / total_features * 100) if total_features > 0 else 0
        )

        if iFlag_verbose_in or invalid_geometry_count > 0:
            logger.info(f"Geometry validation summary:")
            logger.info(f"  - Total features processed: {total_features}")
            logger.info(f"  - Valid geometries: {valid_geometry_count}")
            logger.info(f"  - Invalid geometries: {invalid_geometry_count}")
            logger.info(f"  - Success rate: {success_rate:.1f}%")

        if invalid_geometry_count > 0:
            logger.warning(
                "Found invalid geometries. The program will attempt to fix them."
            )
            return False

        if iFlag_verbose_in:
            logger.info("All geometries passed validation")

        return True

    except Exception as e:
        logger.error(f"Error in check_geometry_validity: {str(e)}")
        logger.error(f"Traceback: {traceback.format_exc()}")
        return False


def check_mesh_quality(sFilename_mesh_in: str, iFlag_verbose_in: bool = False) -> str:
    """
    Check mesh quality and fix if necessary.

    Args:
        sFilename_mesh_in (str): Path to the input mesh file
        iFlag_verbose_in (bool, optional): If True, print detailed progress messages.
            Default is False.

    Returns:
        str: Path to the validated/fixed mesh file
    """
    if not check_geometry_validity(
        sFilename_mesh_in, iFlag_verbose_in=iFlag_verbose_in
    ):
        # we need to fix the mesh using the IDL splitting utility
        # Make the filename adjustment more flexible to handle any format
        # Get the file extension and base name
        file_base, file_ext = os.path.splitext(sFilename_mesh_in)
        file_ext = file_ext.lstrip(".")
        sFilename_source_mesh_fixed = f"{file_base}_fixed.{file_ext}"
        fix_mesh_longitude_range_and_idl_crossing(
            sFilename_mesh_in, sFilename_source_mesh_fixed
        )
        return sFilename_source_mesh_fixed
    return sFilename_mesh_in


def _validate_polygon_geometry(
    pGeometry: "ogr.Geometry",
    feature_id: Union[int, str],
    iFlag_verbose_in: bool = False,
) -> bool:
    """
    Validate a single polygon geometry including coordinate range and IDL checks.

    Args:
        pGeometry: OGR Polygon geometry
        feature_id: Feature identifier for logging
        iFlag_verbose_in: Verbose logging flag

    Returns:
        bool: True if geometry is valid, False otherwise
    """
    try:
        # Get coordinates
        aCoord = get_geometry_coordinates(pGeometry)
        if aCoord is None or len(aCoord) < 3:
            logger.warning(
                f"Feature {feature_id}: Invalid or insufficient coordinates for polygon"
            )
            return False

        # Validate coordinate bounds
        lons = aCoord[:, 0]
        lats = aCoord[:, 1]

        # Check coordinate ranges
        if (
            np.any(lons < -180)
            or np.any(lons > 180)
            or np.any(lats < -90)
            or np.any(lats > 90)
        ):
            logger.warning(f"Feature {feature_id}: Coordinates outside valid range")
            logger.warning(f"  Longitude range: {lons.min():.3f} to {lons.max():.3f}")
            logger.warning(f"  Latitude range: {lats.min():.3f} to {lats.max():.3f}")
            return False

        # Polar cap polygons wrap 360° around the pole; they are valid on the sphere
        # and are handled directly in polar stereographic projection during extraction.
        is_cap, _ = is_polar_cap_polygon(aCoord)
        if is_cap:
            if iFlag_verbose_in:
                logger.info(
                    f"Feature {feature_id}: Polar cap polygon preserved for polar projection"
                )
            return True

        # Check for International Date Line crossing (this is allowed but logged)
        handler = IdlHandler(IdlStrategy.CHECK_ONLY)
        # Detect crossing
        result = handler.detect(aCoord)
        iCross_idl = result.crosses_idl
        # iCross_idl, dummy = check_cross_international_date_line_polygon(aCoord)
        if iCross_idl:
            if iFlag_verbose_in:
                logger.info(
                    f"Feature {feature_id}: Polygon crosses International Date Line (valid)"
                )
            return False
        else:
            # use gdal geometry validity check only when it does not cross IDL
            if not pGeometry.IsValid():
                logger.warning(
                    f"Feature {feature_id}: Polygon geometry is invalid according to OGR"
                )
                return False
        return True

    except Exception as e:
        logger.warning(
            f"Feature {feature_id}: Error validating polygon geometry: {str(e)}"
        )
        return False


def _validate_multipolygon_geometry(
    pGeometry: "ogr.Geometry",
    feature_id: Union[int, str],
    iFlag_verbose_in: bool = False,
) -> bool:
    """
    Validate a multipolygon geometry by checking all constituent polygons.

    Args:
        pGeometry: OGR MultiPolygon geometry
        feature_id: Feature identifier for logging
        iFlag_verbose_in: Verbose logging flag

    Returns:
        bool: True if all parts are valid, False otherwise
    """
    try:
        valid_parts = 0
        total_parts = pGeometry.GetGeometryCount()

        if total_parts == 0:
            logger.warning(f"Feature {feature_id}: Multipolygon has no parts")
            return False

        for iPart in range(total_parts):
            pPolygon_part = pGeometry.GetGeometryRef(iPart)
            if pPolygon_part is None:
                logger.warning(
                    f"Feature {feature_id}: Multipolygon part {iPart} is None"
                )
                continue

            # Skip GDAL geometry validation as it cannot handle IDL-crossing cells

            # Validate coordinates of this part safely
            try:
                aCoord_part = get_geometry_coordinates(pPolygon_part)
            except Exception as e:
                if iFlag_verbose_in:
                    logger.debug(
                        f"Feature {feature_id}: Skipping degenerate multipolygon part {iPart}: {e}"
                    )
                continue

            if aCoord_part is None or len(aCoord_part) < 3:
                if iFlag_verbose_in:
                    logger.warning(
                        f"Feature {feature_id}: Multipolygon part {iPart} has insufficient coordinates"
                    )
                continue

            # Check coordinate bounds for this part
            lons_part = aCoord_part[:, 0]
            lats_part = aCoord_part[:, 1]

            if (
                np.any(lons_part < -180)
                or np.any(lons_part > 180)
                or np.any(lats_part < -90)
                or np.any(lats_part > 90)
            ):
                logger.warning(
                    f"Feature {feature_id}: Multipolygon part {iPart} has coordinates outside valid range"
                )
                continue

            valid_parts += 1

        if valid_parts == 0:
            logger.warning(
                f"Feature {feature_id}: No valid parts found in multipolygon"
            )
            return False

        if iFlag_verbose_in and valid_parts < total_parts:
            logger.info(
                f"Feature {feature_id}: Multipolygon has {valid_parts}/{total_parts} valid parts"
            )

        return True

    except Exception as e:
        logger.warning(
            f"Feature {feature_id}: Error validating multipolygon geometry: {str(e)}"
        )
        return False


def get_polygon_list(
    sFilename_source_mesh: str,
    iFlag_verbose_in: bool = False,
    sField_unique_id: str = "cellid",
) -> Optional[Tuple[List[Tuple[Union[int, str], str]], List[float], Optional[str]]]:
    """
    Extract polygon geometries and areas from mesh vector file.

    Processes mesh features, handles International Date Line (IDL) crossing polygons,
    and returns polygon WKT strings with associated areas and projection information.

    Args:
        sFilename_source_mesh (str): Path to the source mesh vector file
        iFlag_verbose_in (bool, optional): If True, print detailed progress messages.
            Default is False.
        sField_unique_id (str, optional): Name of the field containing unique cell IDs.
            Default is 'cellid'.

    Returns:
        Optional[Tuple[List[Tuple[Union[int, str], str]], List[float], Optional[str]]]:
            - List of (cellid, wkt_string) tuples for each polygon
            - List of polygon areas in square degrees
            - Source projection WKT string
            Returns None on failure.

    Raises:
        ValueError: If input parameters are invalid
    """
    # Input validation
    if not isinstance(sFilename_source_mesh, str) or not sFilename_source_mesh.strip():
        logger.error("Invalid mesh filename provided")
        return None

    if not os.path.exists(sFilename_source_mesh):
        logger.error(f"Mesh file does not exist: {sFilename_source_mesh}")
        return None

    if iFlag_verbose_in:
        logger.info(
            "get_polygon_list: Pre-fetching features and analyzing geometries..."
        )

    aPolygon = []
    aArea = []
    pDataset_mesh = None
    pLayer_mesh = None
    pSpatialRef_source = None

    try:
        # Open the mesh vector file
        pDataset_mesh = ogr.Open(sFilename_source_mesh, 0)  # 0 means read-only
        if pDataset_mesh is None:
            logger.error(f"Failed to open mesh dataset: {sFilename_source_mesh}")
            return None

        pLayer_mesh = pDataset_mesh.GetLayer(0)
        if pLayer_mesh is None:
            logger.error("Failed to get layer from mesh dataset")
            return None

        nFeature = pLayer_mesh.GetFeatureCount()
        if nFeature <= 0:
            logger.warning("No features found in mesh dataset")
            return [], [], None

        if iFlag_verbose_in:
            logger.info(f"Found {nFeature} features in mesh dataset")

        pSpatialRef_source = pLayer_mesh.GetSpatialRef()
        sProjection_source_wkt = (
            pSpatialRef_source.ExportToWkt() if pSpatialRef_source else None
        )

        if sProjection_source_wkt is None:
            logger.warning("No spatial reference found in mesh dataset")

        # Process features
        pLayer_mesh.ResetReading()
        i = 0
        processed_count = 0
        error_count = 0

        for pFeature_mesh in pLayer_mesh:
            if pFeature_mesh is None:
                error_count += 1
                continue

            try:
                # Get geometry (validation already done by check_geometry_validity)
                pPolygon = pFeature_mesh.GetGeometryRef()
                if pPolygon is None:
                    error_count += 1
                    i += 1
                    continue

                sGeometry_type = pPolygon.GetGeometryName()
                # Read cellid from current feature with error handling
                try:
                    # Handle both string and integer field types
                    pField_defn = pLayer_mesh.GetLayerDefn().GetFieldDefn(
                        pLayer_mesh.GetLayerDefn().GetFieldIndex(sField_unique_id)
                    )
                    if pField_defn.GetType() == ogr.OFTString:
                        current_cellid = pFeature_mesh.GetFieldAsString(
                            sField_unique_id
                        )
                    else:
                        current_cellid = pFeature_mesh.GetFieldAsInteger(
                            sField_unique_id
                        )

                    if current_cellid is None or current_cellid == "":
                        current_cellid = i  # Use feature index as fallback
                except Exception as field_error:
                    logger.warning(
                        f"Error reading {sField_unique_id} for feature {i}: {field_error}"
                    )
                    current_cellid = i

                if sGeometry_type == "POLYGON":
                    try:
                        aCoord = get_geometry_coordinates(pPolygon)
                        if aCoord is None or len(aCoord) < 3:
                            error_count += 1
                            i += 1
                            continue

                        # no more need to split IDL crossing polygon here, as we have handled it in check_geometry_validity
                        # Regular polygon (no IDL crossing)
                        try:
                            dArea = calculate_polygon_area(aCoord[:, 0], aCoord[:, 1])
                            pPolygon_2d = pPolygon.Clone()
                            pPolygon_2d.FlattenTo2D()
                            wkt = pPolygon_2d.ExportToWkt()
                            aPolygon.append((current_cellid, wkt))
                            aArea.append(dArea)
                            processed_count += 1
                        except Exception as area_error:
                            logger.warning(
                                f"Error calculating area for feature {i}: {area_error}"
                            )
                            error_count += 1

                    except Exception as polygon_error:
                        logger.warning(
                            f"Error processing polygon feature {i}: {polygon_error}"
                        )
                        error_count += 1

                elif sGeometry_type == "MULTIPOLYGON":
                    try:
                        dArea = 0.0
                        for iPart in range(pPolygon.GetGeometryCount()):
                            pPolygon_part = pPolygon.GetGeometryRef(iPart)
                            if pPolygon_part is None:
                                continue
                            try:
                                aCoords_part = get_geometry_coordinates(pPolygon_part)
                                if aCoords_part is not None and len(aCoords_part) >= 3:
                                    dArea += calculate_polygon_area(
                                        aCoords_part[:, 0], aCoords_part[:, 1]
                                    )
                            except Exception as part_error:
                                if iFlag_verbose_in:
                                    logger.debug(
                                        f"Error processing multipolygon part {iPart} of feature {i}: {part_error}"
                                    )
                                continue

                        pPolygon_2d = pPolygon.Clone()
                        pPolygon_2d.FlattenTo2D()
                        wkt = pPolygon_2d.ExportToWkt()
                        aPolygon.append((current_cellid, wkt))
                        aArea.append(dArea)
                        processed_count += 1

                    except Exception as multipolygon_error:
                        logger.warning(
                            f"Error processing multipolygon feature {i}: {multipolygon_error}"
                        )
                        error_count += 1
                else:
                    logger.warning(
                        f"Unsupported geometry type '{sGeometry_type}' for feature {i}"
                    )
                    error_count += 1

            except Exception as feature_error:
                logger.warning(f"Error processing feature {i}: {feature_error}")
                error_count += 1

            i += 1

            # Progress reporting during feature pre-processing
            if i % 1000 == 0 and iFlag_verbose_in:
                logger.info(
                    f"Pre-processed {i} features... ({processed_count} successful, {error_count} errors)"
                )

        # Final summary
        if iFlag_verbose_in:
            logger.info(f"get_polygon_list: Pre-processing completed.")
            logger.info(f"  Total features processed: {i}")
            logger.info(f"  Successfully processed: {processed_count}")
            logger.info(f"  Errors/skipped: {error_count}")
            logger.info(
                f"  Success rate: {(processed_count/i*100):.1f}%"
                if i > 0
                else "  Success rate: 0%"
            )

        return aPolygon, aArea, sProjection_source_wkt

    except Exception as e:
        logger.error(f"Error in get_polygon_list: {str(e)}")
        logger.error(f"Traceback: {traceback.format_exc()}")
        return None

    finally:
        # Cleanup resources
        try:
            if pSpatialRef_source is not None:
                pSpatialRef_source = None
        except Exception as e:
            logger.warning(f"Error cleaning up spatial reference: {e}")

        try:
            if pLayer_mesh is not None:
                pLayer_mesh = None
        except Exception as e:
            logger.warning(f"Error cleaning up layer: {e}")

        try:
            if pDataset_mesh is not None:
                pDataset_mesh = None
        except Exception as e:
            logger.warning(f"Error cleaning up dataset: {e}")


def get_unique_values_from_rasters(
    aFilename_raster: List[str],
    dMissing_value: float,
    band_index: int = 1,
    iFlag_verbose_in: bool = False,
) -> Optional[List[float]]:
    """
    Extract unique values from a raster band.

    Args:
        aFilename_raster (List[str]): List of paths to the raster files
        dMissing_value (float): Missing value to exclude from unique values
        band_index (int, optional): Band index to read (1-based). Default is 1.
        iFlag_verbose_in (bool, optional): If True, print detailed progress messages.
            Default is False.

    Returns:
        Optional[List[float]]: List of unique values found across all rasters,
            or None if no valid values are found.
    """
    aUnique_values = set()
    for sFilename in aFilename_raster:
        pRaster = SRaster(sFilename)
        if pRaster is not None:
            unique_values = pRaster.get_unique_values(
                band_index, dMissing_value, iFlag_verbose_in
            )
            if unique_values is not None:
                aUnique_values.update(unique_values)

    return list(aUnique_values) if aUnique_values else None


def rebuild_mesh_topology(
    sFilename_mesh_in: str,
    iFlag_verbose_in: bool = False,
    sField_unique_id: Optional[str] = None,
) -> Optional[Dict[str, Any]]:
    """
    Rebuild mesh topology from source mesh file by extracting vertices,
    connectivity, and centroids for unstructured mesh processing.

    Args:
        sFilename_mesh_in (str): Path to the source mesh file (GeoJSON, Shapefile, etc.)
        iFlag_verbose_in (bool, optional): If True, print detailed progress messages.
            If False, only print error messages. Default is False.
        sField_unique_id (str, optional): Field name for unique cell IDs. If None, uses first field or feature index.
            Note: Field is always treated as integer type since setup_mesh_cellid() enforces this.

    Returns:
        dict: Comprehensive mesh topology information with keys:
            - 'vertices_longitude': np.ndarray of unique vertex longitudes
            - 'vertices_latitude': np.ndarray of unique vertex latitudes
            - 'connectivity': np.ndarray connectivity matrix
            - 'cell_centroids_longitude': np.ndarray of cell centroid longitudes
            - 'cell_centroids_latitude': np.ndarray of cell centroid latitudes
            - 'cell_ids': np.ndarray of cell IDs
            - 'area_min': float minimum cell area
            - 'area_max': float maximum cell area
            - 'area_mean': float mean cell area
            - 'max_vertices_per_cell': int maximum vertices per cell
            - 'num_cells': int total number of cells
            - 'num_vertices': int total number of unique vertices
            - 'success': bool whether processing was successful
        Returns None on failure.
    """
    try:
        # Open the input data source
        pDataset = ogr.Open(sFilename_mesh_in, 0)  # Read-only
        if pDataset is None:
            logger.error(f"Failed to open file: {sFilename_mesh_in}")
            return None
        if iFlag_verbose_in:
            logger.info(f"Successfully opened mesh file: {sFilename_mesh_in}")
        # Get the first layer
        pLayer = pDataset.GetLayer(0)
        if pLayer is None:
            logger.error("Failed to get layer from the dataset.")
            pDataset = None
            return None
        # Get layer information
        pLayerDefn = pLayer.GetLayerDefn()
        if pLayerDefn is None:
            logger.error("Failed to get layer definition.")
            pDataset = None
            return None
        nFeatures = pLayer.GetFeatureCount()

        iFieldCount = pLayerDefn.GetFieldCount()
        if nFeatures == 0:
            logger.warning("Layer contains no features.")
            pDataset = None
            return None
        aCellID = []  # Will be populated dynamically as features are processed
        if iFlag_verbose_in:
            logger.info(f"Processing {nFeatures} features with {iFieldCount} fields")
        # Get the first field name (assuming it contains the data variable)
        if sField_unique_id is None:
            sVariable = (
                pLayerDefn.GetFieldDefn(0).GetName() if iFieldCount > 0 else None
            )
        else:
            sVariable = sField_unique_id
        # Initialize lists for storing geometry data
        lons_list = []
        lats_list = []
        aArea_list = []
        # Process features with enhanced error handling
        pLayer.ResetReading()
        iFeature_index = 0
        invalid_geometry_count = 0
        iCount_multipolygon_cells = 0
        for pFeature in pLayer:
            if pFeature is None:
                iFeature_index += 1
                continue
            pGeometry = pFeature.GetGeometryRef()
            sGeometry_type = pGeometry.GetGeometryName()
            if sGeometry_type == "POLYGON":
                try:
                    # Get coordinates of the polygon (validation already done by check_geometry_validity)
                    aCoord = get_geometry_coordinates(pGeometry)
                    if aCoord is not None and len(aCoord) >= 3:
                        lons = aCoord[:, 0]
                        lats = aCoord[:, 1]
                        lons_list.append(lons)
                        lats_list.append(lats)
                        # Calculate polygon area
                        try:
                            dArea = calculate_polygon_area(lons, lats)
                            aArea_list.append(dArea)
                        except Exception as area_error:
                            logger.warning(
                                f"Could not calculate area for feature {iFeature_index}: {area_error}"
                            )
                            aArea_list.append(0.0)
                        # Get field data (always integer since setup_mesh_cellid enforces it)
                        if sVariable:
                            try:
                                field_value = pFeature.GetFieldAsInteger(sVariable)
                                aCellID.append(int(field_value))
                            except (ValueError, TypeError, AttributeError) as e:
                                logger.warning(
                                    f"Could not read integer field value for feature {iFeature_index}: {e}"
                                )
                                aCellID.append(len(aCellID))
                        else:
                            aCellID.append(len(aCellID))
                    else:
                        invalid_geometry_count += 1
                except Exception as e:
                    logger.warning(
                        f"Error processing feature {iFeature_index}: {str(e)}"
                    )
                    invalid_geometry_count += 1
            elif sGeometry_type == "MULTIPOLYGON":
                try:
                    # Process multipolygon by extracting each constituent polygon
                    if iFlag_verbose_in:
                        logger.info(f"Processing multipolygon feature {iFeature_index}")
                    multipolygon_processed = False
                    iCount_multipolygon_cells += 1

                    # Get field data for the multipolygon feature (same for all parts)
                    current_cellid = None
                    if sVariable:
                        try:
                            field_value = pFeature.GetFieldAsInteger(sVariable)
                            current_cellid = int(field_value)
                        except (ValueError, TypeError, AttributeError) as e:
                            logger.warning(
                                f"Could not read integer field value for multipolygon feature {iFeature_index}: {e}"
                            )
                            current_cellid = len(aCellID)
                    else:
                        current_cellid = len(aCellID)

                    dArea_total = 0.0
                    for iPart in range(pGeometry.GetGeometryCount()):
                        pPolygon_part = pGeometry.GetGeometryRef(iPart)
                        if pPolygon_part is None:
                            logger.warning(
                                f"Multipolygon part {iPart} is None in feature {iFeature_index}"
                            )
                            continue
                        # Get coordinates of the polygon part safely
                        try:
                            aCoord_part = get_geometry_coordinates(pPolygon_part)
                        except Exception as e:
                            if iFlag_verbose_in:
                                logger.debug(
                                    f"Skipping degenerate part {iPart} in multipolygon feature {iFeature_index}: {e}"
                                )
                            continue

                        if aCoord_part is not None and len(aCoord_part) >= 3:
                            lons_part = aCoord_part[:, 0]
                            lats_part = aCoord_part[:, 1]
                            lons_list.append(lons_part)
                            lats_list.append(lats_part)
                            # Accumulate total area across all parts of this multipolygon
                            try:
                                dArea_part = calculate_polygon_area(
                                    lons_part, lats_part
                                )
                                dArea_total += dArea_part
                            except Exception as area_error:
                                logger.warning(
                                    f"Could not calculate area for multipolygon part {iPart} in feature {iFeature_index}: {area_error}"
                                )
                            # Add cell ID for this part
                            aCellID.append(current_cellid)
                            multipolygon_processed = True
                        else:
                            logger.warning(
                                f"Failed to extract coordinates from multipolygon part {iPart} in feature {iFeature_index}"
                            )
                    if multipolygon_processed:
                        aArea_list.append(dArea_total)
                    else:
                        logger.warning(
                            f"No valid parts found in multipolygon feature {iFeature_index}"
                        )
                        invalid_geometry_count += 1
                except Exception as e:
                    logger.warning(
                        f"Error processing multipolygon feature {iFeature_index}: {str(e)}"
                    )
                    invalid_geometry_count += 1
            elif sGeometry_type in ["POINT", "LINESTRING"]:
                logger.warning(
                    f"Geometry type {sGeometry_type} not supported in feature {iFeature_index}, skipping"
                )
                invalid_geometry_count += 1
            else:
                logger.warning(
                    f"Unknown geometry type {sGeometry_type} in feature {iFeature_index}, skipping"
                )
                invalid_geometry_count += 1

            iFeature_index += 1
        # Report processing statistics
        valid_mesh_cells = len(lons_list)
        if iFlag_verbose_in:
            logger.info(f"Feature processing summary:")
            logger.info(f"  - Total input features: {iFeature_index}")
            logger.info(f"  - Valid mesh cells created: {valid_mesh_cells}")
            logger.info(f"  - Invalid/skipped features: {invalid_geometry_count}")
            logger.info(
                f"  - Success rate: {((iFeature_index-invalid_geometry_count)/iFeature_index*100):.1f}%"
                if iFeature_index > 0
                else "  - Success rate: 0%"
            )
            # Report multipolygon handling statistics
            multipolygon_cells = valid_mesh_cells - (
                iFeature_index - invalid_geometry_count
            )
            if multipolygon_cells > 0:
                logger.info(
                    f"  - Additional cells from multipolygons: {multipolygon_cells}"
                )
                logger.info(
                    f"  - Total mesh cells (including multipolygon parts): {valid_mesh_cells}"
                )
        # Clean up dataset
        pDataset = None
        if not lons_list:
            logger.error("No valid polygon features found in mesh file")
            return None
        if iFlag_verbose_in:
            logger.info(f"Successfully processed {len(lons_list)} polygon features")
        # Calculate maximum vertices and pad coordinates efficiently
        try:
            if not lons_list:
                logger.error("No coordinate data found")
                return None
            max_vertices = max(len(coord) for coord in lons_list)
            if max_vertices == 0:
                logger.error("No vertices found in any polygon")
                return None
            nVertex_max = max_vertices
            if iFlag_verbose_in:
                logger.info(f"Maximum vertices per polygon: {max_vertices}")
            # Pre-allocate arrays for better memory efficiency
            num_polygons = len(lons_list)
            lons_padded = np.full(
                (num_polygons, max_vertices), np.nan, dtype=np.float64
            )
            lats_padded = np.full(
                (num_polygons, max_vertices), np.nan, dtype=np.float64
            )
            # Fill padded arrays efficiently
            for i, (lon_coords, lat_coords) in enumerate(zip(lons_list, lats_list)):
                # Ensure coordinates are numpy arrays with proper dtype
                lon_coords = np.asarray(lon_coords, dtype=np.float64)
                lat_coords = np.asarray(lat_coords, dtype=np.float64)
                # Validate coordinate data
                if len(lon_coords) != len(lat_coords):
                    logger.warning(
                        f"Coordinate length mismatch in polygon {i}: lon={len(lon_coords)}, lat={len(lat_coords)}"
                    )
                    min_len = min(len(lon_coords), len(lat_coords))
                    lon_coords = lon_coords[:min_len]
                    lat_coords = lat_coords[:min_len]
                # Check for valid coordinate values
                if not (
                    np.all(np.isfinite(lon_coords)) and np.all(np.isfinite(lat_coords))
                ):
                    logger.warning(f"Invalid coordinates found in polygon {i}")
                    # Remove invalid coordinates
                    valid_mask = np.isfinite(lon_coords) & np.isfinite(lat_coords)
                    lon_coords = lon_coords[valid_mask]
                    lat_coords = lat_coords[valid_mask]
                coord_len = len(lon_coords)
                if coord_len > 0:
                    lons_padded[i, :coord_len] = lon_coords
                    lats_padded[i, :coord_len] = lat_coords
                else:
                    logger.warning(f"No valid coordinates remaining for polygon {i}")
            # Convert to the expected format for backward compatibility
            lons = lons_padded
            lats = lats_padded
        except Exception as e:
            logger.error(f"Error during coordinate padding: {str(e)}")
            logger.error(f"Traceback: {traceback.format_exc()}")
            return None
        # Calculate centroids efficiently using vectorized operations
        try:
            # Pre-allocate arrays for better performance
            cell_lons_1d = np.zeros(len(lons_list), dtype=np.float64)
            cell_lats_1d = np.zeros(len(lats_list), dtype=np.float64)
            for i in range(len(lons_list)):
                # Calculate centroid of each cell (ignoring NaN values)
                valid_mask = ~np.isnan(lons[i])
                if np.any(valid_mask):
                    valid_lons = lons[i][valid_mask]
                    valid_lats = lats[i][valid_mask]
                    # Use vectorized operations for better performance
                    centroid_lon = np.mean(valid_lons)
                    centroid_lat = np.mean(valid_lats)
                    # Validate centroid coordinates
                    if np.isfinite(centroid_lon) and np.isfinite(centroid_lat):
                        cell_lons_1d[i] = centroid_lon
                        cell_lats_1d[i] = centroid_lat
                    else:
                        logger.warning(
                            f"Invalid centroid calculated for cell {i}: lon={centroid_lon}, lat={centroid_lat}"
                        )
                        # Use geometric center of bounding box as fallback
                        if len(valid_lons) > 0 and len(valid_lats) > 0:
                            cell_lons_1d[i] = (
                                np.min(valid_lons) + np.max(valid_lons)
                            ) / 2.0
                            cell_lats_1d[i] = (
                                np.min(valid_lats) + np.max(valid_lats)
                            ) / 2.0
                        else:
                            cell_lons_1d[i] = 0.0
                            cell_lats_1d[i] = 0.0
                else:
                    logger.warning(f"No valid coordinates found for cell {i}")
                    cell_lons_1d[i] = 0.0
                    cell_lats_1d[i] = 0.0
            if iFlag_verbose_in:
                logger.info(f"Calculated centroids for {len(cell_lons_1d)} cells")
            # Validate centroid ranges
            lon_range = (np.min(cell_lons_1d), np.max(cell_lons_1d))
            lat_range = (np.min(cell_lats_1d), np.max(cell_lats_1d))
            if not (-180 <= lon_range[0] <= 180 and -180 <= lon_range[1] <= 180):
                logger.warning(f"Longitude centroids outside valid range: {lon_range}")
            if not (-90 <= lat_range[0] <= 90 and -90 <= lat_range[1] <= 90):
                logger.warning(f"Latitude centroids outside valid range: {lat_range}")
        except Exception as e:
            logger.error(f"Error during centroid calculation: {str(e)}")
            return None
        # Extract unique vertices and connectivity
        try:
            if iFlag_verbose_in:
                logger.info("Extracting unique vertices and connectivity...")
            xv, yv, connectivity, vertex_to_index = (
                extract_unique_vertices_and_connectivity(lons_list, lats_list)
            )
            if xv is None or yv is None or connectivity is None:
                logger.error("Failed to extract unique vertices and connectivity")
                return None
            if iFlag_verbose_in:
                logger.info(f"Extracted {len(xv)} unique vertices")
                logger.info(
                    f"Created connectivity matrix with shape: {connectivity.shape}"
                )
        except Exception as e:
            logger.error(f"Error during vertex/connectivity extraction: {str(e)}")
            return None
        # Store results in class attributes
        aVertex_longititude = xv
        aVertex_latitude = yv
        aCenter_longititude = cell_lons_1d
        aCenter_latitude = cell_lats_1d
        aConnectivity = connectivity
        # Ensure aCellID matches the number of valid mesh cells
        if len(aCellID) != len(cell_lons_1d):
            logger.warning(
                f"aCellID length ({len(aCellID)}) doesn't match mesh cells ({len(cell_lons_1d)})"
            )
            if len(aCellID) > len(cell_lons_1d):
                # Truncate aCellID to match mesh cells
                logger.warning("Truncating aCellID to match mesh cell count")
                aCellID = aCellID[: len(cell_lons_1d)]
            else:
                # Extend aCellID with sequential indices
                logger.warning(
                    "Extending aCellID with sequential indices to match mesh cell count"
                )
                missing_count = len(cell_lons_1d) - len(aCellID)
                aCellID.extend(range(len(aCellID), len(aCellID) + missing_count))
        aCellID_arr = np.array(aCellID)
        if iFlag_verbose_in:
            logger.info(f"Final aCellID array length: {len(aCellID_arr)}")
        # Calculate and store area statistics
        if aArea_list:
            area_array = np.array(aArea_list)
            # Exclude zero areas from statistics
            valid_areas = area_array[area_array > 0]
            if len(valid_areas) > 0:
                dArea_min = float(np.min(valid_areas))
                dArea_max = float(np.max(valid_areas))
                dArea_mean = float(np.mean(valid_areas))
                dArea_max = float(np.max(valid_areas))
                dArea_min = float(np.min(valid_areas))
                if iFlag_verbose_in:
                    logger.info(f"Mesh area statistics:")
                    logger.info(f"  - Min area: {dArea_min:.6f}")
                    logger.info(f"  - Max area: {dArea_max:.6f}")
                    logger.info(f"  - Mean area: {dArea_mean:.6f}")
            else:
                logger.warning("No valid polygon areas calculated")
                dArea_min = 0.0
                dArea_max = 0.0
                dArea_mean = 0.0
        # Enhanced validation of final results
        validation_passed = True
        if len(aVertex_longititude) == 0:
            logger.error("No unique vertices extracted")
            validation_passed = False
        if len(aCenter_longititude) != len(lons_list):
            logger.error(
                f"Centroid count mismatch: expected {len(lons_list)}, got {len(aCenter_longititude)}"
            )
            validation_passed = False
        if aConnectivity is None or aConnectivity.size == 0:
            logger.error("Empty connectivity matrix")
            validation_passed = False
        # Validate connectivity indices
        if aConnectivity is not None:
            max_vertex_index = len(aVertex_longititude) - 1
            valid_connectivity = aConnectivity[aConnectivity >= 0]
            if (
                len(valid_connectivity) > 0
                and np.max(valid_connectivity) > max_vertex_index
            ):
                logger.error("Connectivity matrix contains invalid vertex indices")
                validation_passed = False
        # Check for reasonable mesh bounds
        if len(aVertex_longititude) > 0:
            vertex_lon_range = (
                np.min(aVertex_longititude),
                np.max(aVertex_longititude),
            )
            vertex_lat_range = (np.min(aVertex_latitude), np.max(aVertex_latitude))
            # Basic range reporting (detailed validation done by check_geometry_validity)
            if iFlag_verbose_in:
                logger.debug(f"Vertex longitude range: {vertex_lon_range}")
                logger.debug(f"Vertex latitude range: {vertex_lat_range}")
        if not validation_passed:
            logger.error("Mesh topology rebuild failed validation")
            return None
        if iFlag_verbose_in:
            logger.info("Mesh topology successfully rebuilt")
            logger.info(f"Final mesh statistics:")
            logger.info(f"  - Unique vertices: {len(aVertex_longititude)}")
            logger.info(f"  - Mesh cells: {len(aCenter_longititude)}")
            logger.info(f"  - Max vertices per cell: {nVertex_max}")
            logger.info(f"  - Connectivity shape: {aConnectivity.shape}")
            logger.info(
                f"  - Vertex longitude range: [{np.min(aVertex_longititude):.3f}, {np.max(aVertex_longititude):.3f}]"
            )
            logger.info(
                f"  - Vertex latitude range: [{np.min(aVertex_latitude):.3f}, {np.max(aVertex_latitude):.3f}]"
            )

        # Return comprehensive mesh topology information
        mesh_info = {
            "vertices_longitude": aVertex_longititude,
            "vertices_latitude": aVertex_latitude,
            "connectivity": aConnectivity,
            "cell_centroids_longitude": aCenter_longititude,
            "cell_centroids_latitude": aCenter_latitude,
            "cell_ids": aCellID_arr,
            "area_min": dArea_min,
            "area_max": dArea_max,
            "area_mean": dArea_mean,
            "max_vertices_per_cell": nVertex_max,
            "num_cells": nFeatures,
            "num_polygns": len(aCenter_longititude),
            "num_vertices": len(aVertex_longititude),
            "success": True,
        }

        return mesh_info
    except Exception as e:
        logger.error(f"Unexpected error in rebuild_mesh_topology: {str(e)}")
        logger.error(f"Traceback: {traceback.format_exc()}")
        return None


def fix_longitude_range_gdal(
    geometry: "ogr.Geometry", in_place: bool = False
) -> "ogr.Geometry":
    """
    Fix longitude values using GDAL geometry operations.
    Normalizes longitude coordinates to [-180, 180] range.

    Args:
        geometry (ogr.Geometry): OGR Geometry object to fix
        in_place (bool, optional): Retained for API compatibility. The geometry
            is always rebuilt and returned as a new object.

    Returns:
        ogr.Geometry: A new 2D OGR Geometry with normalized longitude coordinates
    """
    if geometry is None:
        return geometry

    # Rebuild the geometry with normalized longitudes instead of mutating points
    # in place. On some GDAL builds SetPoint_2D on a ring raises
    # "OGR Error: Not enough data to deserialize" when Python exceptions are
    # enabled (gdal.UseExceptions()); AddPoint_2D is reliable across versions.
    fixed_geometry = _rebuild_geometry_normalized(geometry)
    fixed_geometry.FlattenTo2D()
    return fixed_geometry


def _normalize_longitude(x: float) -> float:
    """Normalize a longitude to [-180, 180], nudging exact +/-180 just inside."""
    if abs(x - 180.0) < 1e-10:
        x = 180.0 - 1e-8
    if abs(x + 180.0) < 1e-10:
        x = -180.0 + 1e-8
    normalized_x = ((x + 180) % 360) - 180
    if abs(normalized_x - 180.0) < 1e-10:
        normalized_x = 180.0 - 1e-8
    return normalized_x


def _rebuild_geometry_normalized(geometry: "ogr.Geometry") -> "ogr.Geometry":
    """
    Return a new 2D geometry with all longitudes normalized to [-180, 180].

    The geometry is rebuilt with AddPoint_2D rather than mutated in place with
    SetPoint_2D, which raises "Not enough data to deserialize" on ring
    geometries under some GDAL builds when exceptions are enabled.
    """
    name = geometry.GetGeometryName()
    if name == "POLYGON":
        new_geometry = ogr.Geometry(ogr.wkbPolygon)
        for i in range(geometry.GetGeometryCount()):
            ring = geometry.GetGeometryRef(i)
            new_ring = ogr.Geometry(ogr.wkbLinearRing)
            for j in range(ring.GetPointCount()):
                x, y = ring.GetPoint_2D(j)
                new_ring.AddPoint_2D(_normalize_longitude(x), y)
            new_geometry.AddGeometry(new_ring)
        return new_geometry
    if name in ("MULTIPOLYGON", "MULTILINESTRING", "MULTIPOINT", "GEOMETRYCOLLECTION"):
        new_geometry = ogr.Geometry(geometry.GetGeometryType())
        for i in range(geometry.GetGeometryCount()):
            new_geometry.AddGeometry(
                _rebuild_geometry_normalized(geometry.GetGeometryRef(i))
            )
        return new_geometry
    if name in ("LINESTRING", "LINEARRING"):
        new_geometry = ogr.Geometry(
            ogr.wkbLinearRing if name == "LINEARRING" else ogr.wkbLineString
        )
        for j in range(geometry.GetPointCount()):
            x, y = geometry.GetPoint_2D(j)
            new_geometry.AddPoint_2D(_normalize_longitude(x), y)
        return new_geometry
    if name == "POINT":
        new_geometry = ogr.Geometry(ogr.wkbPoint)
        if geometry.GetPointCount() > 0:
            x, y = geometry.GetPoint_2D(0)
            new_geometry.AddPoint_2D(_normalize_longitude(x), y)
        return new_geometry
    # Unsupported geometry type: return a flattened clone unchanged.
    clone = geometry.Clone()
    clone.FlattenTo2D()
    return clone


def fix_mesh_longitude_range_and_idl_crossing(
    sFilename_in: str, sFilename_out: str, handle_idl_crossing: bool = True
) -> bool:
    """
    Comprehensive GDAL-based function to fix longitude range issues and optionally handle
    International Date Line (IDL) crossing in vector files.

    This function combines the functionality of both fix_mesh_longitude_range_gdal and fix_idl_crossing
    into a single optimized function that can handle multiple layers and IDL crossing.

    Args:
        sFilename_in (str): Path to input vector file (any GDAL-supported format)
        sFilename_out (str): Path to output vector file
        handle_idl_crossing (bool, optional): Whether to check and split polygons crossing the IDL.
            Default is True.

    Returns:
        bool: True if successful, False otherwise
    """
    pDriver = None
    pDataset = None
    pDataset_out = None

    try:
        # Open source dataset
        pDriver = get_vector_driver_from_filename(sFilename_in)
        pDataset = pDriver.Open(sFilename_in, 0)
        if pDataset is None:
            logger.error(f"Could not open input file: {sFilename_in}")
            return False

        # Create output dataset
        pDriver_out = get_vector_driver_from_filename(sFilename_out)
        # delete output file if it already exists
        if os.path.exists(sFilename_out):
            pDriver_out.DeleteDataSource(sFilename_out)
        pDataset_out = pDriver_out.CreateDataSource(sFilename_out)
        if pDataset_out is None:
            logger.error(f"Could not create output file: {sFilename_out}")
            return False

        # Process each layer
        layer_count = pDataset.GetLayerCount()
        logger.info(f"Processing {layer_count} layer(s) from {sFilename_in}")

        total_processed = 0

        for layer_idx in range(layer_count):
            pLayer = pDataset.GetLayerByIndex(layer_idx)
            if pLayer is None:
                logger.warning(f"Could not get layer {layer_idx}")
                continue

            pLayerDefn = pLayer.GetLayerDefn()
            sSpatial_ref = pLayer.GetSpatialRef()
            layer_name = pLayer.GetName()
            nFeatures = pLayer.GetFeatureCount()

            logger.info(f"Processing layer '{layer_name}' with {nFeatures} features")

            # Create output layer with same schema
            pLayer_out = pDataset_out.CreateLayer(
                layer_name, sSpatial_ref, ogr.wkbUnknown
            )
            if pLayer_out is None:
                logger.error(f"Could not create output layer: {layer_name}")
                continue

            # Copy field definitions
            for iField in range(pLayerDefn.GetFieldCount()):
                field_defn = pLayerDefn.GetFieldDefn(iField)
                pLayer_out.CreateField(field_defn)

            # Process features with progress tracking
            processed_count = 0
            idl_crossing_count = 0

            for pFeature in pLayer:
                try:
                    geometry = pFeature.GetGeometryRef()
                    if geometry is None:
                        logger.warning(
                            f"Feature ID {pFeature.GetFID()} has no geometry, skipping..."
                        )
                        continue

                    geometry_type = geometry.GetGeometryName()

                    # Detect polar cap polygons (enclosing North or South Pole).
                    # Keep them intact without IDL splitting so they remain valid on the
                    # sphere for visualization and are projected on the fly to Polar
                    # Stereographic during raster extraction.
                    aCoord_origin = get_geometry_coordinates(geometry)
                    is_cap, _ = is_polar_cap_polygon(aCoord_origin)
                    # Fix longitude coordinates using GDAL
                    fixed_geometry = fix_longitude_range_gdal(geometry)
                    # Ensure the geometry is 2D
                    if fixed_geometry is not None:
                        fixed_geometry.FlattenTo2D()
                    # Handle IDL crossing for non-polar-cap polygon geometries if requested
                    if (
                        handle_idl_crossing
                        and not is_cap
                        and geometry_type
                        in [
                            "POLYGON",
                            "MULTIPOLYGON",
                        ]
                    ):
                        # Check for IDL crossing after longitude normalization
                        aCoord = get_geometry_coordinates(fixed_geometry)
                        handler = IdlHandler(IdlStrategy.CHECK_ONLY)
                        # Detect crossing
                        result = handler.detect(aCoord)
                        bCross_idl = result.crosses_idl
                        aCoord_updated = result.adjusted_coords
                        # bCross_idl, aCoord_updated = (
                        #    check_cross_international_date_line_polygon(aCoord)
                        # )

                        if bCross_idl:
                            idl_crossing_count += 1
                            logger.info(
                                f"Feature ID {pFeature.GetFID()} crosses the International Date Line. Splitting..."
                            )
                            handler = IdlHandler(IdlStrategy.SPLIT)
                            # Detect crossing
                            result = handler.detect(aCoord)
                            eastern_polygon, western_polygon = result.sub_polygons

                            # Create a multipolygon geometry (force 2D)
                            pGeometry_multi = ogr.Geometry(ogr.wkbMultiPolygon)

                            # Create eastern polygon
                            pPolygon_eastern = ogr.Geometry(ogr.wkbPolygon)
                            pLinearRing_eastern = ogr.Geometry(ogr.wkbLinearRing)
                            for coord in eastern_polygon:
                                # Force 2D by only using x,y coordinates
                                pLinearRing_eastern.AddPoint_2D(coord[0], coord[1])
                            pLinearRing_eastern.CloseRings()
                            pPolygon_eastern.AddGeometry(pLinearRing_eastern)
                            # Ensure the polygon is 2D
                            pPolygon_eastern.FlattenTo2D()
                            pGeometry_multi.AddGeometry(pPolygon_eastern)

                            # Create western polygon
                            pPolygon_western = ogr.Geometry(ogr.wkbPolygon)
                            pLinearRing_western = ogr.Geometry(ogr.wkbLinearRing)
                            for coord in western_polygon:
                                # Force 2D by only using x,y coordinates
                                pLinearRing_western.AddPoint_2D(coord[0], coord[1])
                            pLinearRing_western.CloseRings()
                            pPolygon_western.AddGeometry(pLinearRing_western)
                            # Ensure the polygon is 2D
                            pPolygon_western.FlattenTo2D()
                            pGeometry_multi.AddGeometry(pPolygon_western)

                            # Ensure the entire multipolygon is 2D
                            pGeometry_multi.FlattenTo2D()
                            final_geometry = pGeometry_multi
                        else:
                            if aCoord_updated is not None:
                                # Update fixed_geometry with adjusted coordinates to create a polygon, usually because of IDL
                                fixed_geometry = create_geometry_from_coordinates(
                                    aCoord_updated, geometry_type
                                )
                                final_geometry = fixed_geometry
                            else:
                                final_geometry = fixed_geometry
                    else:
                        final_geometry = fixed_geometry

                    # Ensure final geometry is always 2D
                    if final_geometry is not None:
                        final_geometry.FlattenTo2D()

                    # Create output feature
                    pFeature_out = ogr.Feature(pLayer_out.GetLayerDefn())
                    pFeature_out.SetGeometry(final_geometry)

                    # Copy all field values
                    for iField in range(pLayerDefn.GetFieldCount()):
                        sField_name = pLayerDefn.GetFieldDefn(iField).GetName()
                        pFeature_out.SetField(
                            sField_name, pFeature.GetField(sField_name)
                        )

                    pLayer_out.CreateFeature(pFeature_out)
                    pFeature_out = None

                    processed_count += 1
                    if processed_count % 1000 == 0:
                        logger.info(
                            f"Processed {processed_count}/{nFeatures} features in layer '{layer_name}'..."
                        )

                except Exception as e:
                    logger.error(
                        f"Error processing feature ID {pFeature.GetFID()} in layer '{layer_name}': {str(e)}"
                    )
                    continue

            if handle_idl_crossing and idl_crossing_count > 0:
                logger.info(
                    f"Layer '{layer_name}': {processed_count} features processed, {idl_crossing_count} IDL crossings handled"
                )
            else:
                logger.info(
                    f"Layer '{layer_name}': {processed_count} features processed"
                )

            total_processed += processed_count

        # Cleanup
        pDataset_out.FlushCache()
        pDataset_out = None
        pDataset = None

        logger.info(
            f"Successfully processed {total_processed} total features and created fixed file: {sFilename_out}"
        )
        return True

    except Exception as e:
        logger.error(f"Error in fix_mesh_longitude_range_and_idl: {str(e)}")
        return False

    finally:
        # Ensure proper cleanup
        if pDataset_out is not None:
            pDataset_out.FlushCache()
            pDataset_out = None
        if pDataset is not None:
            pDataset = None


def create_geometry_from_coordinates(
    aCoord: NDArray[np.floating], geometry_type: str
) -> Optional["ogr.Geometry"]:
    """
    Create an OGR Geometry object from coordinate array based on specified geometry type.

    Args:
        aCoord (NDArray[np.floating]): Array of coordinates with shape (n, 2) or (n, 3)
        geometry_type (str): Type of geometry ('POLYGON', 'LINESTRING', 'POINT')

    Returns:
        Optional[ogr.Geometry]: OGR Geometry object, or None if geometry type is unsupported
    """
    if geometry_type == "POLYGON":
        pPolygon = ogr.Geometry(ogr.wkbPolygon)
        pLinearRing = ogr.Geometry(ogr.wkbLinearRing)
        for coord in aCoord:
            # Force 2D by only using x,y coordinates
            pLinearRing.AddPoint_2D(coord[0], coord[1])
        pLinearRing.CloseRings()
        pPolygon.AddGeometry(pLinearRing)
        # Ensure the polygon is 2D
        pPolygon.FlattenTo2D()
        return pPolygon
    elif geometry_type == "LINESTRING":
        pLineString = ogr.Geometry(ogr.wkbLineString)
        for coord in aCoord:
            pLineString.AddPoint(coord[0], coord[1])
        return pLineString
    elif geometry_type == "POINT":
        pPoint = ogr.Geometry(ogr.wkbPoint)
        pPoint.AddPoint(aCoord[0][0], aCoord[0][1])
        return pPoint
    else:
        logger.error(f"Unsupported geometry type for creation: {geometry_type}")
        return None


# =============================================================================
# Data Download Utilities using Pooch
# =============================================================================

import zipfile

# GitHub release information
GITHUB_ORG = "changliao1025"
GITHUB_REPO = "uraster_data"
RELEASE_TAG = "v0.1.6"
BASE_URL = (
    f"https://github.com/{GITHUB_ORG}/{GITHUB_REPO}/releases/download/{RELEASE_TAG}/"
)

# Define which examples have multi-part archives
MULTIPART_EXAMPLES = {
    6: 4,  # Example 6 has 4 parts
}

_DATA_FETCHER = None


def is_pooch_available() -> bool:
    """Check if pooch is installed without printing warnings."""
    try:
        import pooch  # noqa: F401

        return True
    except ImportError:
        return False


def _get_pooch():
    """Lazily import pooch when needed by example downloading functions."""
    try:
        import pooch

        return pooch
    except ImportError:
        raise ImportError(
            "Pooch is required for example data download. Install it with: pip install pooch"
        )


def _get_data_fetcher():
    """Lazily initialize the Pooch instance on first example download."""
    global _DATA_FETCHER
    if _DATA_FETCHER is None:
        pooch = _get_pooch()
        _DATA_FETCHER = pooch.create(
            path=pooch.os_cache("uraster"),
            base_url=BASE_URL,
            registry={
                "example_1.zip": None,
                "example_2.zip": None,
                "example_3.zip": None,
                "example_4.zip": None,
                "example_5.zip": None,
                "example_7.zip": None,
                "example_8.zip": None,
                "example_9.zip": None,
                "example_6_part_1.zip": None,
                "example_6_part_2.zip": None,
                "example_6_part_3.zip": None,
            },
        )
    return _DATA_FETCHER


def __getattr__(name: str):
    """Support lazy evaluation of module attributes like POOCH_AVAILABLE and DATA_FETCHER."""
    if name == "POOCH_AVAILABLE":
        return is_pooch_available()
    if name == "DATA_FETCHER":
        return _get_data_fetcher()
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def _has_tqdm() -> bool:
    """Check if tqdm is available for Pooch progress bars."""
    try:
        import tqdm  # noqa: F401

        return True
    except ImportError:
        return False


def download_multipart_example(
    example_number: int, num_parts: int, extract_dir: Optional[str] = None
) -> str:
    """
    Download and extract multi-part zip files for an example.

    Parameters
    ----------
    example_number : int
        The example number
    num_parts : int
        Number of parts to download
    extract_dir : str, optional
        Directory where files should be extracted

    Returns
    -------
    str
        Path to the extracted example directory
    """
    fetcher = _get_data_fetcher()

    print(
        f"Downloading example {example_number} data (multi-part archive with {num_parts} parts)..."
    )

    # Download all parts
    part_files = []
    for part_num in range(1, num_parts + 1):
        filename = f"example_{example_number}_part_{part_num}.zip"
        print(f"Downloading part {part_num}/{num_parts}: {filename}")

        try:
            # Download the part (no extraction yet)
            file_path = fetcher.fetch(filename, progressbar=_has_tqdm())
            part_files.append(file_path)
            print(f"  ✓ Downloaded: {filename}")
        except ValueError as e:
            if "tqdm" in str(e):
                file_path = fetcher.fetch(filename, progressbar=False)
                part_files.append(file_path)
                print(f"  ✓ Downloaded: {filename}")
            else:
                print(f"  ✗ Error downloading {filename}: {e}")
                raise
        except Exception as e:
            print(f"  ✗ Error downloading {filename}: {e}")
            raise

    # Extract all parts to the same location
    if extract_dir is None:
        extract_dir = os.path.join(fetcher.path, f"example_{example_number}")
    else:
        extract_dir = os.path.join(extract_dir, f"example_{example_number}")

    os.makedirs(extract_dir, exist_ok=True)

    print(f"Extracting {num_parts} parts to: {extract_dir}")
    all_extracted_files = []

    for part_file in part_files:
        try:
            with zipfile.ZipFile(part_file, "r") as zip_ref:
                zip_ref.extractall(extract_dir)
                all_extracted_files.extend(zip_ref.namelist())
        except Exception as e:
            print(f"  ✗ Error extracting {part_file}: {e}")
            raise

    # Organize files into input directory if not already organized
    input_dir = os.path.join(extract_dir, "input")
    if not os.path.exists(input_dir):
        import shutil

        os.makedirs(input_dir, exist_ok=True)
        # Move all extracted files to input directory (excluding directories)
        for item in os.listdir(extract_dir):
            item_path = os.path.join(extract_dir, item)
            if os.path.isfile(item_path) and item != "input":
                dest_path = os.path.join(input_dir, item)
                if not os.path.exists(dest_path):
                    shutil.move(item_path, dest_path)
        print(f"  Organized files into input directory")

    print(f"✓ Extracted {len(all_extracted_files)} files from {num_parts} parts")
    return extract_dir


def download_example_data(
    example_number: int, extract_dir: Optional[str] = None
) -> str:
    """
    Download and extract data files for a specific example.

    This function downloads the example zip file(s) from the GitHub release
    and extracts it to a specified directory or to the cache.
    Handles both single and multi-part archives.

    Parameters
    ----------
    example_number : int
        The example number (e.g., 1, 2, 3, etc.)
    extract_dir : str, optional
        Directory where the files should be extracted. If None, extracts
        to the Pooch cache directory.

    Returns
    -------
    str
        Path to the extracted example directory

    Examples
    --------
    >>> example_dir = download_example_data(1)
    >>> print(f"Example 1 data extracted to: {example_dir}")

    >>> # Extract to a specific location
    >>> example_dir = download_example_data(1, extract_dir='./data')
    """
    fetcher = _get_data_fetcher()

    # Check if this is a multi-part example
    if example_number in MULTIPART_EXAMPLES:
        num_parts = MULTIPART_EXAMPLES[example_number]
        return download_multipart_example(example_number, num_parts, extract_dir)

    # Single zip file
    filename = f"example_{example_number}.zip"

    print(f"Downloading example {example_number} data...")
    print(f"Source: {BASE_URL}{filename}")

    try:
        # Fetch the zip file via Pooch (handles caching and checksum verification)
        try:
            zip_path = fetcher.fetch(filename, progressbar=_has_tqdm())
        except ValueError as e:
            if "tqdm" in str(e):
                zip_path = fetcher.fetch(filename, progressbar=False)
            else:
                raise

        base_dir = str(fetcher.path) if extract_dir is None else extract_dir
        example_dir = os.path.join(base_dir, f"example_{example_number}")
        prefix = f"example_{example_number}/"

        os.makedirs(base_dir, exist_ok=True)
        extracted_files = []
        with zipfile.ZipFile(zip_path, "r") as zip_ref:
            members = [
                m
                for m in zip_ref.namelist()
                if m and not m.startswith("__MACOSX/") and not m.endswith("/")
            ]
            if not members:
                raise ValueError(f"No files extracted from {filename}")

            has_example_prefix = all(m.startswith(prefix) for m in members)
            extract_target = base_dir if has_example_prefix else example_dir
            os.makedirs(extract_target, exist_ok=True)

            for member in members:
                dest_path = os.path.join(extract_target, member)
                if not os.path.exists(dest_path):
                    zip_ref.extract(member, extract_target)
                extracted_files.append(dest_path)

        # Organize loose files into input directory if not already organized
        input_dir = os.path.join(example_dir, "input")
        if not os.path.exists(input_dir):
            import shutil

            os.makedirs(input_dir, exist_ok=True)
            for item in os.listdir(example_dir):
                item_path = os.path.join(example_dir, item)
                if os.path.isfile(item_path) and item != "input":
                    dest_path = os.path.join(input_dir, item)
                    if not os.path.exists(dest_path):
                        shutil.move(item_path, dest_path)
            print("  Organized files into input directory")

        print(f"✓ Downloaded and extracted: {filename}")
        print(f"  Location: {example_dir}")
        print(f"  Files extracted: {len(extracted_files)}")
        return example_dir

    except Exception as e:
        print(f"✗ Error downloading {filename}: {e}")
        raise


def create_resource_symlinks(
    source_example: int,
    target_example: int,
    target_dir: str,
    filenames: Optional[Union[str, List[str]]],
    file_patterns: List[str],
    resource_type: str,
    extract_dir: Optional[str] = None,
    iFlag_clean_existing: bool = True,
) -> None:
    """
    Create symbolic links to resource files from another example.

    Parameters
    ----------
    source_example : int
        Example number to get resources from
    target_example : int
        Example number where symlinks will be created (used to derive source path)
    target_dir : str
        Target directory where symlinks will be created
    filenames : str, list of str, or None
        Specific filename(s) to link. If None, links all files matching patterns.
    file_patterns : list of str
        File patterns to match (e.g., ['*.tif', '*.tiff'])
    resource_type : str
        Type of resource for logging ('mesh' or 'raster')
    extract_dir : str, optional
        Directory where files are extracted
    iFlag_clean_existing : bool, optional
        If True, removes existing symlinks for this resource type before creating new ones.
        Default is True.
    """
    import glob

    # Try to derive source path from target path to avoid unnecessary downloads
    # Replace target example number with source example number in the path
    source_input_dir = None

    # Check if we can derive the source path from target_dir
    if f"example_{target_example}" in target_dir:
        potential_source_dir = target_dir.replace(
            f"example_{target_example}", f"example_{source_example}"
        )
        if os.path.exists(potential_source_dir):
            source_input_dir = potential_source_dir
            logger.info(
                f"Found existing source data for example {source_example}, skipping download"
            )

    # If source not found locally, download it
    if source_input_dir is None:
        logger.info(f"Downloading source data for example {source_example}...")
        source_paths = download_example_data(source_example, extract_dir=extract_dir)
        source_input_dir = os.path.join(source_paths, "input")

    if not os.path.exists(source_input_dir):
        logger.warning(
            f"Source input directory not found for example {source_example}: {source_input_dir}"
        )
        return

    # Ensure target directory exists
    os.makedirs(target_dir, exist_ok=True)

    # Clean existing symlinks for this resource type if requested
    if iFlag_clean_existing:
        cleaned_count = 0
        for pattern in file_patterns:
            pattern_path = os.path.join(target_dir, pattern)
            for target_file in glob.glob(pattern_path):
                if os.path.islink(target_file):
                    try:
                        os.remove(target_file)
                        cleaned_count += 1
                        logger.info(
                            f"Removed existing symlink: {os.path.basename(target_file)}"
                        )
                    except OSError as e:
                        logger.warning(f"Failed to remove symlink {target_file}: {e}")

        if cleaned_count > 0:
            logger.info(f"Cleaned {cleaned_count} existing {resource_type} symlink(s)")

    # Determine which files to link
    files_to_link = []

    if filenames is not None:
        # Specific files requested
        if isinstance(filenames, str):
            filenames = [filenames]

        for filename in filenames:
            source_file = os.path.join(source_input_dir, filename)
            if os.path.exists(source_file):
                files_to_link.append((filename, source_file))
            else:
                logger.warning(
                    f"Requested {resource_type} file not found: {filename} in example {source_example}"
                )
    else:
        # Link all files matching patterns
        for pattern in file_patterns:
            pattern_path = os.path.join(source_input_dir, pattern)
            matched_files = glob.glob(pattern_path)
            for source_file in matched_files:
                filename = os.path.basename(source_file)
                files_to_link.append((filename, source_file))

    if not files_to_link:
        logger.warning(
            f"No {resource_type} files found to link from example {source_example}"
        )
        return

    # Create symbolic links
    linked_count = 0
    for filename, source_file in files_to_link:
        target_file = os.path.join(target_dir, filename)

        # Skip if target already exists and points to the same source
        if os.path.islink(target_file):
            if os.readlink(target_file) == source_file:
                logger.info(f"Symlink already exists and is correct: {filename}")
                linked_count += 1
                continue
            else:
                # Remove old symlink pointing to different source
                os.remove(target_file)
                logger.info(f"Removed outdated symlink: {filename}")
        elif os.path.exists(target_file):
            # Regular file exists - skip to avoid overwriting user data
            logger.warning(
                f"Regular file already exists (not a symlink), skipping: {filename}"
            )
            continue

        try:
            # Create symbolic link
            os.symlink(source_file, target_file)
            linked_count += 1
            logger.info(f"Created symlink: {filename} -> example {source_example}")
        except OSError as e:
            logger.warning(f"Failed to create symlink for {filename}: {e}")

    if linked_count > 0:
        logger.info(
            f"Successfully linked {linked_count} {resource_type} file(s) from example {source_example}"
        )


def get_example_paths(
    example_number: int,
    extract_dir: Optional[str] = None,
    iUse_other_example_mesh: Optional[int] = None,
    iUse_other_example_raster: Optional[int] = None,
    mesh_filename: Optional[str] = None,
    raster_filenames: Optional[Union[str, List[str]]] = None,
) -> Dict[str, str]:
    """
    Get paths to example data directories, downloading if necessary.

    Optionally create symbolic links to reuse mesh or raster files from other examples,
    avoiding redundant data downloads and storage.

    This is a convenience function that downloads the example data and
    returns the input and output directory paths. It can also create symbolic links
    to mesh and raster files from other examples for efficient resource sharing.

    Parameters
    ----------
    example_number : int
        The example number (e.g., 1, 2, 3, etc.)
    extract_dir : str, optional
        Directory where files should be extracted
    iUse_other_example_mesh : int, optional
        Example number to reuse mesh from. If specified, creates symbolic links
        to mesh files from that example's input directory.
    iUse_other_example_raster : int, optional
        Example number to reuse raster from. If specified, creates symbolic links
        to raster files from that example's input directory.
    mesh_filename : str, optional
        Specific mesh filename to link. If None, links all mesh files (*.geojson, *.shp, etc.)
    raster_filenames : str or list of str, optional
        Specific raster filename(s) to link. If None, links all raster files (*.tif, *.tiff, etc.)

    Returns
    -------
    dict
        Dictionary with keys:
        - 'base': base example directory
        - 'input': input data directory
        - 'output': output directory

    Examples
    --------
    >>> # Basic usage - download example 1 data
    >>> paths = get_example_paths(1)
    >>> input_dir = paths['input']
    >>> output_dir = paths['output']

    >>> # Reuse mesh from example 1 and raster from example 4 in example 10
    >>> paths = get_example_paths(10,
    ...                           iUse_other_example_mesh=1,
    ...                           iUse_other_example_raster=4)

    >>> # Reuse specific files
    >>> paths = get_example_paths(10,
    ...                           iUse_other_example_mesh=1,
    ...                           mesh_filename='rhealpix_China_res6.geojson',
    ...                           iUse_other_example_raster=4,
    ...                           raster_filenames='China_CH4_emission_2020.tif')

    >>> # Use in your code
    >>> mesh_file = os.path.join(paths['input'], 'rhealpix_global_res3.geojson')
    >>> raster_file = os.path.join(paths['input'], 'EDGAR_CH4_emission_global_2015.tiff')
    """
    example_dir = download_example_data(example_number, extract_dir=extract_dir)

    # Construct paths
    input_dir = os.path.join(example_dir, "input")
    output_dir = os.path.join(example_dir, "output")

    # Ensure output directory exists
    os.makedirs(output_dir, exist_ok=True)

    # Create symbolic links for mesh files from another example
    if iUse_other_example_mesh is not None:
        create_resource_symlinks(
            source_example=iUse_other_example_mesh,
            target_example=example_number,
            target_dir=input_dir,
            filenames=mesh_filename,
            file_patterns=["*.geojson", "*.shp", "*.gpkg", "*.json"],
            resource_type="mesh",
            extract_dir=extract_dir,
        )

    # Create symbolic links for raster files from another example
    if iUse_other_example_raster is not None:
        create_resource_symlinks(
            source_example=iUse_other_example_raster,
            target_example=example_number,
            target_dir=input_dir,
            filenames=raster_filenames,
            file_patterns=["*.tif", "*.tiff", "*.nc", "*.hdf"],
            resource_type="raster",
            extract_dir=extract_dir,
        )

    return {"base": example_dir, "input": input_dir, "output": output_dir}


def list_example_files(
    example_number: int, extract_dir: Optional[str] = None
) -> Dict[str, List[str]]:
    """
    List all files in the downloaded example.

    Parameters
    ----------
    example_number : int
        The example number
    extract_dir : str, optional
        Directory where files are extracted

    Returns
    -------
    dict
        Dictionary with 'input' and 'output' lists of files
    """
    paths = get_example_paths(example_number, extract_dir=extract_dir)

    result: Dict[str, List[str]] = {"input": [], "output": []}

    if os.path.exists(paths["input"]):
        result["input"] = os.listdir(paths["input"])

    if os.path.exists(paths["output"]):
        result["output"] = os.listdir(paths["output"])

    return result


def get_cache_location() -> str:
    """
    Get the location of the Pooch cache directory.

    Returns
    -------
    str
        Path to cache directory
    """
    fetcher = _get_data_fetcher()
    return fetcher.path


def get_safe_max_workers(
    requested_workers: Optional[int] = None, n_tasks: int = 1
) -> int:
    """Determine a safe worker count for multiprocessing.

    Prevents Out-Of-Memory (OOM) crashes in cloud/container environments
    (such as MyBinder, JupyterHub, Kubernetes, and Docker) where os.cpu_count()
    reports the host node's physical CPU cores (e.g. 48 or 64) rather than
    the container's restricted cgroup quota and memory limits.

    Args:
        requested_workers: Explicit user-specified worker count, if any.
        n_tasks: Total number of tasks to process.

    Returns:
        Safe integer number of workers (at least 1).
    """
    if requested_workers is not None and requested_workers > 0:
        return min(requested_workers, max(1, n_tasks))

    # Check environment variable override
    env_override = os.environ.get("URASTER_MAX_WORKERS") or os.environ.get(
        "MAX_WORKERS"
    )
    if env_override:
        try:
            return min(max(1, int(env_override)), max(1, n_tasks))
        except ValueError:
            pass

    # Check cgroup CPU quota (Linux containers / Docker / Kubernetes)
    cgroup_cpus: Optional[int] = None
    # cgroup v2
    try:
        if os.path.exists("/sys/fs/cgroup/cpu.max"):
            with open("/sys/fs/cgroup/cpu.max") as f:
                parts = f.read().strip().split()
                if len(parts) == 2 and parts[0] != "max":
                    cgroup_cpus = max(1, int(int(parts[0]) / int(parts[1])))
    except Exception:
        pass

    # cgroup v1
    if cgroup_cpus is None:
        try:
            quota_file = "/sys/fs/cgroup/cpu/cpu.cfs_quota_us"
            period_file = "/sys/fs/cgroup/cpu/cpu.cfs_period_us"
            if os.path.exists(quota_file) and os.path.exists(period_file):
                with open(quota_file) as f:
                    cfs_quota = int(f.read().strip())
                with open(period_file) as f:
                    cfs_period = int(f.read().strip())
                if cfs_quota > 0 and cfs_period > 0:
                    cgroup_cpus = max(1, int(cfs_quota / cfs_period))
        except Exception:
            pass

    # Process affinity (if restricted)
    affinity_cpus = None
    try:
        if hasattr(os, "sched_getaffinity"):
            affinity_cpus = len(os.sched_getaffinity(0))
    except Exception:
        pass

    # Default physical cores
    try:
        from multiprocessing import cpu_count

        raw_cpus = cpu_count()
    except Exception:
        raw_cpus = 1

    detected = cgroup_cpus or affinity_cpus or raw_cpus or 1

    # Check if running in a cloud/containerized notebook (Binder, JupyterHub)
    is_remote_jupyter = (
        "BINDER_SERVICE_PREFIX" in os.environ
        or "JUPYTERHUB_SERVICE_PREFIX" in os.environ
        or "BINDER_PORT" in os.environ
    )
    if is_remote_jupyter:
        # Strict clamp for MyBinder (2GB RAM limit shared across all processes)
        return min(detected, 2, max(1, n_tasks))

    # General safety clamp to prevent spawning dozens of heavy GDAL processes
    return min(detected, 8, max(1, n_tasks))


def clear_cache() -> None:
    """
    Clear the Pooch cache directory.

    This removes all downloaded files and forces fresh downloads.
    """
    import shutil

    cache_dir = get_cache_location()
    if os.path.exists(cache_dir):
        shutil.rmtree(cache_dir)
        print(f"✓ Cache cleared: {cache_dir}")
    else:
        print("Cache directory does not exist.")
