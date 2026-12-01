"""
Visualization module for uraster class.

This module contains all visualization-related methods that were moved from the main uraster class
to reduce the size of the main uraster.py file and improve code organization.

Features:
- 3D mesh visualization using GeoVista
- Interactive and static rendering modes
- Animation support with rotation and camera movement
- Comprehensive error handling and validation
- Support for multiple output formats
"""

import logging
import os
import sys
import traceback
from typing import Any, Dict, List, Optional, Tuple, Union

import numpy as np
from osgeo import gdal, ogr

gdal.UseExceptions()

from pyearthviz3d.geovista.animate_rotating_frames import animate_rotating_frames
from pyearthviz3d.geovista.map_single_frame import map_single_frame
from pyearthviz3d.geovista.utility import (
    AnimationConfig,
    ScalarBarConfig,
    VisualizationConfig,
)

from uraster import utility
from uraster.classes.sraster import SRaster
from uraster.utility import setup_logger

logger = setup_logger(__name__.split(".")[-1])
CRS = "EPSG:4326"


def _is_in_notebook() -> bool:
    """Check if code is running inside a Jupyter notebook / IPython kernel."""
    try:
        from IPython import get_ipython

        shell = get_ipython()
        if shell is None:
            return False
        shell_class = shell.__class__.__name__
        return "ZMQInteractiveShell" in shell_class or "Shell" in shell_class
    except Exception:
        return False


def _ensure_display_environment() -> None:
    """Ensure a virtual display (Xvfb) and Jupyter server proxy settings are configured."""
    if sys.platform == "linux" and not os.environ.get("DISPLAY"):
        try:
            import shutil

            if shutil.which("Xvfb"):
                import subprocess

                subprocess.Popen(
                    ["Xvfb", ":99", "-screen", "0", "1024x768x24"],
                    stdout=subprocess.DEVNULL,
                    stderr=subprocess.DEVNULL,
                )
                os.environ["DISPLAY"] = ":99"
        except Exception:
            pass

    # Silence verbose third-party loggers that flood Jupyter IOPub channel
    for noisy_logger in [
        "trame",
        "trame_server",
        "trame_client",
        "trame_rca",
        "wslink",
        "aiohttp",
        "matplotlib",
        "asyncio",
    ]:
        logging.getLogger(noisy_logger).setLevel(logging.WARNING)
    try:
        import pyvista as pv

        if hasattr(pv, "global_theme") and hasattr(pv.global_theme, "trame"):
            is_remote_jupyter = (
                "JUPYTERHUB_SERVICE_PREFIX" in os.environ
                or "BINDER_SERVICE_PREFIX" in os.environ
                or "JPY_PARENT_PID" in os.environ
                or os.environ.get("PYVISTA_TRAME_SERVER_PROXY_ENABLED", "").lower()
                in ("true", "1")
            )
            if is_remote_jupyter:
                pv.global_theme.trame.server_proxy_enabled = True

            # Default Trame view directly to client (Local) mode so the viewer does not start in
            # Remote mode requiring manual toggle of the Remote/Local switch.
            if hasattr(pv.global_theme.trame, "default_mode"):
                pv.global_theme.trame.default_mode = "client"

        # In notebook environments, default to client-side WebGL rendering (VTK.js)
        # for fast, responsive 60 FPS local GPU interaction without streaming lag
        if _is_in_notebook() and hasattr(pv, "set_jupyter_backend"):
            current_backend = getattr(pv.global_theme, "jupyter_backend", None)
            if current_backend is None or current_backend == "trame":
                pv.set_jupyter_backend("client")
    except Exception:
        pass


_ensure_display_environment()

# Thresholds (in degrees) for classifying an extent as global vs. local/regional
_GLOBAL_LON_SPAN_THRESHOLD = 270.0
_GLOBAL_LAT_SPAN_THRESHOLD = 110.0
_DEFAULT_GLOBAL_ZOOM = 0.7
_MAX_AUTO_ZOOM = 25.0


def _is_global_extent(lon_span: float, lat_span: float) -> bool:
    """Return True if the angular extent covers most of the globe."""
    return (
        lon_span >= _GLOBAL_LON_SPAN_THRESHOLD
        and lat_span >= _GLOBAL_LAT_SPAN_THRESHOLD
    )


def _normalize_longitude(lon: float) -> float:
    """Normalize longitude into [-180, 180] degrees."""
    return ((lon + 180.0) % 360.0) - 180.0


def _zoom_from_angular_radius(max_alpha_rad: float) -> float:
    """Compute a camera zoom factor from the bounding spherical-cap angular radius."""
    if not np.isfinite(max_alpha_rad) or max_alpha_rad <= 0.0:
        return _DEFAULT_GLOBAL_ZOOM
    clamped_alpha = min(float(max_alpha_rad), np.pi / 2.0)
    proj_radius = float(np.sin(clamped_alpha))
    if proj_radius <= 1e-4:
        return _MAX_AUTO_ZOOM
    # Leave ~25% margin around regional meshes so the vertical colorbar does not overlap
    zoom = 0.72 * _DEFAULT_GLOBAL_ZOOM / proj_radius
    return float(np.clip(zoom, _DEFAULT_GLOBAL_ZOOM, _MAX_AUTO_ZOOM))


def _compute_raster_camera(
    pUraster_instance: Any,
) -> Optional[Tuple[float, float, float, bool]]:
    """Compute (lon, lat, zoom, is_global) from self.aExtent_rasters ([xmin, xmax, ymin, ymax])."""
    extent = getattr(pUraster_instance, "aExtent_rasters", None)
    if extent is None or len(extent) < 4:
        return None
    try:
        xmin, xmax, ymin, ymax = (
            float(extent[0]),
            float(extent[1]),
            float(extent[2]),
            float(extent[3]),
        )
    except (TypeError, ValueError):
        return None
    if not np.all(np.isfinite([xmin, xmax, ymin, ymax])):
        return None

    lon_span = abs(xmax - xmin)
    lat_span = abs(ymax - ymin)
    is_global = _is_global_extent(lon_span, lat_span)
    if is_global:
        return 0.0, 0.0, _DEFAULT_GLOBAL_ZOOM, True

    focus_lon = _normalize_longitude((xmin + xmax) / 2.0)
    focus_lat = float(np.clip((ymin + ymax) / 2.0, -90.0, 90.0))

    # Compute exact spherical angular radius from center to raster boundary points
    sample_lons = np.deg2rad(
        np.array([xmin, xmax, xmax, xmin, focus_lon, focus_lon, xmin, xmax])
    )
    sample_lats = np.deg2rad(
        np.clip(
            np.array([ymin, ymin, ymax, ymax, ymin, ymax, focus_lat, focus_lat]),
            -90.0,
            90.0,
        )
    )
    clon = np.deg2rad(focus_lon)
    clat = np.deg2rad(focus_lat)
    ux = np.cos(clat) * np.cos(clon)
    uy = np.cos(clat) * np.sin(clon)
    uz = np.sin(clat)

    vx = np.cos(sample_lats) * np.cos(sample_lons)
    vy = np.cos(sample_lats) * np.sin(sample_lons)
    vz = np.sin(sample_lats)
    dots = np.clip(vx * ux + vy * uy + vz * uz, -1.0, 1.0)
    max_alpha = float(np.max(np.arccos(dots)))
    zoom = _zoom_from_angular_radius(max_alpha)

    return focus_lon, focus_lat, zoom, False


def _compute_mesh_camera(
    pUraster_instance: Any,
) -> Optional[Tuple[float, float, float, bool]]:
    """Compute (lon, lat, zoom, is_global) from mesh vertices using antimeridian-safe spherical math."""
    lons = getattr(pUraster_instance, "aVertex_longititude", None)
    lats = getattr(pUraster_instance, "aVertex_latitude", None)
    if lons is None or lats is None:
        return None

    lons_arr = np.asarray(lons, dtype=np.float64)
    lats_arr = np.asarray(lats, dtype=np.float64)
    if lons_arr.size == 0 or lats_arr.size == 0 or lons_arr.size != lats_arr.size:
        return None

    valid_mask = np.isfinite(lons_arr) & np.isfinite(lats_arr)
    if not np.any(valid_mask):
        return None

    lons_valid = lons_arr[valid_mask]
    lats_valid = np.clip(lats_arr[valid_mask], -90.0, 90.0)

    # Latitude span
    lat_span = float(np.max(lats_valid) - np.min(lats_valid))

    # Circular longitude span (handles antimeridian crossings)
    lons_wrapped = np.sort(np.mod(lons_valid, 360.0))
    if lons_wrapped.size == 1:
        lon_span = 0.0
    else:
        gaps = np.diff(lons_wrapped)
        wrap_gap = (360.0 - lons_wrapped[-1]) + lons_wrapped[0]
        max_gap = float(max(np.max(gaps), wrap_gap))
        lon_span = max(0.0, 360.0 - max_gap)

    is_global = _is_global_extent(lon_span, lat_span)
    if is_global:
        return 0.0, 0.0, _DEFAULT_GLOBAL_ZOOM, True

    # Spherical centroid (antimeridian- and pole-safe)
    lon_rad = np.deg2rad(lons_valid)
    lat_rad = np.deg2rad(lats_valid)
    cos_lat = np.cos(lat_rad)
    vx = cos_lat * np.cos(lon_rad)
    vy = cos_lat * np.sin(lon_rad)
    vz = np.sin(lat_rad)

    mx = float(np.mean(vx))
    my = float(np.mean(vy))
    mz = float(np.mean(vz))

    norm = float(np.sqrt(mx * mx + my * my + mz * mz))
    if norm < 1e-6:
        return 0.0, 0.0, _DEFAULT_GLOBAL_ZOOM, False

    ux, uy, uz = mx / norm, my / norm, mz / norm
    horiz = float(np.hypot(ux, uy))
    focus_lat = float(np.rad2deg(np.arctan2(uz, horiz)))
    focus_lon = float(np.rad2deg(np.arctan2(uy, ux))) if horiz >= 1e-6 else 0.0

    # Bounding spherical-cap angular radius for zoom estimation
    dots = np.clip(vx * ux + vy * uy + vz * uz, -1.0, 1.0)
    max_alpha = float(np.max(np.arccos(dots)))
    zoom = _zoom_from_angular_radius(max_alpha)

    return focus_lon, focus_lat, zoom, False


def _determine_default_camera(
    pUraster_instance: Any,
    vis_cfg: Dict[str, Any],
    source: str = "auto",
    is_animation: bool = False,
) -> Tuple[float, float, float]:
    """Determine default (longitude, latitude, zoom_factor) for the camera.

    Priority:
        1. Explicit ``focus_coordinates`` / ``zoom_factor`` in workflow visualization config.
        2. Local (non-global) extent from raster and/or mesh depending on ``source``:
           - ``"raster"``: raster extent only
           - ``"mesh"``: mesh extent only (falls back to raster if mesh unavailable)
           - ``"auto"``: local raster extent if available, else local mesh extent
        3. Global defaults ``(0.0, 0.0, 0.7)`` when extent is global or unavailable.
           For 360° rotating animations, zoom defaults to ``0.7`` unless set in config.
    """
    default_lon = 0.0
    default_lat = 0.0
    default_zoom = _DEFAULT_GLOBAL_ZOOM

    if source == "raster":
        candidates = [_compute_raster_camera(pUraster_instance)]
    elif source == "mesh":
        mesh_res = _compute_mesh_camera(pUraster_instance)
        candidates = (
            [mesh_res]
            if mesh_res is not None
            else [_compute_raster_camera(pUraster_instance)]
        )
    else:
        candidates = [
            _compute_raster_camera(pUraster_instance),
            _compute_mesh_camera(pUraster_instance),
        ]

    for res in candidates:
        if res is not None:
            lon, lat, zoom, is_global = res
            if not is_global:
                default_lon = lon
                default_lat = lat
                if not is_animation:
                    default_zoom = zoom
                break

    focus_coords = vis_cfg.get("focus_coordinates")
    if focus_coords and len(focus_coords) >= 2:
        default_lon, default_lat = float(focus_coords[0]), float(focus_coords[1])

    cfg_zoom = vis_cfg.get("zoom_factor")
    if cfg_zoom is not None:
        default_zoom = float(cfg_zoom)

    return default_lon, default_lat, default_zoom


def _safe_map_single_frame(*args: Any, **kwargs: Any) -> Any:
    """Wrap map_single_frame to preserve interactive Trame sessions in Jupyter notebooks.

    In Jupyter notebooks, plotter.show() returns asynchronously while the Trame widget
    is active. If plotter.close() is called immediately in a finally block, it wipes
    all actors (view props) from the renderer and finalizes the window, causing an empty
    white display in the notebook. This wrapper prevents plotter.close() from closing
    the renderer during interactive notebook sessions.
    """
    sFilename_out = kwargs.get("sFilename_out")
    if len(args) >= 7 and sFilename_out is None:
        sFilename_out = args[6]

    if sFilename_out is None and _is_in_notebook():
        import pyvista as pv

        if hasattr(pv, "set_jupyter_backend"):
            current_backend = getattr(pv.global_theme, "jupyter_backend", None)
            if current_backend is None or current_backend == "trame":
                pv.set_jupyter_backend("client")

        if hasattr(pv, "global_theme") and hasattr(pv.global_theme, "trame"):
            if hasattr(pv.global_theme.trame, "default_mode"):
                pv.global_theme.trame.default_mode = "client"

        current_backend = getattr(pv.global_theme, "jupyter_backend", None)
        if current_backend != "static":
            orig_close = pv.Plotter.close
            try:
                pv.Plotter.close = lambda self, *a, **k: None  # type: ignore[assignment]
                return map_single_frame(*args, **kwargs)
            finally:
                pv.Plotter.close = orig_close  # type: ignore[assignment]
        else:
            return map_single_frame(*args, **kwargs)
    else:
        return map_single_frame(*args, **kwargs)


def visualize_raster(
    self,
    sFilename_out: Optional[str] = None,
    dLongitude_focus_in: Optional[float] = None,
    dLatitude_focus_in: Optional[float] = None,
    dZoom_factor: Optional[float] = None,
    iFlag_show_coastlines: bool = True,
    iFlag_show_graticule: bool = True,
    sColormap: Optional[str] = None,
    sCoastline_color: str = "black",
    dCoastline_width: float = 1.0,
    iFlag_verbose_in: bool = False,
) -> bool:
    """
    Visualize source raster data using GeoVista.

    Creates 3D visualization of raster data by converting rasters to mesh format
    and displaying them with proper geographic context.

    Args:
        sFilename_out: Output screenshot file path. If None, displays interactive viewer.
        dLongitude_focus_in: Camera focal point longitude in degrees (-180 to 180).
        dLatitude_focus_in: Camera focal point latitude in degrees (-90 to 90).
        dZoom_factor: Camera zoom level. Higher values zoom in.
        iFlag_show_coastlines: Show coastline overlay.
        iFlag_show_graticule: Show coordinate grid with labels.
        sColormap: Matplotlib colormap name for raster visualization.
        sCoastline_color: Color for coastlines. Default is 'black'.
        dCoastline_width: Line width for coastlines. Default is 1.0.
        iFlag_verbose_in: If True, print detailed progress messages.

    Returns:
        True if visualization successful, False otherwise

    Note:
        - Requires 'geovista' package: pip install geovista
        - Converts raster data to mesh format for 3D visualization
        - Multiple rasters can be overlaid
    """
    _ensure_display_environment()
    if not self.aFilename_source_raster:
        logger.error("No source raster files available for visualization")
        return False

    # Check defaults from workflow configuration if available
    vis_cfg = (
        getattr(self, "aConfig", {}).get("_visualization", {})
        if hasattr(self, "aConfig")
        else {}
    )
    default_lon, default_lat, default_zoom = _determine_default_camera(
        self, vis_cfg, source="raster"
    )

    if dLongitude_focus_in is None:
        dLongitude_focus_in = default_lon
    if dLatitude_focus_in is None:
        dLatitude_focus_in = default_lat
    if dZoom_factor is None:
        dZoom_factor = default_zoom
    if sColormap is None:
        sColormap = vis_cfg.get("colormap", "viridis")
    if sFilename_out is None and vis_cfg.get("raster_image"):
        out_ws = (
            getattr(self, "aConfig", {})
            .get("_outputs", {})
            .get("output_workspace", ".")
        )
        img_name = vis_cfg["raster_image"]
        sFilename_out = (
            img_name if os.path.isabs(img_name) else os.path.join(out_ws, img_name)
        )

    # Create configuration object
    config = VisualizationConfig(
        longitude_focus=dLongitude_focus_in,
        latitude_focus=dLatitude_focus_in,
        zoom_factor=dZoom_factor,
        show_coastlines=iFlag_show_coastlines,
        show_graticule=iFlag_show_graticule,
        colormap=sColormap,
        coastline_color=sCoastline_color,
        coastline_width=dCoastline_width,
        verbose=iFlag_verbose_in,
    )

    try:
        import geovista as gv

        if config.verbose:
            logger.info(
                f"Visualizing {len(self.aFilename_source_raster)} raster file(s)..."
            )

        # Setup plotter

        # Process each raster file
        for idx, sFilename in enumerate(self.aFilename_source_raster, 1):
            if config.verbose:
                logger.info(
                    f"Processing raster {idx}/{len(self.aFilename_source_raster)}: {os.path.basename(sFilename)}"
                )

            try:
                # geovista approach
                pRaster = SRaster(sFilename)
                pRaster.read_metadata()

                pRaster.create_raster_mesh()
                sFilename_raster_mesh = pRaster.sFilename_mesh
                aData = pRaster.read_data()
                # because the mesh starts from left left corner, we need to flip the data array
                aData = np.flipud(aData)

                if not os.path.exists(sFilename_raster_mesh):
                    logger.warning(
                        f"Raster mesh file not found: {sFilename_raster_mesh}"
                    )
                    continue

                # Load raster mesh and add to visualization
                # This would require additional implementation to read the mesh
                # and extract raster values as cell data
                if config.verbose:
                    logger.info(f"  Created raster mesh: {sFilename_raster_mesh}")

                # we need to use the same apporoach as in visualize_source_mesh to load the mesh
                raster_mesh_info = utility.rebuild_mesh_topology(
                    sFilename_raster_mesh, sField_unique_id=self.sField_unique_id
                )
                if raster_mesh_info is None:
                    logger.warning(
                        f"Failed to rebuild mesh topology for raster: {sFilename_raster_mesh}"
                    )
                    continue

                # Extract mesh data
                aVertex_longitude = raster_mesh_info["vertices_longitude"]
                aVertex_latitude = raster_mesh_info["vertices_latitude"]
                aConnectivity = raster_mesh_info["connectivity"]
                aCellID = raster_mesh_info["cell_ids"]
                pMesh_raster = gv.Transform.from_unstructured(
                    aVertex_longitude,
                    aVertex_latitude,
                    connectivity=aConnectivity,
                    crs=CRS,
                )

                name = f"Raster {idx} Data"
                pMesh_raster.cell_data[name] = (
                    aData  # Placeholder for actual raster values
                )
                sargs = {
                    "title": name,
                    "shadow": True,
                    "title_font_size": 10,
                    "label_font_size": 10,
                    "fmt": "%.0f",
                    "n_labels": 5,
                }
                aValid_cell_indices = np.where(np.isfinite(aCellID))[0]
                sScalar = name

            except Exception as e:
                logger.error(f"Error processing raster {sFilename}: {e}")
                continue

        # Handle output
        sUnit = ""
        style = "surface"

        _safe_map_single_frame(
            pMesh_raster,
            aValid_cell_indices,
            config,
            style=style,
            sScalar=sScalar,
            sUnit=sUnit,
            sFilename_out=sFilename_out,
        )
        return True

    except ImportError as e:
        logger.error(
            "GeoVista library not available. Install with: pip install geovista"
        )
        logger.error(f"Import error: {e}")
        return False

    except Exception as e:
        logger.error(f"Unexpected error during raster visualization: {e}")
        logger.error(f"Traceback: {traceback.format_exc()}")
        return False


def visualize_source_mesh(self, sFilename_out: Optional[str] = None, **kwargs) -> bool:
    """
    Visualize the source mesh topology using GeoVista 3D globe rendering.

    Creates an interactive or saved 3D visualization of the unstructured mesh
    with proper geographic context including coastlines and coordinate grid.

    Args:
        sFilename_out: Output screenshot file path. If None, displays interactive viewer.
            Supports formats: .png, .jpg, .svg

    Keyword Arguments (all optional with sensible defaults):
        dLongitude_focus_in: Camera focal point longitude in degrees (-180 to 180).
            Default is 0.0 (prime meridian).
        dLatitude_focus_in: Camera focal point latitude in degrees (-90 to 90).
            Default is 0.0 (equator).
        dImage_scale_in: Image scaling factor. Default is 1.0.
        dZoom_factor: Camera zoom level. Higher values zoom in. Default is 0.7.
        window_size_in: Window size as (width, height). Default is (800, 600).
        iFlag_show_coastlines: Show coastline overlay. Default is True.
        iFlag_show_graticule: Show coordinate grid with labels. Default is True.
        sCoastline_color: Color for coastlines. Default is 'black'.
        dCoastline_width: Line width for coastlines. Default is 1.0.
        iFlag_wireframe_only: Show only mesh edges without cell filling. Default is False.
        dEdge_width: Line width for mesh edges in wireframe mode. Default is 1.0.
        sEdge_color: Color for mesh edges in wireframe mode. Default is 'black'.
        iFlag_verbose_in: If True, print detailed progress messages. Default is False.

    Returns:
        True if visualization successful, False otherwise

    Note:
        - Requires 'geovista' package: pip install geovista
        - Interactive mode requires display environment
        - Mesh topology must be built before visualization (call rebuild_mesh_topology first)
        - Wireframe mode is useful for examining mesh structure and topology
    """
    # Set defaults for all optional parameters
    _ensure_display_environment()

    # 1. Determine default camera focus & zoom (config -> local mesh extent -> global defaults)
    vis_cfg = (
        getattr(self, "aConfig", {}).get("_visualization", {})
        if hasattr(self, "aConfig")
        else {}
    )
    default_lon, default_lat, default_zoom = _determine_default_camera(
        self, vis_cfg, source="mesh"
    )

    # 2. Check if output filename was specified in workflow config
    if sFilename_out is None and vis_cfg.get("source_mesh_image"):
        out_ws = (
            getattr(self, "aConfig", {})
            .get("_outputs", {})
            .get("output_workspace", ".")
        )
        img_name = vis_cfg["source_mesh_image"]
        sFilename_out = (
            img_name if os.path.isabs(img_name) else os.path.join(out_ws, img_name)
        )

    if sFilename_out:
        os.makedirs(os.path.dirname(os.path.abspath(sFilename_out)), exist_ok=True)

    mesh_cam = _compute_mesh_camera(self)
    is_regional = mesh_cam is not None and not mesh_cam[3]
    default_base_layer = vis_cfg.get(
        "base_layer", "natural_earth_1" if is_regional else None
    )

    defaults = {
        "dLongitude_focus_in": default_lon,
        "dLatitude_focus_in": default_lat,
        "dImage_scale_in": 1.0,
        "dZoom_factor": default_zoom,
        "window_size_in": (800, 600),
        "iFlag_show_coastlines": True,
        "iFlag_show_graticule": True,
        "sBase_layer": default_base_layer,
        "sCoastline_color": "black",
        "dCoastline_width": 1.0,
        "iFlag_wireframe_only": True,
        "dEdge_width": None,
        "sEdge_color": "black",
        "iFlag_verbose_in": False,
    }

    # Merge defaults with provided kwargs
    merged_params = {**defaults, **kwargs}

    # Extract parameters
    dLongitude_focus_in = merged_params["dLongitude_focus_in"]
    if dLongitude_focus_in is None:
        dLongitude_focus_in = default_lon
    dLatitude_focus_in = merged_params["dLatitude_focus_in"]
    if dLatitude_focus_in is None:
        dLatitude_focus_in = default_lat
    dImage_scale_in = merged_params["dImage_scale_in"]
    dZoom_factor = merged_params["dZoom_factor"]
    if dZoom_factor is None:
        dZoom_factor = default_zoom
    window_size_in = merged_params["window_size_in"]
    iFlag_show_coastlines = merged_params["iFlag_show_coastlines"]
    iFlag_show_graticule = merged_params["iFlag_show_graticule"]
    sBase_layer = merged_params["sBase_layer"]
    sCoastline_color = merged_params["sCoastline_color"]
    dCoastline_width = merged_params["dCoastline_width"]
    iFlag_wireframe_only = merged_params["iFlag_wireframe_only"]
    dEdge_width = merged_params["dEdge_width"]
    sEdge_color = merged_params["sEdge_color"]
    iFlag_verbose_in = merged_params["iFlag_verbose_in"]

    # Validate inputs using new utility functions
    if not _validate_mesh_data(self):
        return False

    # Create configuration object
    config_static = VisualizationConfig(
        longitude_focus=dLongitude_focus_in,
        latitude_focus=dLatitude_focus_in,
        image_scale=dImage_scale_in,
        window_size=window_size_in,
        zoom_factor=dZoom_factor,
        show_coastlines=iFlag_show_coastlines,
        show_graticule=iFlag_show_graticule,
        base_layer=sBase_layer,
        coastline_color=sCoastline_color,
        coastline_width=dCoastline_width,
        verbose=iFlag_verbose_in,
    )

    try:
        # Import and setup GeoVista
        import geovista as gv

        if config_static.verbose:
            logger.info("Creating mesh visualization...")
            logger.info(f"  - Vertices: {len(self.aVertex_longititude)}")
            logger.info(f"  - Connectivity shape: {self.aConnectivity.shape}")
            logger.info(
                f"  - Focus: ({config_static.longitude_focus:.2f}°, {config_static.latitude_focus:.2f}°)"
            )
            logger.info(f"  - Zoom factor: {config_static.zoom_factor}")

        # Validate connectivity array structure
        if self.aConnectivity.ndim != 2:
            logger.error(
                f"Connectivity array must be 2D, got {self.aConnectivity.ndim}D"
            )
            return False

        # Create masked connectivity array (mask invalid indices)
        connectivity_masked = np.ma.masked_where(
            self.aConnectivity == -1, self.aConnectivity
        )

        # Validate connectivity indices
        valid_connectivity = self.aConnectivity[self.aConnectivity >= 0]
        if len(valid_connectivity) > 0:
            max_vertex_idx = len(self.aVertex_longititude) - 1
            if np.max(valid_connectivity) > max_vertex_idx:
                logger.error(
                    f"Connectivity contains invalid vertex index: "
                    f"max={np.max(valid_connectivity)}, vertices={len(self.aVertex_longititude)}"
                )
                return False

        # Transform to GeoVista unstructured mesh
        pMesh_source = gv.Transform.from_unstructured(
            self.aVertex_longititude,
            self.aVertex_latitude,
            connectivity=connectivity_masked,
            crs=CRS,
        )

        # Validate cell data array length matches mesh cells
        if len(self.aCellID) != pMesh_source.n_cells:
            logger.error(
                f"Cell ID array length ({len(self.aCellID)}) does not match "
                f"mesh cells ({pMesh_source.n_cells})"
            )
            return False

        # Prepare mesh metadata
        sScalar = "Cell ID"
        pMesh_source.cell_data[sScalar] = self.aCellID

        if config_static.verbose:
            logger.info(
                f"Created GeoVista mesh with {pMesh_source.n_cells} cells and {pMesh_source.n_points} points"
            )

        # Get valid cell indices (non-NaN values)
        aValid_data_mask = np.isfinite(self.aCellID)
        iFlag_valid = int(np.count_nonzero(aValid_data_mask))

        if iFlag_valid == 0:
            logger.warning("No valid cells to plot for source mesh")
            return False

        aValid_cell_indices = np.where(aValid_data_mask)[0]
        if dEdge_width is None:
            n_cells = len(aValid_cell_indices)
            if n_cells <= 500:
                dEdge_width = 2.0
            elif n_cells <= 3000:
                dEdge_width = 1.5
            elif n_cells <= 10000:
                dEdge_width = 1.0
            elif n_cells <= 50000:
                dEdge_width = 0.5
            else:
                dEdge_width = 0.25
        if iFlag_wireframe_only:
            style = "wireframe"
            if config_static.verbose:
                logger.info("Using wireframe-only visualization mode")
        else:
            style = "surface"
            if config_static.verbose:
                logger.info("Using surface visualization mode")
        _safe_map_single_frame(
            pMesh_source,
            aValid_cell_indices,
            config_static,
            style=style,
            sScalar=None,
            color=sEdge_color,
            show_edges=True,
            edge_color=sEdge_color,
            line_width=dEdge_width,
            sFilename_out=sFilename_out,
        )

        # Output or display
        return True

    except ImportError as e:
        logger.error(
            "GeoVista library not available. Install with: pip install geovista"
        )
        logger.error(f"Import error: {e}")
        return False

    except Exception as e:
        logger.error(f"Unexpected error during mesh visualization: {e}")
        logger.error(f"Error type: {type(e).__name__}")
        logger.error(f"Traceback: {traceback.format_exc()}")
        return False


def visualize_target_mesh(
    self,
    sVariable_in: Optional[str] = None,
    sUnit_in: Optional[str] = None,
    sFilename_out: Optional[str] = None,
    **kwargs,
) -> bool:
    """
    Visualize the target mesh with computed zonal statistics using GeoVista 3D rendering.

    Creates an interactive or saved 3D visualization of the mesh with cells colored
    by computed statistics (mean, min, max, std) from raster processing. Can also
    create rotating animations by generating multiple frames.

    Args:
        sVariable_in (str): Variable field name to visualize.
            Common values: 'mean', 'min', 'max', 'std', 'area'
        sUnit_in (str, optional): Unit label for the colorbar (e.g., 'mm', 'kg/m²').
            Default is empty string.
        sFilename_out (str, optional): Output screenshot file path.
            If None, displays interactive viewer. Supports: .png, .jpg, .svg

    Keyword Arguments (all optional with sensible defaults):
        dLongitude_focus_in: Camera focal point longitude in degrees (-180 to 180).
            Default is 0.0. For animations, this is the starting longitude.
        dLatitude_focus_in: Camera focal point latitude in degrees (-90 to 90).
            Default is 0.0.
        dImage_scale_in: Image scaling factor. Default is 1.0.
        dZoom_factor: Camera zoom level. Higher values zoom in. Default is 0.7.
        window_size_in: Window size as (width, height). Default is (800, 600).
        iFlag_show_coastlines: Show coastline overlay. Default is True.
        iFlag_show_graticule: Show coordinate grid with labels. Default is True.
        sColormap: Matplotlib colormap name. Default is 'viridis'.
        sCoastline_color: Color for coastlines. Default is 'black'.
        dCoastline_width: Line width for coastlines. Default is 1.0.
        iFlag_create_animation: Create rotating animation. Default is False.
        iAnimation_frames: Number of frames for 360° rotation. Default is 36.
        dAnimation_speed: Animation speed in degrees per frame. Default is 1.0.
        sAnimation_format: Animation output format. Default is 'mp4'.
        iFlag_verbose_in: If True, print detailed progress messages. Default is False.

    Returns:
        bool: True if visualization successful, False otherwise

    Raises:
        ImportError: If geovista package is not installed
        ValueError: If target mesh file or required data is not available

    Note:
        - Requires 'geovista' package: pip install geovista
        - Target mesh file must exist (created by run_remap method)
        - Specified variable must exist as a field in the target mesh
        - Interactive mode requires display environment
        - Animation mode requires 'imageio' package for video creation: pip install imageio[ffmpeg]
    """
    # Set defaults for all optional parameters
    _ensure_display_environment()

    # 1. Determine default camera focus & zoom (config -> local raster/mesh extent -> global defaults)
    vis_cfg = (
        getattr(self, "aConfig", {}).get("_visualization", {})
        if hasattr(self, "aConfig")
        else {}
    )
    is_anim = kwargs.get("iFlag_create_animation", False)
    default_lon, default_lat, default_zoom = _determine_default_camera(
        self, vis_cfg, source="mesh", is_animation=bool(is_anim)
    )

    # 2. Check if output filename or colormap was specified in workflow config
    if sFilename_out is None:
        out_ws = (
            getattr(self, "aConfig", {})
            .get("_outputs", {})
            .get("output_workspace", ".")
        )
        if is_anim and vis_cfg.get("animation"):
            img_name = vis_cfg["animation"]
            sFilename_out = (
                img_name if os.path.isabs(img_name) else os.path.join(out_ws, img_name)
            )
        elif not is_anim and vis_cfg.get("target_mesh_image"):
            img_name = vis_cfg["target_mesh_image"]
            sFilename_out = (
                img_name if os.path.isabs(img_name) else os.path.join(out_ws, img_name)
            )

    if sFilename_out:
        os.makedirs(os.path.dirname(os.path.abspath(sFilename_out)), exist_ok=True)

    default_colormap = vis_cfg.get("colormap", "viridis")
    default_format = "mp4"
    if sFilename_out and sFilename_out.lower().endswith(".gif"):
        default_format = "gif"
    elif vis_cfg.get("animation") and str(vis_cfg["animation"]).lower().endswith(
        ".gif"
    ):
        default_format = "gif"

    mesh_cam = _compute_mesh_camera(self)
    is_regional = mesh_cam is not None and not mesh_cam[3]
    default_base_layer = vis_cfg.get(
        "base_layer", "natural_earth_1" if is_regional else None
    )

    defaults = {
        "dLongitude_focus_in": default_lon,
        "dLatitude_focus_in": default_lat,
        "dImage_scale_in": 1.0,
        "dZoom_factor": default_zoom,
        "window_size_in": (800, 600),
        "iFlag_show_coastlines": True,
        "iFlag_show_graticule": True,
        "sBase_layer": default_base_layer,
        "sColormap": default_colormap,
        "sCoastline_color": "black",
        "dCoastline_width": 1.0,
        "iFlag_create_animation": False,
        "iAnimation_frames": 360 if is_anim else 36,
        "dAnimation_speed": 1.0,
        "sAnimation_format": default_format,
        "iFlag_verbose_in": False,
        "show_edges": False,
        "edge_color": "black",
        "aDict_discrete_labels_in": None,
        "aDict_value_color_in": None,
    }

    # Merge defaults with provided kwargs
    merged_params = {**defaults, **kwargs}

    # Extract parameters
    dLongitude_focus_in = merged_params["dLongitude_focus_in"]
    if dLongitude_focus_in is None:
        dLongitude_focus_in = default_lon
    dLatitude_focus_in = merged_params["dLatitude_focus_in"]
    if dLatitude_focus_in is None:
        dLatitude_focus_in = default_lat
    dImage_scale_in = merged_params["dImage_scale_in"]
    dZoom_factor = merged_params["dZoom_factor"]
    if dZoom_factor is None:
        dZoom_factor = default_zoom
    window_size_in = merged_params["window_size_in"]
    iFlag_show_coastlines = merged_params["iFlag_show_coastlines"]
    iFlag_show_graticule = merged_params["iFlag_show_graticule"]
    sBase_layer = merged_params["sBase_layer"]
    sColormap = merged_params["sColormap"] or default_colormap
    sCoastline_color = merged_params["sCoastline_color"]
    dCoastline_width = merged_params["dCoastline_width"]
    iFlag_create_animation = merged_params["iFlag_create_animation"]
    iAnimation_frames = merged_params["iAnimation_frames"]
    dAnimation_speed = merged_params["dAnimation_speed"]
    sAnimation_format = merged_params["sAnimation_format"] or default_format
    iFlag_verbose_in = merged_params["iFlag_verbose_in"]

    show_edges = merged_params["show_edges"]
    edge_color = merged_params["edge_color"]
    aDict_discrete_labels_in = merged_params["aDict_discrete_labels_in"]
    aDict_value_color_in = merged_params["aDict_value_color_in"]

    # Validate inputs
    if not self.sFilename_target_mesh:
        logger.error("No target mesh filename configured")
        return False

    if not os.path.exists(self.sFilename_target_mesh):
        logger.error(f"Target mesh file does not exist: {self.sFilename_target_mesh}")
        return False

    if not _validate_mesh_data(self):
        return False

    # Set default variable if not provided
    sVariable = sVariable_in if sVariable_in else "mean"
    if not isinstance(sVariable, str):
        logger.error(f"Variable name must be a string, got {type(sVariable).__name__}")
        return False

    # Define a base window size and font size
    base_window_size = 1200
    base_font_size = 8
    base_line_width = 0.1

    # Calculate scaling factor
    scaling_factor = max(window_size_in) / base_window_size

    # Adjust font size
    scaled_font_size = int(base_font_size * scaling_factor)
    scaled_line_width = base_line_width * scaling_factor

    # Create configuration objects
    config_static = VisualizationConfig(
        longitude_focus=dLongitude_focus_in,
        latitude_focus=dLatitude_focus_in,
        image_scale=dImage_scale_in,
        window_size=window_size_in,
        zoom_factor=dZoom_factor,
        show_coastlines=iFlag_show_coastlines,
        show_graticule=iFlag_show_graticule,
        base_layer=sBase_layer,
        colormap=sColormap,
        coastline_color=sCoastline_color,
        coastline_width=dCoastline_width,
        verbose=iFlag_verbose_in,
    )

    config_anima = (
        AnimationConfig(
            frames=iAnimation_frames,
            speed=dAnimation_speed,
            format=sAnimation_format,
            longitude_start=dLongitude_focus_in,
            latitude_start=dLatitude_focus_in,
        )
        if iFlag_create_animation
        else None
    )

    try:
        import geovista as gv

        if config_static.verbose:
            logger.info(f"Loading target mesh data from: {self.sFilename_target_mesh}")

        # Extract data from target mesh (aligned by cell ID when available to
        # handle formats like FlatGeobuf that reorder features spatially)
        pData_result = _extract_target_mesh_data(
            self.sFilename_target_mesh,
            sVariable,
            config_static.verbose,
            sField_unique_id=getattr(self, "sField_unique_id", None),
            aCellID=getattr(self, "aCellID", None),
        )
        if pData_result is None:
            return False

        aData, nFeature = pData_result

        # Validate data
        aValid_data_mask = np.isfinite(aData)
        iValid_data_count = np.sum(aValid_data_mask)

        if iValid_data_count == 0:
            logger.error(f'All values for variable "{sVariable}" are invalid (NaN/Inf)')
            return False

        if iValid_data_count < len(aData):
            logger.warning(
                f"{len(aData) - iValid_data_count} of {len(aData)} values are invalid"
            )

        # Log data statistics
        if config_static.verbose:
            aValid_values = aData[aValid_data_mask]
            logger.info(f'Data statistics for "{sVariable}":')
            logger.info(f"  - Valid values: {iValid_data_count}/{len(aData)}")
            logger.info(f"  - Min: {np.min(aValid_values):.4f}")
            logger.info(f"  - Max: {np.max(aValid_values):.4f}")
            logger.info(f"  - Mean: {np.mean(aValid_values):.4f}")
            logger.info(f"  - Std: {np.std(aValid_values):.4f}")

        # Create and validate mesh
        pMesh_result = _create_target_mesh(
            self, aData, sVariable, config_static.verbose
        )
        if pMesh_result is None:
            return False

        pMesh, sScalar, aValid_cell_indices = pMesh_result
        sUnit = sUnit_in if sUnit_in is not None else ""

        # Reset the zoom factor to 1.0 so it won't zoom in too much during the animation

        # Handle animation vs single frame visualization
        if config_anima is not None:
            animate_rotating_frames(
                pMesh,
                aValid_cell_indices,
                config_static,
                config_anima,
                sScalar=sScalar,
                sUnit=sUnit,
                sFilename_out=sFilename_out,
            )
        else:
            if self.iFlag_discrete == 1:
                scalar_config = ScalarBarConfig(
                    title=sScalar,
                    title_font_size=scaled_font_size,
                    label_font_size=scaled_font_size,
                    position_x=0.88,
                    position_y=0.25,
                    width=0.035,
                    height=0.5,
                    orientation="vertical",
                    discrete_labels=aDict_discrete_labels_in,
                    value_colors=aDict_value_color_in,
                )
            else:
                scalar_config = ScalarBarConfig(
                    title=sScalar,
                    title_font_size=scaled_font_size,
                    label_font_size=scaled_font_size,
                    position_x=0.88,
                    position_y=0.25,
                    width=0.035,
                    height=0.5,
                    orientation="vertical",
                    n_labels=5,
                )
            _safe_map_single_frame(
                pMesh,
                aValid_cell_indices,
                config_static,
                sScalar=sScalar,
                scalar_config=scalar_config,
                sUnit=sUnit,
                show_edges=show_edges,
                sFilename_out=sFilename_out,
            )

        return True

    except ImportError as e:
        logger.error(
            "GeoVista library not available. Install with: pip install geovista"
        )
        logger.error(f"Import error: {e}")
        return False

    except Exception as e:
        logger.error(f"Unexpected error during target mesh visualization: {e}")
        logger.error(f"Error type: {type(e).__name__}")
        logger.error(f"Traceback: {traceback.format_exc()}")
        return False


def _validate_mesh_data(pUraster_instance) -> bool:
    """
    Validate that mesh data is available and properly formatted.

    Args:
        pUraster_instance: The uraster instance to validate

    Returns:
        bool: True if mesh data is valid, False otherwise
    """
    if (
        pUraster_instance.aVertex_longititude is None
        or pUraster_instance.aVertex_latitude is None
    ):
        logger.error("Mesh vertices not available. Build mesh topology first.")
        return False

    if pUraster_instance.aConnectivity is None:
        logger.error("Mesh connectivity not available. Build mesh topology first.")
        return False

    if (
        len(pUraster_instance.aVertex_longititude) == 0
        or len(pUraster_instance.aVertex_latitude) == 0
    ):
        logger.error("Mesh vertices are empty.")
        return False

    if pUraster_instance.aConnectivity.size == 0:
        logger.error("Mesh connectivity is empty.")
        return False

    return True


def _extract_target_mesh_data(
    sFilename: str,
    sVariable: str,
    iFlag_verbose_in: bool = False,
    sField_unique_id: Optional[str] = None,
    aCellID: Optional[np.ndarray] = None,
) -> Optional[Tuple[np.ndarray, int]]:
    """
    Extract variable data from target mesh file.

    Args:
        sFilename: Path to target mesh file
        sVariable: Variable name to extract
        iFlag_verbose_in: Enable verbose logging
        sField_unique_id: Optional unique cell ID field name for aligning data with aCellID
        aCellID: Optional array of cell IDs matching mesh connectivity order

    Returns:
        Tuple of (data_array, feature_count) or None if failed
    """
    try:
        # Open target mesh file
        pDataset = ogr.Open(sFilename, 0)  # Read-only
        if pDataset is None:
            logger.error(f"Failed to open target mesh file: {sFilename}")
            return None

        # Get first layer
        pLayer = pDataset.GetLayer(0)
        if pLayer is None:
            logger.error("Failed to get layer from target mesh dataset")
            pDataset = None
            return None

        # Get layer definition
        pLayerDefn = pLayer.GetLayerDefn()
        if pLayerDefn is None:
            logger.error("Failed to get layer definition from target mesh")
            pDataset = None
            return None

        # Get field information
        iFieldCount = pLayerDefn.GetFieldCount()
        nFeatures = pLayer.GetFeatureCount()

        if iFlag_verbose_in:
            logger.info(
                f"Target mesh contains {nFeatures} features with {iFieldCount} fields"
            )

        # Check if variable field exists
        aField_names = [
            pLayerDefn.GetFieldDefn(i).GetName() for i in range(iFieldCount)
        ]
        if sVariable not in aField_names:
            logger.error(f'Variable "{sVariable}" not found in target mesh')
            logger.error(f'Available fields: {", ".join(aField_names)}')
            pDataset = None
            return None

        if iFlag_verbose_in:
            logger.info(f"Extracting variable: {sVariable}")

        # Prefer aligning by unique cell ID when available. Formats such as
        # FlatGeobuf (.fgb) spatially sort features on write (Hilbert R-tree),
        # so sequential reading does not match source mesh connectivity order.
        id_field_match = None
        if sField_unique_id is not None and aCellID is not None and len(aCellID) > 0:
            for fname in aField_names:
                if fname.lower() == sField_unique_id.lower():
                    id_field_match = fname
                    break

        if id_field_match is not None and aCellID is not None:
            is_int_ids = np.issubdtype(np.asarray(aCellID).dtype, np.integer)
            cellid_to_value: Dict[Any, float] = {}
            pLayer.ResetReading()
            pFeature = pLayer.GetNextFeature()
            iFeature_count = 0
            while pFeature is not None:
                try:
                    raw_id = pFeature.GetField(id_field_match)
                    dField_value = pFeature.GetField(sVariable)
                    val = float(dField_value) if dField_value is not None else np.nan
                    if raw_id is not None:
                        key = int(raw_id) if is_int_ids else str(raw_id)
                        cellid_to_value[key] = val
                except Exception as e:
                    logger.warning(
                        f"Error reading field {sVariable} from feature {iFeature_count}: {e}"
                    )
                iFeature_count += 1
                pFeature = pLayer.GetNextFeature()

            pDataset = None

            if not cellid_to_value:
                logger.error("No data extracted from target mesh")
                return None

            aData = np.array(
                [
                    cellid_to_value.get(int(cid) if is_int_ids else str(cid), np.nan)
                    for cid in aCellID
                ],
                dtype=np.float64,
            )
            return aData, nFeatures

        # Fallback: extract variable data sequentially from features, handling multipolygons correctly
        aData_list = []
        pLayer.ResetReading()
        pFeature = pLayer.GetNextFeature()
        iFeature_count = 0

        iCount_multipolygons = 0

        while pFeature is not None:
            pGeometry = pFeature.GetGeometryRef()
            if pGeometry is not None:
                sGeometry_type = pGeometry.GetGeometryName()
                if sGeometry_type == "POLYGON":
                    # Single polygon - add one data value
                    try:
                        dField_value = pFeature.GetField(sVariable)
                        aData_list.append(
                            dField_value if dField_value is not None else np.nan
                        )
                    except Exception as e:
                        logger.warning(
                            f"Error reading field {sVariable} from feature {iFeature_count}: {e}"
                        )
                        aData_list.append(np.nan)

                elif sGeometry_type == "MULTIPOLYGON":
                    iCount_multipolygons += 1
                    # Multipolygon - add the same data value for each polygon part
                    try:
                        dField_value = pFeature.GetField(sVariable)
                        dData_value = (
                            dField_value if dField_value is not None else np.nan
                        )

                        # Add the same data value for each polygon part in the multipolygon
                        nGeometryParts = pGeometry.GetGeometryCount()
                        iValid_parts = 0

                        for iPart in range(nGeometryParts):
                            pPolygon_part = pGeometry.GetGeometryRef(iPart)
                            if pPolygon_part is not None:
                                try:
                                    aCoord_part = utility.get_geometry_coordinates(
                                        pPolygon_part
                                    )
                                    if (
                                        aCoord_part is not None
                                        and len(aCoord_part) >= 3
                                    ):
                                        aData_list.append(dData_value)
                                        iValid_parts += 1
                                    else:
                                        logger.warning(
                                            f"Skipping empty polygon part {iPart} in multipolygon feature {iFeature_count}"
                                        )
                                except Exception:
                                    logger.warning(
                                        f"Skipping degenerate polygon part {iPart} in multipolygon feature {iFeature_count}"
                                    )

                        if iValid_parts == 0:
                            logger.warning(
                                f"No valid parts found in multipolygon feature {iFeature_count}"
                            )
                            # aData_list.append(np.nan)

                    except Exception as e:
                        logger.warning(
                            f"Error reading field {sVariable} from multipolygon feature {iFeature_count}: {e}"
                        )
                        aData_list.append(np.nan)
                else:
                    logger.warning(
                        f"Feature {iFeature_count} has unsupported geometry type: {sGeometry_type}"
                    )
                    aData_list.append(np.nan)
            else:
                logger.warning(f"Feature {iFeature_count} has no geometry")
                aData_list.append(np.nan)

            iFeature_count += 1
            pFeature = pLayer.GetNextFeature()

        # Close dataset
        pDataset = None

        if not aData_list:
            logger.error("No data extracted from target mesh")
            return None

        # Convert to numpy array
        aData = np.array(aData_list, dtype=np.float64)

        return aData, nFeatures

    except Exception as e:
        logger.error(f"Error extracting target mesh data: {e}")
        logger.error(f"Traceback: {traceback.format_exc()}")
        return None


def _create_target_mesh(
    pUraster_instance, aData: np.ndarray, sVariable: str, iFlag_verbose_in: bool = False
) -> Optional[Tuple[Any, str, np.ndarray]]:
    """
    Create GeoVista mesh from uraster instance and attach data.

    Args:
        pUraster_instance: The uraster instance
        aData: Data array to attach to mesh
        sVariable: Variable name for the data
        iFlag_verbose_in: Enable verbose logging

    Returns:
        Tuple of (mesh, scalars_name, valid_cell_indices) or None if failed
    """
    try:
        import geovista as gv

        # Create masked connectivity array
        aConnectivity_masked = np.ma.masked_where(
            pUraster_instance.aConnectivity == -1, pUraster_instance.aConnectivity
        )

        # Validate connectivity indices
        aValid_connectivity = pUraster_instance.aConnectivity[
            pUraster_instance.aConnectivity >= 0
        ]
        if len(aValid_connectivity) > 0:
            iMax_vertex_idx = len(pUraster_instance.aVertex_longititude) - 1
            if np.max(aValid_connectivity) > iMax_vertex_idx:
                logger.error(
                    f"Connectivity contains invalid vertex index: "
                    f"max={np.max(aValid_connectivity)}, vertices={len(pUraster_instance.aVertex_longititude)}"
                )
                return None

        # Transform to GeoVista unstructured mesh
        if iFlag_verbose_in:
            logger.info("Creating GeoVista mesh...")

        pMesh = gv.Transform.from_unstructured(
            pUraster_instance.aVertex_longititude,
            pUraster_instance.aVertex_latitude,
            connectivity=aConnectivity_masked,
            crs=CRS,
        )

        if iFlag_verbose_in:
            logger.info(
                f"Created mesh with {pMesh.n_cells} cells and {pMesh.n_points} points"
            )

        # Attach data to mesh
        sScalar = sVariable

        # Validate data array length matches mesh cells
        if len(aData) != pMesh.n_cells:
            logger.error(
                f"Data array length ({len(aData)}) does not match mesh cells ({pMesh.n_cells})"
            )
            logger.error(
                f"This indicates a mismatch between mesh topology and extracted data"
            )
            return None

        pMesh.cell_data[sScalar] = aData

        # Get valid cell indices (non-NaN values)
        aValid_data_mask = np.isfinite(aData)
        iN_valid = int(np.count_nonzero(aValid_data_mask))

        if iN_valid == 0:
            logger.warning(f'No valid cells to plot for variable "{sScalar}"')
            return None

        aValid_cell_indices = np.where(aValid_data_mask)[0]

        if iFlag_verbose_in:
            logger.info(f'Attached data "{sScalar}" to mesh cells')
            logger.info(f"Valid cells for visualization: {iN_valid}/{len(aData)}")

        return pMesh, sVariable, aValid_cell_indices

    except Exception as e:
        logger.error(f"Error creating target mesh: {e}")
        logger.error(f"Traceback: {traceback.format_exc()}")
        return None
