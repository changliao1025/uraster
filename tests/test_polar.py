"""
Unit tests for polar projection handling and on-the-fly projection switching.
"""

import numpy as np
import pytest
from osgeo import ogr, osr

from uraster import utility
from uraster.classes.sraster import SRaster
from uraster.classes.uraster import URaster
from uraster.operation import extract


def test_is_polar_spatial_reference():
    """Test detection of polar spatial references."""
    # North Polar: EPSG:3995 (Arctic Polar Stereographic)
    srs_3995 = osr.SpatialReference()
    srs_3995.ImportFromEPSG(3995)
    is_polar, hemi = utility.is_polar_spatial_reference(srs_3995)
    assert is_polar is True
    assert hemi == "north"

    # North Polar: EPSG:3413 (NSIDC Sea Ice Polar Stereographic North)
    srs_3413 = osr.SpatialReference()
    srs_3413.ImportFromEPSG(3413)
    is_polar, hemi = utility.is_polar_spatial_reference(srs_3413)
    assert is_polar is True
    assert hemi == "north"

    # South Polar: EPSG:3031 (Antarctic Polar Stereographic)
    srs_3031 = osr.SpatialReference()
    srs_3031.ImportFromEPSG(3031)
    is_polar, hemi = utility.is_polar_spatial_reference(srs_3031)
    assert is_polar is True
    assert hemi == "south"

    # Non-polar: WGS84 (EPSG:4326)
    srs_4326 = osr.SpatialReference()
    srs_4326.ImportFromEPSG(4326)
    is_polar, hemi = utility.is_polar_spatial_reference(srs_4326)
    assert is_polar is False
    assert hemi is None

    # Non-polar: UTM Zone 12N (EPSG:32612)
    srs_utm = osr.SpatialReference()
    srs_utm.ImportFromEPSG(32612)
    is_polar, hemi = utility.is_polar_spatial_reference(srs_utm)
    assert is_polar is False
    assert hemi is None


def test_is_polar_cell():
    """Test classification of mesh cells into polar and non-polar."""
    # North polar cell (lat 70..80)
    poly_north = ogr.CreateGeometryFromWkt(
        "POLYGON((-10 70, 10 70, 10 80, -10 80, -10 70))"
    )
    is_polar, hemi = utility.is_polar_cell(poly_north, polar_lat_threshold=60.0)
    assert is_polar is True
    assert hemi == "north"

    # South polar cell (lat -80..-70)
    poly_south = ogr.CreateGeometryFromWkt(
        "POLYGON((-10 -80, 10 -80, 10 -70, -10 -70, -10 -80))"
    )
    is_polar, hemi = utility.is_polar_cell(poly_south, polar_lat_threshold=60.0)
    assert is_polar is True
    assert hemi == "south"

    # Equatorial / temperate cell (lat 20..30)
    poly_mid = ogr.CreateGeometryFromWkt(
        "POLYGON((-10 20, 10 20, 10 30, -10 30, -10 20))"
    )
    is_polar, hemi = utility.is_polar_cell(poly_mid, polar_lat_threshold=60.0)
    assert is_polar is False
    assert hemi is None


def test_polar_cell_on_the_fly_switching(
    make_raster, make_polygon_mesh, read_vector, tmp_path
):
    """Test that a high-latitude cell is clipped with polar projection and yields correct values."""
    # Raster covering the Arctic region (lat 65..85, lon -30..30)
    raster_vals = np.full((10, 10), 42.0)
    raster_file = make_raster(
        tmp_path / "arctic_data.tif",
        values=raster_vals,
        bbox=(-30, 65, 30, 85),
        epsg=4326,
    )

    # Mesh with two cells:
    # Cell 1: Arctic cell (lat 70..80, lon -10..10) -> polar switching triggers
    # Cell 2: Sub-polar cell (lat 66..68, lon -10..10) -> also high-latitude polar
    ring_arctic = [(-10, 70), (10, 70), (10, 80), (-10, 80), (-10, 70)]
    ring_subpolar = [(-10, 66), (10, 66), (10, 68), (-10, 68), (-10, 66)]

    mesh_file = make_polygon_mesh(
        tmp_path / "arctic_mesh.geojson",
        polygons=[ring_arctic, ring_subpolar],
        epsg=4326,
    )
    out_file = str(tmp_path / "arctic_out.geojson")

    extract.run_remap(
        out_file,
        mesh_file,
        [raster_file],
        dArea_min=1e9,
        iFlag_remap_method_in=1,
        iFlag_polar_in=1,
        dLatitude_polar_threshold=60.0,
    )

    rows = read_vector(out_file)
    assert len(rows) == 2
    # Both cells should have captured data with mean == 42.0
    assert rows[1]["mean"] == pytest.approx(42.0, abs=1e-3)
    assert rows[2]["mean"] == pytest.approx(42.0, abs=1e-3)


def test_polar_raster_preserved_in_check_raster_files(make_raster, tmp_path):
    """Test that rasters already in polar projection are not converted to WGS84."""
    polar_vals = np.full((5, 5), 10.0)
    # EPSG:3995 (coordinates in meters)
    polar_raster = make_raster(
        tmp_path / "polar_3995.tif",
        values=polar_vals,
        bbox=(-500000, -500000, 500000, 500000),
        epsg=3995,
    )

    config = {
        "sFilename_source_mesh": None,
        "aFilename_source_raster": [polar_raster],
        "iFlag_polar": 1,
    }
    processor = URaster(config)
    validated = processor.check_raster_files(iFlag_verbose_in=True)

    assert validated is not None
    assert len(validated) == 1
    # File should remain the polar file, NOT converted to _wgs84.tif
    assert validated[0] == polar_raster
    assert not validated[0].endswith("_wgs84.tif")
