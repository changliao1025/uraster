import numpy as np
import pytest

from uraster import utility
from uraster.operation import extract


def _area_min(path):
    return utility.rebuild_mesh_topology(
        path, iFlag_verbose_in=False, sField_unique_id="cellid"
    )["area_min"]


def test_discrete_dominant_and_fractions(
    make_raster, make_grid_mesh, read_vector, tmp_path
):
    # 3 pixels class 1, 1 pixel class 2 -> mode 1, count 4, 75% / 25%
    values = np.array([[1, 1], [1, 2]], dtype=float)
    raster = make_raster(tmp_path / "d.tif", values=values, bbox=(0, 0, 1, 1))
    mesh = make_grid_mesh(tmp_path / "m.geojson", bbox=(0, 0, 1, 1), nrows=1, ncols=1)
    out = str(tmp_path / "out.geojson")
    extract.run_remap(
        out,
        mesh,
        [raster],
        _area_min(mesh),
        iFlag_remap_method_in=1,
        iFlag_discrete_in=True,
        iFlag_stat_in=False,
    )
    rows = read_vector(out)
    assert rows[1]["mode"] == 1
    assert rows[1]["count"] == 4
    assert rows[1]["percentage_1"] == pytest.approx(75.0, abs=1e-6)
    assert rows[1]["percentage_2"] == pytest.approx(25.0, abs=1e-6)


def test_discrete_fractions_preserved_when_resampled(
    make_raster, make_grid_mesh, read_vector, tmp_path
):
    """
    When upfront resampling triggers (e.g., threshold=3.0 on a 1 deg cell over 0.5 deg pixels),
    the integer subdivision factor k=ceil(pixel_size/target_size)=2 must split each source
    pixel into exact 2x2 sub-pixels so discrete class fractions remain exact (75% / 25%).
    """
    values = np.array([[1, 1], [1, 2]], dtype=float)
    raster = make_raster(tmp_path / "d_resamp.tif", values=values, bbox=(0, 0, 1, 1))
    mesh = make_grid_mesh(
        tmp_path / "m_resamp.geojson", bbox=(0, 0, 1, 1), nrows=1, ncols=1
    )
    out = str(tmp_path / "out_resamp.geojson")
    extract.run_remap(
        out,
        mesh,
        [raster],
        _area_min(mesh),
        iFlag_remap_method_in=1,
        iFlag_discrete_in=True,
        iFlag_stat_in=False,
        dResolution_ratio_threshold=3.0,
    )
    rows = read_vector(out)
    assert rows[1]["mode"] == 1
    assert rows[1]["count"] == 16
    assert rows[1]["percentage_1"] == pytest.approx(75.0, abs=1e-6)
    assert rows[1]["percentage_2"] == pytest.approx(25.0, abs=1e-6)
