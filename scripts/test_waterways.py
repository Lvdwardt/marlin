"""Corridor checks. Run: uv run --with pytest --with shapely --with numpy --with mapbox-vector-tile pytest scripts"""
import importlib.util, json, os, sys

import shapely

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import osm_water  # noqa: E402

ROOT = os.path.dirname(HERE)


def build_waterways():
    spec = importlib.util.spec_from_file_location("build_waterways", os.path.join(HERE, "build-waterways.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_land_runs_measures_the_dry_stretch():
    water = shapely.box(0.0, -1.0, 0.1, 1.0).union(shapely.box(0.2, -1.0, 1.0, 1.0))
    runs = osm_water.land_runs([[0.0, 0.0], [0.3, 0.0]], water, step_km=0.01)
    assert len(runs) == 1
    start, length = runs[0]
    assert abs(start - 11.1) < 0.2
    assert abs(length - 11.1) < 0.2


def test_land_runs_ignores_the_quay_at_the_port_end():
    water = shapely.box(0.005, -1.0, 1.0, 1.0)
    assert osm_water.land_runs([[0.0, 0.0], [0.1, 0.0]], water, skip_start_km=0.6) == []


def test_every_corridor_stays_on_water():
    bw = build_waterways()
    feats = json.load(open(os.path.join(ROOT, "data/waterways.geojson")))["features"]
    tiles = osm_water.WaterTiles(os.path.join(ROOT, "data/.cache/water-tiles"))
    bad = bw.check(feats, tiles, 0.3)
    assert not bad, "corridors cross land:\n" + "\n".join(bad)
