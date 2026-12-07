#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.10"
# dependencies = ["shapely>=2", "numpy", "scipy", "scikit-image", "pillow", "mapbox-vector-tile"]
# ///
"""Redraw corridors so they follow real water instead of straight chords.

Each corridor in waterways-manual.geojson and waterways-channels.geojson is
re-traced from its port pin (looked up in the ports fixture) to its existing
seaward end, through the OSM water polygons, holding mid-channel. A feature
may carry a `via` list of [lon, lat] points to force the channel ships use
where the shortest water path would pick another (the south channel past Île
d'Orléans, say); the trace passes each in order, moved to mid-channel
within 1 km.

Usage:
    uv run scripts/trace-corridor.py --all
    uv run scripts/trace-corridor.py "Flåm channel" "Skjolden channel"
    uv run scripts/trace-corridor.py --add NAME PORT END_LON,END_LAT [--via LON,LAT ...]
"""
import argparse, json, os, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from osm_water import WaterTiles, hav, line_km, retrace  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FILES = [os.path.join(ROOT, "data", f) for f in ("waterways-manual.geojson", "waterways-channels.geojson")]
CACHE = os.path.join(ROOT, "data", ".cache", "water-tiles")


def load(path):
    return json.load(open(path))


def save(path, fc):
    fc["features"] = [
        {**f, "geometry": {"type": "LineString", "coordinates": f["geometry"]["coordinates"]}}
        for f in fc["features"]
    ]
    with open(path, "w") as fh:
        json.dump(fc, fh, ensure_ascii=False, indent=1)
        fh.write("\n")


def pin_for(ports, name, near):
    cands = [p for p in ports if p["name"] == name]
    if not cands:
        return None
    best = min(cands, key=lambda p: hav([p["lon"], p["lat"]], near))
    return [best["lon"], best["lat"]]


def point(s):
    lon, lat = (float(v) for v in s.split(","))
    return [lon, lat]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("names", nargs="*")
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--add", nargs=3, metavar=("NAME", "PORT", "END"))
    ap.add_argument("--via", action="append", type=point, default=[])
    ap.add_argument("--ports", default=os.path.join(ROOT, "rust/tests/fixtures/ports.json"))
    ap.add_argument("--radius-km", type=float, default=12.0)
    args = ap.parse_args()

    ports = load(args.ports)
    tiles = WaterTiles(CACHE)
    colls = {p: load(p) for p in FILES}

    if args.add:
        name, port, end = args.add
        pin = pin_for(ports, port, point(end))
        if pin is None:
            raise SystemExit(f"{port}: not in the ports fixture")
        feat = {"type": "Feature",
                "properties": {"port": port, "name": name, "halfWidthKm": 1.0},
                "geometry": {"type": "LineString", "coordinates": [pin, point(end)]}}
        if args.via:
            feat["properties"]["via"] = args.via
        manual = colls[FILES[0]]
        manual["features"] = [f for f in manual["features"] if f["properties"]["name"] != name] + [feat]
        args.names = [name]

    every = [(path, f) for path, fc in colls.items() for f in fc["features"]]
    chosen = [(p, f) for p, f in every if args.all or f["properties"]["name"] in args.names]
    missing = set(args.names) - {f["properties"]["name"] for _, f in chosen}
    if missing:
        raise SystemExit(f"no such corridor: {', '.join(sorted(missing))}")

    def parent_of(f):
        end = f["geometry"]["coordinates"][-1]
        for _, o in every:
            if o is f:
                continue
            if any(abs(c[0] - end[0]) < 1e-4 and abs(c[1] - end[1]) < 1e-4 for c in o["geometry"]["coordinates"]):
                return o
        return None

    parents = {id(f): parent_of(f) for _, f in chosen}
    chosen.sort(key=lambda pf: parents[id(pf[1])] is not None)

    for path, f in chosen:
        pr = f["properties"]
        old = f["geometry"]["coordinates"]
        start = pin_for(ports, pr.get("port"), old[0]) or old[0]
        end = old[-1]
        parent = parents[id(f)]
        if parent is not None:
            pc = parent["geometry"]["coordinates"]
            end = min(pc, key=lambda c: hav(c, end))
        waypoints = [start] + pr.get("via", []) + [end]
        coords, hw, runs = retrace(tiles, waypoints, guide=old, radius_km=args.radius_km)
        f["geometry"]["coordinates"] = coords
        pr["halfWidthKm"] = hw
        dry = sum(l for _, l in runs)
        flag = "  LAND " + ", ".join(f"{l}km@{s}km" for s, l in runs) if dry > 0.3 else ""
        print(f"{pr['name'][:44]:44} {len(old):4}->{len(coords):4} pts  {line_km(old):6.0f}->{line_km(coords):6.0f} km  hw={hw}{flag}",
              file=sys.stderr)

    for p, fc in colls.items():
        save(p, fc)


if __name__ == "__main__":
    main()
