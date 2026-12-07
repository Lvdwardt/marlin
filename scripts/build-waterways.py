#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.10"
# dependencies = ["shapely>=2", "numpy", "scipy", "scikit-image", "pillow", "mapbox-vector-tile"]
# ///
"""Build data/waterways.geojson: navigable corridors the land polygons omit.

OSM land polygons are derived from the coastline, and the simplified set the
router uses also closes estuaries and harbours. Ports above that line (Hamburg
on the Elbe, Manaus on the Amazon, Sydney inside its harbour) end up with no
water anywhere near them, so no graph forms and routes never reach the pin.

The output merges three sources, in precedence order: hand-curated corridors
(waterways-manual.geojson), channels found by `marlin find-channels`
(waterways-channels.geojson), and corridors generated here for every other
port the raster cannot see water from.

Usage:
    uv run scripts/build-waterways.py               # re-splice manual + channels, keep generated, check
    uv run scripts/build-waterways.py --regenerate  # also regenerate the port corridors
    uv run scripts/build-waterways.py --check       # only check the current file

Every corridor is checked against real OSM water (see osm_water.py) and the
script exits non-zero if one crosses more than `--max-land-km` of land. A
feature may raise its own limit with a `landOkKm` property, for a lock or dam
the water polygons stop at.

`--regenerate` needs the router's land raster built without any corridors and
the Natural Earth river centerlines. Both are built or downloaded once into
data/.cache/ (the raster by running `marlin generate 1` on a corridor-free copy
of the land data, so build the binary first).
"""
import argparse, json, math, os, struct, subprocess, sys, urllib.request
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import osm_water  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CACHE = os.path.join(ROOT, "data", ".cache")
NE_RIVERS = ("https://raw.githubusercontent.com/nvkelso/natural-earth-vector/"
             "master/geojson/ne_10m_rivers_lake_centerlines.geojson")
GENERATED_KINDS = ("river", "harbour")
RASTER_CELL = 0.02
RASTER_COLS = int(360.0 / RASTER_CELL)
RASTER_ROWS = int(180.0 / RASTER_CELL)


class Land:
    """Land lookup backed by the router's own rasterised land bitmap.

    Reading the cache the Rust side already builds keeps this script honest (it
    sees exactly what the quadtree sees) and turns each test into a bit lookup.
    Exact point-in-polygon over the 180k-vertex Eurasia ring would be correct
    too, and far too slow to run for every port.

    The raster must be built WITHOUT waterways.geojson present, or corridors
    from a previous run would make already-carved ports look reachable.
    """

    MAGIC = 0x5345415F52415354
    VERSION = 4

    def __init__(self, raster_path):
        with open(raster_path, "rb") as f:
            blob = f.read()
        magic, version, wcount, fp = struct.unpack_from("<QIIQ", blob, 0)
        if magic != self.MAGIC:
            raise SystemExit(f"{raster_path}: not a marlin raster")
        if version != self.VERSION:
            raise SystemExit(f"{raster_path}: raster version {version}, expected {self.VERSION}")
        if fp != 0:
            raise SystemExit(
                f"{raster_path}: built with waterways.geojson present (fingerprint {fp:#x}). "
                "Rebuild it in a directory with no corridor file."
            )
        self.bits = blob[24:24 + wcount * 8]

    def is_land(self, lon, lat):
        while lon >= 180.0:
            lon -= 360.0
        while lon < -180.0:
            lon += 360.0
        col = int((lon + 180.0) / RASTER_CELL)
        row = int((lat + 90.0) / RASTER_CELL)
        if not (0 <= col < RASTER_COLS and 0 <= row < RASTER_ROWS):
            return False
        bit = row * RASTER_COLS + col
        return (self.bits[bit // 8] >> (bit % 8)) & 1 == 1


def km(a, b):
    dlat = math.radians(b[1] - a[1])
    dlon = math.radians(b[0] - a[0]) * math.cos(math.radians((a[1] + b[1]) / 2))
    return 6371.0 * math.hypot(dlat, dlon)


def nearest_water(land, lon, lat, max_km):
    """Closest point the polygons call water, or None inside max_km."""
    r = 0.5
    while r <= max_km:
        steps = max(24, min(360, int(r * 8)))
        best = None
        for i in range(steps):
            th = 2 * math.pi * i / steps
            plon = lon + (r * math.cos(th)) / (111.0 * max(0.02, abs(math.cos(math.radians(lat)))))
            plat = lat + (r * math.sin(th)) / 111.0
            if not land.is_land(plon, plat):
                d = km((lon, lat), (plon, plat))
                if best is None or d < best[0]:
                    best = (d, [round(plon, 5), round(plat, 5)])
        if best:
            return best[1]
        r *= 1.4
    return None


def load_rivers(path):
    out = []
    for f in json.load(open(path))["features"]:
        g = f["geometry"]
        lines = [g["coordinates"]] if g["type"] == "LineString" else g["coordinates"]
        for ln in lines:
            if len(ln) >= 2:
                out.append((f["properties"].get("name") or "river", [[c[0], c[1]] for c in ln]))
    return out


class RiverGraph:
    """River vertices as a graph, with fragments stitched back together.

    Natural Earth splits each river into many linestrings and does not digitise
    them in a consistent direction, so neither "follow this line to its end" nor
    "the last vertex is the mouth" works. Searching a joined graph for the
    nearest vertex that is actually in the sea sidesteps both problems.
    """

    JOIN_KM = 3.0
    CELL = 0.05  # degrees per lookup bucket

    def __init__(self, rivers):
        self.pts = []
        self.names = []
        self.adj = defaultdict(set)
        index = {}
        buckets = defaultdict(list)

        def vid(c):
            key = (round(c[0], 4), round(c[1], 4))
            if key not in index:
                index[key] = len(self.pts)
                self.pts.append([key[0], key[1]])
                self.names.append(None)
                buckets[(int(key[0] / self.CELL), int(key[1] / self.CELL))].append(index[key])
            return index[key]

        for name, line in rivers:
            prev = None
            for c in line:
                v = vid(c)
                if self.names[v] is None:
                    self.names[v] = name
                if prev is not None and prev != v:
                    self.adj[prev].add(v)
                    self.adj[v].add(prev)
                prev = v

        # Stitch fragment ends that sit close together but share no vertex.
        self.buckets = buckets
        for v, p in enumerate(self.pts):
            if len(self.adj[v]) > 1:
                continue  # interior vertex, already connected
            for u in self.near(p[0], p[1], self.JOIN_KM):
                if u != v and u not in self.adj[v] and km(p, self.pts[u]) <= self.JOIN_KM:
                    self.adj[v].add(u)
                    self.adj[u].add(v)

    def near(self, lon, lat, radius_km):
        span = int(radius_km / 111.0 / self.CELL) + 1
        gx, gy = int(lon / self.CELL), int(lat / self.CELL)
        out = []
        for i in range(gx - span, gx + span + 1):
            for j in range(gy - span, gy + span + 1):
                out.extend(self.buckets.get((i, j), ()))
        return out

    def nearest(self, lon, lat, max_km):
        best = None
        r = 5.0
        while r <= max_km:
            for v in self.near(lon, lat, r):
                d = km((lon, lat), self.pts[v])
                if d <= max_km and (best is None or d < best[0]):
                    best = (d, v)
            if best:
                return best[1]
            r *= 2
        return None

    def path_to_sea(self, start, land, max_km=4000.0):
        """Shortest walk along the rivers from `start` to open water."""
        import heapq

        dist = {start: 0.0}
        prev = {}
        pq = [(0.0, start)]
        seen_water = set()
        while pq:
            d, v = heapq.heappop(pq)
            if d > dist.get(v, math.inf):
                continue
            if d > max_km:
                break
            if v not in seen_water:
                seen_water.add(v)
                if v != start and not land.is_land(*self.pts[v]):
                    out = [v]
                    while out[-1] in prev:
                        out.append(prev[out[-1]])
                    return list(reversed(out))
            for u in self.adj[v]:
                nd = d + km(self.pts[v], self.pts[u])
                if nd < dist.get(u, math.inf):
                    dist[u] = nd
                    prev[u] = v
                    heapq.heappush(pq, (nd, u))
        return None


def simplify(points, tol_deg=0.004):
    """Douglas-Peucker, to keep corridor files reviewable."""
    if len(points) <= 2:
        return points
    keep = [False] * len(points)
    keep[0] = keep[-1] = True
    stack = [(0, len(points) - 1)]
    while stack:
        si, ei = stack.pop()
        if ei <= si + 1:
            continue
        sx, sy = points[si]
        ex, ey = points[ei]
        dx, dy = ex - sx, ey - sy
        ln = math.hypot(dx, dy)
        best_d, best_i = 0.0, si
        for i in range(si + 1, ei):
            px, py = points[i]
            d = abs(dy * px - dx * py + ex * sy - ey * sx) / ln if ln else math.hypot(px - sx, py - sy)
            if d > best_d:
                best_d, best_i = d, i
        if best_d > tol_deg:
            keep[best_i] = True
            stack.append((si, best_i))
            stack.append((best_i, ei))
    return [p for p, k in zip(points, keep) if k]




def download(url, path):
    if not os.path.exists(path):
        os.makedirs(os.path.dirname(path), exist_ok=True)
        print(f"downloading {url}…", file=sys.stderr)
        req = urllib.request.Request(url, headers={"User-Agent": osm_water.USER_AGENT})
        with urllib.request.urlopen(req, timeout=300) as r:
            data = r.read()
        open(path + ".part", "wb").write(data)
        os.replace(path + ".part", path)
    return path


def corridor_free_raster(land_path, marlin):
    """Raster of the land polygons alone, built by the router itself."""
    work = os.path.join(CACHE, "nocorridor")
    raster = os.path.join(work, "osm_land_simplified.geojson.json.raster")
    if os.path.exists(raster):
        return raster
    if not os.path.exists(land_path):
        raise SystemExit(f"{land_path}: land polygons missing (see README, Land Data)")
    if not os.path.exists(marlin):
        raise SystemExit(f"{marlin}: build the router first (cd rust && cargo build --release)")
    os.makedirs(work, exist_ok=True)
    link = os.path.join(work, "osm_land_simplified.geojson.json")
    if not os.path.lexists(link):
        os.symlink(os.path.abspath(land_path), link)
    print("building a corridor-free land raster…", file=sys.stderr)
    subprocess.run([marlin, "generate", "1", work], cwd=ROOT, check=True, stdout=subprocess.DEVNULL)
    return raster


def read_features(path):
    return json.load(open(path))["features"] if os.path.exists(path) else []


def generate(args, ports, taken, tiles):
    """Corridors for every port the raster sees no water from, traced through OSM water."""
    land = Land(corridor_free_raster(args.land, args.marlin))
    rg = RiverGraph(load_rivers(download(NE_RIVERS, os.path.join(CACHE, "ne_rivers.geojson"))))
    feats, skipped = [], []
    for p in ports:
        if p["name"] in taken or nearest_water(land, p["lon"], p["lat"], args.scan_km):
            continue
        pin = [p["lon"], p["lat"]]
        guide = kind = label = None
        v = rg.nearest(p["lon"], p["lat"], args.attach_km)
        if v is not None:
            walk = rg.path_to_sea(v, land)
            if walk:
                label = rg.names[walk[0]] or "river"
                guide = [pin] + simplify([rg.pts[i] for i in walk])
                kind = "river"
        if guide is None:
            target = nearest_water(land, p["lon"], p["lat"], args.harbour_max_km)
            if not target or km(pin, target) > args.harbour_max_km:
                skipped.append(p["name"])
                continue
            guide, kind = [pin, target], "harbour"
        coords, hw, _ = osm_water.retrace(tiles, [pin, guide[-1]], guide=guide)
        feats.append({
            "type": "Feature",
            "properties": {
                "name": f"{p['name']} — {label}" if kind == "river" else f"{p['name']} approach",
                "port": p["name"],
                "kind": kind,
                "halfWidthKm": hw,
            },
            "geometry": {"type": "LineString", "coordinates": coords},
        })
        print(f"  {kind:<8} {p['name']:<30} {len(coords):>4} pts {osm_water.line_km(coords):>7.0f} km", file=sys.stderr)
    if skipped:
        print(f"no water found for: {', '.join(skipped)}", file=sys.stderr)
    return feats


def check(feats, tiles, max_land_km):
    """Corridors whose centreline crosses more real land than allowed."""
    bad = []
    for f in feats:
        pr = f["properties"]
        c = f["geometry"]["coordinates"]
        water, _ = tiles.water_near([c], 2.0)
        runs = osm_water.land_runs(c, water, skip_start_km=0.6)
        dry = round(sum(l for _, l in runs), 2)
        if dry > pr.get("landOkKm", max_land_km):
            where = ", ".join(f"{l} km at {s} km" for s, l in runs if l >= 0.1)
            bad.append(f"  {pr['name']}: {dry} km over land ({where})")
    return bad


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--regenerate", action="store_true",
                    help="regenerate the port corridors too, not just re-splice the curated ones")
    ap.add_argument("--check", action="store_true", help="only check the current output")
    ap.add_argument("--no-check", action="store_true")
    ap.add_argument("--max-land-km", type=float, default=0.3)
    ap.add_argument("--ports", default=os.path.join(ROOT, "rust/tests/fixtures/ports.json"))
    ap.add_argument("--out", default=os.path.join(ROOT, "data/waterways.geojson"))
    ap.add_argument("--manual", default=os.path.join(ROOT, "data/waterways-manual.geojson"))
    ap.add_argument("--channels", default=os.path.join(ROOT, "data/waterways-channels.geojson"))
    ap.add_argument("--land", default=os.path.join(ROOT, "data/osm_land_simplified.geojson.json"))
    ap.add_argument("--marlin", default=os.path.join(ROOT, "rust/target/release/marlin"))
    ap.add_argument("--scan-km", type=float, default=3.0)
    ap.add_argument("--harbour-max-km", type=float, default=12.0)
    ap.add_argument("--attach-km", type=float, default=25.0)
    args = ap.parse_args()

    tiles = osm_water.WaterTiles(os.path.join(CACHE, "water-tiles"))

    if not args.check:
        manual = read_features(args.manual)
        manual_ports = {f["properties"].get("port") for f in manual}
        channels = [f for f in read_features(args.channels) if f["properties"].get("port") not in manual_ports]
        taken = manual_ports | {f["properties"].get("port") for f in channels}
        if args.regenerate:
            generated = generate(args, json.load(open(args.ports)), taken, tiles)
        else:
            generated = [
                f for f in read_features(args.out)
                if f["properties"].get("kind") in GENERATED_KINDS and f["properties"].get("port") not in taken
            ]
        feats = manual + channels + generated
        print(f"{len(manual)} curated, {len(channels)} channels, {len(generated)} generated", file=sys.stderr)
        with open(args.out, "w") as fh:
            json.dump({
                "type": "FeatureCollection",
                "_comment": "GENERATED by scripts/build-waterways.py. Hand-drawn "
                            "corridors live in waterways-manual.geojson and are "
                            "copied in here; edit that file, not this one.",
                "features": feats,
            }, fh, ensure_ascii=False, indent=1)
            fh.write("\n")
        print(f"wrote {len(feats)} corridors -> {args.out}", file=sys.stderr)

    if args.no_check:
        return
    bad = check(read_features(args.out), tiles, args.max_land_km)
    if bad:
        print(f"\n{len(bad)} corridor(s) cross land:\n" + "\n".join(bad), file=sys.stderr)
        sys.exit(1)
    print("every corridor stays on water", file=sys.stderr)


if __name__ == "__main__":
    main()
