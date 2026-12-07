"""Real water geometry from OpenStreetMap, for tracing and checking corridors.

The land polygons the router uses are simplified and treat rivers as land, so
they cannot tell a corridor that follows the Saint Lawrence from one drawn
across the fields beside it. This module reads the `water` layer of the
OpenFreeMap vector tiles (OpenMapTiles schema: sea from the OSM coastline plus
every river, lake and dock polygon) and caches each tile on disk.
"""
import json, math, os, sys, threading, time, urllib.request

import numpy as np
import shapely

TILEJSON = "https://tiles.openfreemap.org/planet"
USER_AGENT = "marlin-waterways/1.0"
ZOOM = 12
EARTH_KM = 6371.0


def hav(a, b):
    """Great-circle distance in km between two [lon, lat] points."""
    p1, p2 = math.radians(a[1]), math.radians(b[1])
    h = math.sin((p2 - p1) / 2) ** 2 + math.cos(p1) * math.cos(p2) * math.sin(math.radians(b[0] - a[0]) / 2) ** 2
    return 2 * EARTH_KM * math.asin(min(1.0, math.sqrt(h)))


def line_km(coords):
    """Length in km of a [lon, lat] polyline."""
    return sum(hav(coords[i], coords[i + 1]) for i in range(len(coords) - 1))


def tile_xy(lon, lat, z=ZOOM):
    n = 2 ** z
    x = int((lon + 180.0) / 360.0 * n)
    y = int((1.0 - math.asinh(math.tan(math.radians(lat))) / math.pi) / 2.0 * n)
    return min(max(x, 0), n - 1), min(max(y, 0), n - 1)


def tile_bounds(x, y, z=ZOOM):
    n = 2 ** z

    def lat(yy):
        return math.degrees(math.atan(math.sinh(math.pi * (1 - 2 * yy / n))))

    return x / n * 360 - 180, lat(y + 1), (x + 1) / n * 360 - 180, lat(y)


class WaterTiles:
    """Water polygons per z12 tile, fetched once and cached under `cache_dir`.

    The tile set version is pinned in the cache on first use so every later run
    measures against the same OSM snapshot; pass `refresh=True` to move on.
    """

    def __init__(self, cache_dir, refresh=False):
        self.cache_dir = cache_dir
        os.makedirs(cache_dir, exist_ok=True)
        meta = os.path.join(cache_dir, "tilejson.json")
        if refresh or not os.path.exists(meta):
            with urllib.request.urlopen(self._req(TILEJSON), timeout=60) as r:
                tj = json.load(r)
            json.dump({"tiles": tj["tiles"]}, open(meta, "w"))
        self.template = json.load(open(meta))["tiles"][0]
        self.version = self.template.split("/")[-4]
        self.dir = os.path.join(cache_dir, self.version, str(ZOOM))
        os.makedirs(self.dir, exist_ok=True)
        self.mem = {}

    @staticmethod
    def _req(url):
        return urllib.request.Request(url, headers={"User-Agent": USER_AGENT})

    def raw(self, x, y):
        path = os.path.join(self.dir, f"{x}_{y}.pbf")
        if not os.path.exists(path):
            url = self.template.format(z=ZOOM, x=x, y=y)
            for attempt in range(5):
                try:
                    with urllib.request.urlopen(self._req(url), timeout=60) as r:
                        data = r.read()
                    break
                except urllib.error.HTTPError as e:
                    if e.code == 404:
                        raise SystemExit(
                            f"{url}: 404, the pinned tile set is gone. "
                            f"Delete {os.path.join(self.cache_dir, 'tilejson.json')} to move to the current one."
                        )
                    time.sleep(2 ** attempt)
                except Exception:
                    time.sleep(2 ** attempt)
            else:
                raise SystemExit(f"could not fetch {url}")
            tmp = f"{path}.{os.getpid()}.{threading.get_ident()}.part"
            open(tmp, "wb").write(data)
            os.replace(tmp, path)
        return open(path, "rb").read()

    def tile(self, x, y):
        """Water in one tile as a shapely geometry in lon/lat (may be empty)."""
        if (x, y) in self.mem:
            return self.mem[(x, y)]
        import mapbox_vector_tile

        data = self.raw(x, y)
        parts = []
        if data:
            layer = mapbox_vector_tile.decode(data).get("water")
            if layer:
                ext = layer.get("extent", 4096)
                n = 2 ** ZOOM

                def to_ll(arr):
                    px, py = arr[:, 0], arr[:, 1]
                    lon = (x + px / ext) / n * 360.0 - 180.0
                    yy = y + 1 - py / ext
                    lat = np.degrees(np.arctan(np.sinh(np.pi * (1 - 2 * yy / n))))
                    return np.column_stack([lon, lat])

                for f in layer["features"]:
                    g = shapely.geometry.shape(f["geometry"])
                    if g.geom_type not in ("Polygon", "MultiPolygon"):
                        continue
                    g = shapely.transform(g, to_ll)
                    if not g.is_valid:
                        g = shapely.make_valid(g)
                    parts.append(g)
        g = shapely.union_all(parts) if parts else shapely.Polygon()
        g = shapely.intersection(g, shapely.box(*tile_bounds(x, y)))
        self.mem[(x, y)] = g
        return g

    def tiles_near(self, coords, radius_km):
        """Tile keys within `radius_km` of a polyline."""
        out = set()
        for i in range(max(1, len(coords) - 1)):
            a = coords[i]
            b = coords[min(i + 1, len(coords) - 1)]
            steps = max(1, int(hav(a, b) / 2.0))
            for k in range(steps + 1):
                t = k / steps
                lon, lat = a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])
                dlat = radius_km / 111.0
                dlon = dlat / max(0.05, math.cos(math.radians(lat)))
                x0, y1 = tile_xy(lon - dlon, lat - dlat)
                x1, y0 = tile_xy(lon + dlon, lat + dlat)
                for x in range(x0, x1 + 1):
                    for y in range(y0, y1 + 1):
                        out.add((x, y))
        return out

    def prefetch(self, keys, workers=4):
        import concurrent.futures as cf

        todo = [k for k in keys if not os.path.exists(os.path.join(self.dir, f"{k[0]}_{k[1]}.pbf"))]
        if todo:
            print(f"  fetching {len(todo)} water tiles…", file=sys.stderr)
            with cf.ThreadPoolExecutor(workers) as ex:
                list(ex.map(lambda k: self.raw(*k), todo))

    def water_near(self, lines, radius_km):
        """Union of water within `radius_km` of some polylines, plus the covered area."""
        keys = set().union(*(self.tiles_near(c, radius_km) for c in lines if len(c)))
        self.prefetch(keys)
        geoms = [self.tile(*k) for k in keys]
        covered = shapely.union_all([shapely.box(*tile_bounds(*k)) for k in keys])
        return shapely.union_all([g for g in geoms if not g.is_empty]), covered


def land_runs(coords, water, skip_start_km=0.0, skip_end_km=0.0, step_km=0.05):
    """Stretches of a polyline that are not water, as (start_km, length_km).

    Distances within `skip_start_km` of the first point or `skip_end_km` of the
    last are ignored: a port pin usually sits on the quay, not in the water.
    """
    total = line_km(coords)
    pts, dist = [], []
    run = 0.0
    for i in range(len(coords) - 1):
        a, b = coords[i], coords[i + 1]
        seg = hav(a, b)
        n = max(1, int(math.ceil(seg / step_km)))
        for k in range(n):
            t = k / n
            pts.append((a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])))
            dist.append(run + t * seg)
        run += seg
    pts.append(tuple(coords[-1]))
    dist.append(total)
    xs = np.array([p[0] for p in pts])
    ys = np.array([p[1] for p in pts])
    shapely.prepare(water)
    wet = shapely.contains_xy(water, xs, ys) | shapely.intersects_xy(water.boundary, xs, ys)
    runs, start = [], None
    for d, w in zip(dist, wet):
        dry = not w and skip_start_km <= d <= total - skip_end_km
        if dry and start is None:
            start = d
        elif not dry and start is not None:
            runs.append((start, d - start))
            start = None
    if start is not None:
        runs.append((start, dist[-1] - start))
    return [(round(s, 2), round(max(l, step_km), 2)) for s, l in runs]


class Frame:
    """Local equirectangular frame in km around a reference latitude."""

    def __init__(self, lon0, lat0):
        self.lon0, self.lat0 = lon0, lat0
        self.kx = 111.32 * math.cos(math.radians(lat0))
        self.ky = 110.57

    def fwd(self, lon, lat):
        return (np.asarray(lon) - self.lon0) * self.kx, (np.asarray(lat) - self.lat0) * self.ky

    def inv(self, x, y):
        return np.asarray(x) / self.kx + self.lon0, np.asarray(y) / self.ky + self.lat0


def _rasterize(geom, frame, x0, y1, res, w, h):
    from PIL import Image, ImageDraw

    img = Image.new("1", (w, h), 0)
    draw = ImageDraw.Draw(img)

    def px(ring):
        x, y = frame.fwd(*np.asarray(ring.coords).T)
        return list(zip(((x - x0) / res).tolist(), ((y1 - y) / res).tolist()))

    polys = [g for g in getattr(geom, "geoms", [geom]) if g.geom_type == "Polygon" and not g.is_empty]
    for p in polys:
        draw.polygon(px(p.exterior), fill=1)
    for p in polys:
        for r in p.interiors:
            draw.polygon(px(r), fill=0)
    return np.array(img, dtype=bool)


def trace(water, covered, waypoints, clear_km=0.6, max_cells=8_000_000, land_cost=400.0):
    """Shortest water path through `waypoints`, kept clear of the shore.

    Cost per cell is the inverse of its distance to shore, capped at `clear_km`,
    so the path holds mid-channel in narrow water and runs straight in open
    water. Land is not forbidden, only expensive, so a lock or a gap in the OSM
    polygons is crossed at its narrowest point instead of failing the trace.
    Returns ([lon, lat] points, distance to shore in km for each point).
    """
    from scipy import ndimage
    from skimage.graph import route_through_array

    lons = [p[0] for p in waypoints]
    lats = [p[1] for p in waypoints]
    frame = Frame((min(lons) + max(lons)) / 2, (min(lats) + max(lats)) / 2)
    bx0, by0, bx1, by1 = covered.bounds
    X0, Y0 = frame.fwd(bx0, by0)
    X1, Y1 = frame.fwd(bx1, by1)
    area = (X1 - X0) * (Y1 - Y0)
    res = max(0.03, math.sqrt(area / max_cells))
    w, h = int((X1 - X0) / res) + 1, int((Y1 - Y0) / res) + 1
    wet = _rasterize(water, frame, X0, Y1, res, w, h)
    known = _rasterize(covered, frame, X0, Y1, res, w, h)
    wet &= known
    d = ndimage.distance_transform_edt(wet) * res
    cost = np.where(wet, 1.0 / np.clip(d, res, clear_km), land_cost / clear_km)
    cost = np.where(known, cost, land_cost * 50 / clear_km)

    def cell(p):
        x, y = frame.fwd(p[0], p[1])
        c = int(np.clip((x - X0) / res, 0, w - 1))
        r = int(np.clip((Y1 - y) / res, 0, h - 1))
        return r, c

    def mid_channel(rc, reach_km=1.0):
        k = max(1, int(reach_km / res))
        r0, c0 = max(0, rc[0] - k), max(0, rc[1] - k)
        win = d[r0:rc[0] + k + 1, c0:rc[1] + k + 1]
        r, c = np.unravel_index(int(np.argmax(win)), win.shape)
        return (r0 + r, c0 + c) if win[r, c] > 0 else rc

    stops = [cell(waypoints[0])] + [mid_channel(cell(v)) for v in waypoints[1:-1]] + [cell(waypoints[-1])]
    cells = []
    for a, b in zip(stops, stops[1:]):
        path, _ = route_through_array(cost, a, b, fully_connected=True, geometric=True)
        cells.extend(path if not cells else path[1:])
    rr = np.array([c[0] for c in cells])
    cc = np.array([c[1] for c in cells])
    lon, lat = frame.inv(X0 + (cc + 0.5) * res, Y1 - (rr + 0.5) * res)
    pts = [[float(a), float(b)] for a, b in zip(lon, lat)]
    pts[0] = list(waypoints[0])
    pts[-1] = list(waypoints[-1])
    return pts, d[rr, cc].tolist(), res


def half_width_km(pts, shore_km, carve_pad_km=1.1, floor_km=0.8):
    """Corridor half-width that keeps the carved band inside the real channel.

    The router treats everything within half-width plus half a raster cell
    (`carve_pad_km`) of the centreline as water, so the declared half-width is
    what is left of the narrow parts of the channel after that pad. Below
    `floor_km` the band gets too thin for depth-16 cells to stay connected
    along a long corridor, and the port ends up in an island component.
    """
    run, inner = 0.0, []
    total = line_km(pts)
    for i, d in enumerate(shore_km):
        if i:
            run += hav(pts[i - 1], pts[i])
        if 1.0 < run < total - 1.0 and d > 0:
            inner.append(d)
    if not inner:
        return floor_km
    narrow = float(np.percentile(inner, 10))
    return round(min(1.2, max(floor_km, narrow - carve_pad_km)), 1)


def retrace(tiles, waypoints, guide=(), radius_km=12.0, max_radius_km=60.0):
    """Trace a corridor through real water and return (coords, halfWidthKm, land runs).

    The search area starts at `radius_km` around the waypoints and the old
    line, and widens up to `max_radius_km` while the result still crosses land:
    an old corridor drawn well off the river says little about where it is.
    """
    best = None
    r = radius_km
    while True:
        water, covered = tiles.water_near([list(waypoints), list(guide)], r)
        raw, shore, _ = trace(water, covered, waypoints)
        coords = simplify_in_water(raw, shore, water)
        runs = land_runs(coords, water, skip_start_km=0.6)
        dry = sum(l for _, l in runs)
        if best is None or dry < best[0]:
            best = (dry, coords, half_width_km(raw, shore), runs)
        if dry <= 0.3 or r >= max_radius_km:
            return best[1:]
        r = min(max_radius_km, r * 2.5)


def simplify_in_water(pts, shore_km, water, tol_km=0.08, max_seg_km=2.5):
    """Douglas-Peucker that never adds land, then densified to `max_seg_km`.

    `shore_km` is the per-point distance to shore from `trace`; zero marks a
    point on land, which is how the land the raw path already crosses is known.
    """
    frame = Frame(pts[0][0], pts[0][1])
    x, y = frame.fwd(np.array([p[0] for p in pts]), np.array([p[1] for p in pts]))
    xy = np.column_stack([x, y])
    shapely.prepare(water)
    seg_len = np.hypot(np.diff(x), np.diff(y))
    dry_seg = np.array([shore_km[i] <= 0 or shore_km[i + 1] <= 0 for i in range(len(pts) - 1)])
    prefix = np.concatenate([[0.0], np.cumsum(seg_len * dry_seg)])

    def dry_km(i, j):
        return sum(l for _, l in land_runs([pts[i], pts[j]], water, step_km=0.05))

    keep = {0, len(pts) - 1}
    stack = [(0, len(pts) - 1)]
    while stack:
        i, j = stack.pop()
        if j <= i + 1:
            continue
        a, b = xy[i], xy[j]
        ab = b - a
        L = np.hypot(*ab)
        seg = xy[i + 1:j]
        if L == 0:
            dist = np.hypot(*(seg - a).T)
        else:
            dist = np.abs(ab[0] * (seg[:, 1] - a[1]) - ab[1] * (seg[:, 0] - a[0])) / L
        k = int(np.argmax(dist))
        if dist[k] > tol_km or dry_km(i, j) > prefix[j] - prefix[i] + 0.1:
            m = i + 1 + k
            keep.add(m)
            stack += [(i, m), (m, j)]
    out = [pts[i] for i in sorted(keep)]
    dense = [out[0]]
    for a, b in zip(out, out[1:]):
        n = int(math.ceil(hav(a, b) / max_seg_km))
        for k in range(1, n + 1):
            t = k / n
            dense.append([a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])])
    return [[round(p[0], 5), round(p[1], 5)] for p in dense]
