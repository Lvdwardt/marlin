#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.10"
# dependencies = ["shapely>=2", "numpy", "scipy", "mapbox-vector-tile"]
# ///
"""Check Marlin routes against real OpenStreetMap water.

Land is judged against the OpenFreeMap water layer (sea, rivers, lakes and
docks), not the simplified polygons the router uses. A route fails a land
check when any stretch of it is dry for --max-land-km or more, except a dry
stretch of up to --berth-km that starts at either end: a pin sits on its quay.

    sweep   route every pair in a pairs file and record what is wrong with each
    score   run the checks in a regression file and print PASS/FAIL per cluster
    summary totals for a sweep file

    uv run scripts/route_check.py sweep http://localhost:3001 --out sweep.json --arcs
    uv run scripts/route_check.py score http://localhost:3001
    uv run scripts/route_check.py summary sweep.json

--mask points at a land raster cache (`<data>/osm_land_simplified.geojson.json.raster`,
written by `marlin warm`); only points within ~6 km of its land are tested, so
open ocean never fetches tiles. Without it every point is tested.
"""
import argparse, concurrent.futures as cf, json, math, os, sys, threading, urllib.request

import numpy as np
import shapely

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
from osm_water import WaterTiles, hav  # noqa: E402

PAIRS = os.path.join(ROOT, "rust/tests/fixtures/route-pairs.json")
REGRESSION = os.path.join(ROOT, "rust/tests/fixtures/regression-pairs.json")
CACHE = os.path.join(ROOT, "data/.cache/water-tiles")
USER_AGENT = "marlin-route-check"
ARC_EXCESS = 1.02


def length(c):
    return sum(hav(c[i], c[i + 1]) for i in range(len(c) - 1))


class NearLand:
    """Raster cells within `pad` cells of land, from Marlin's raster cache."""

    CELL = 0.02
    COLS, ROWS = 18000, 9000

    def __init__(self, path, pad=3):
        from scipy.ndimage import binary_dilation

        raw = np.fromfile(path, dtype=np.uint8)[24:]
        bits = np.unpackbits(raw, bitorder="little")[: self.COLS * self.ROWS].reshape(self.ROWS, self.COLS)
        self.mask = binary_dilation(bits.astype(bool), iterations=pad)

    def __call__(self, lon, lat):
        col = np.clip(((lon + 180.0) / self.CELL).astype(int), 0, self.COLS - 1)
        row = np.clip(((lat + 90.0) / self.CELL).astype(int), 0, self.ROWS - 1)
        return self.mask[row, col]


class RealLand:
    """Dry stretches of a polyline, against OSM water tile by tile."""

    def __init__(self, cache, mask=None, step_km=0.025, berth_km=0.5):
        self.tiles = WaterTiles(cache)
        self.mask = mask
        self.step_km = step_km
        self.berth_km = berth_km
        self.lock = threading.Lock()
        self.prepared = {}

    def geom(self, key):
        # GEOS builds a prepared geometry's index on its first query and crashes
        # when two threads do that at once, so prepare and query it here.
        with self.lock:
            g = self.prepared.get(key)
            if g is None:
                g = self.tiles.tile(*key)
                shapely.prepare(g)
                if not g.is_empty:
                    x0, y0, x1, y1 = g.bounds
                    shapely.contains_xy(g, (x0 + x1) / 2, (y0 + y1) / 2)
                self.prepared[key] = g
        return g

    def sample(self, c):
        lons, lats, dist = [], [], []
        run = 0.0
        for i in range(len(c) - 1):
            p, q = c[i], c[i + 1]
            d = hav(p, q)
            if abs(q[0] - p[0]) > 180:
                run += d
                continue
            n = max(1, int(math.ceil(d / self.step_km)))
            t = np.arange(n) / n
            lons.append(p[0] + t * (q[0] - p[0]))
            lats.append(p[1] + t * (q[1] - p[1]))
            dist.append(run + t * d)
            run += d
        lons.append(np.array([c[-1][0]]))
        lats.append(np.array([c[-1][1]]))
        dist.append(np.array([run]))
        lon = ((np.concatenate(lons) + 180) % 360) - 180
        return lon, np.concatenate(lats), np.concatenate(dist)

    def wet(self, lon, lat):
        n = 2 ** 12
        xs = np.clip(((lon + 180.0) / 360.0 * n).astype(int), 0, n - 1)
        ys = np.clip(((1.0 - np.arcsinh(np.tan(np.radians(lat))) / np.pi) / 2.0 * n).astype(int), 0, n - 1)
        out = np.zeros(len(lon), bool)
        keys = set(zip(xs.tolist(), ys.tolist()))
        self.tiles.prefetch(keys)
        for k in keys:
            m = (xs == k[0]) & (ys == k[1])
            g = self.geom(k)
            if g.is_empty:
                continue
            out[m] = shapely.contains_xy(g, lon[m], lat[m]) | shapely.intersects_xy(g.boundary, lon[m], lat[m])
        return out

    def hits(self, c, bbox=None, pad=0.03):
        """Dry stretches as dicts (km, lon, lat), longest first; berths excluded."""
        lon, lat, dist = self.sample(c)
        keep = np.ones(len(lon), bool)
        if bbox is not None:
            keep &= (lon >= bbox[0] - pad) & (lon <= bbox[2] + pad) & (lat >= bbox[1] - pad) & (lat <= bbox[3] + pad)
        if self.mask is not None:
            keep &= self.mask(lon, lat)
        dry = np.zeros(len(lon), bool)
        idx = np.nonzero(keep)[0]
        if len(idx):
            dry[idx] = ~self.wet(lon[idx], lat[idx])
        out, start = [], None
        for j in range(len(lon) + 1):
            d = j < len(lon) and dry[j]
            if d and start is None:
                start = j
            elif not d and start is not None:
                end = j - 1
                km = dist[end] - dist[start] + self.step_km
                at_end = start == 0 or end == len(lon) - 1
                if not (at_end and km <= self.berth_km):
                    mid = (start + end) // 2
                    out.append({"km": round(float(km), 2), "lon": round(float(lon[mid]), 4), "lat": round(float(lat[mid]), 4)})
                start = None
        return sorted(out, key=lambda h: -h["km"])


def route(base, a, b, penalty):
    body = json.dumps({"ports": [a, b], "penalty": penalty, "geometry": "final"}).encode()
    req = urllib.request.Request(base + "/route/multi", data=body,
                                 headers={"Content-Type": "application/json", "User-Agent": USER_AGENT})
    try:
        with urllib.request.urlopen(req, timeout=120) as r:
            j = json.load(r)
    except Exception as e:
        return None, repr(e)
    if isinstance(j, dict) and "error" in j:
        return None, j["error"]
    feats = j["features"]
    f = next((x for x in feats if x["properties"].get("name") == "final"), feats[-1])
    c = f["geometry"]["coordinates"]
    return (c, None) if len(c) >= 2 else (None, "degenerate geometry")


def max_turn(c, min_leg):
    best, at = 0.0, None
    for i in range(1, len(c) - 1):
        x, y, z = c[i - 1], c[i], c[i + 1]
        if hav(x, y) < min_leg or hav(y, z) < min_leg:
            continue
        k = math.cos(math.radians(y[1]))
        v1 = ((y[0] - x[0]) * k, y[1] - x[1])
        v2 = ((z[0] - y[0]) * k, z[1] - y[1])
        cs = (v1[0] * v2[0] + v1[1] * v2[1]) / (math.hypot(*v1) * math.hypot(*v2) + 1e-12)
        deg = math.degrees(math.acos(max(-1, min(1, cs))))
        if deg > best:
            best, at = deg, y
    return round(best), at


def loop_excess(c):
    cum = [0.0]
    for i in range(len(c) - 1):
        cum.append(cum[-1] + hav(c[i], c[i + 1]))
    best = 0.0
    for i in range(len(c)):
        for j in range(i + 2, len(c)):
            along = cum[j] - cum[i]
            if along > 250:
                break
            if along >= 12 and hav(c[i], c[j]) < 3:
                best = max(best, along - hav(c[i], c[j]))
    return round(best, 1)


def deviation(c8, c1):
    lat0 = sum(p[1] for p in c8) / len(c8)
    sc = math.cos(math.radians(lat0))
    ln = shapely.LineString([(x * sc, y) for x, y in c1])
    worst, at = 0.0, None
    for x, y in c8:
        d = ln.distance(shapely.Point(x * sc, y)) * 111
        if d > worst:
            worst, at = d, [x, y]
    return round(worst, 1), at


def is_arc(dev_km, length8_km, length1_km, max_dev_km=60.0):
    """Penalty 8 strays far from the penalty 1 line and pays for it in distance.

    A penalty 8 line that is no longer than the penalty 1 one is the straighter
    of the two (penalty 1 hugs the coast or cuts through sounds), not an arc.
    """
    return dev_km > max_dev_km and length8_km > ARC_EXCESS * length1_km


def ends(p):
    return [p["alon"], p["alat"]], [p["blon"], p["blat"]]


def cmd_sweep(a, land):
    pairs = json.load(open(a.pairs))
    if a.limit:
        pairs = pairs[: a.limit]

    def work(p):
        A, B = ends(p)
        c, err = route(a.base, A, B, a.penalty)
        r = {"k": f"{p['a']}|{p['b']}", "n": p["n"]}
        if err:
            r["error"] = err
            return r
        r["lengthKm"] = round(length(c), 1)
        r["startOffKm"] = round(hav(c[0], A), 2)
        r["endOffKm"] = round(hav(c[-1], B), 2)
        r["hits"] = [h for h in land.hits(c) if h["km"] >= a.max_land_km]
        r["turn"], r["turnAt"] = max_turn(c, 2.0)
        r["loopKm"] = loop_excess(c)
        if a.arcs:
            c1, _ = route(a.base, A, B, 1)
            if c1:
                r["devKm"], r["devAt"] = deviation(c, c1)
                r["length1Km"] = round(length(c1), 1)
                r["arc"] = is_arc(r["devKm"], r["lengthKm"], r["length1Km"])
        return r

    out = []
    with cf.ThreadPoolExecutor(a.workers) as ex:
        for i, r in enumerate(ex.map(work, pairs)):
            out.append(r)
            if (i + 1) % 500 == 0:
                print(f"  {i + 1}/{len(pairs)}", file=sys.stderr)
    json.dump(out, open(a.out, "w"))
    summarize(out)


def summarize(rows):
    ok = [r for r in rows if "error" not in r]
    legs = sum(r["n"] for r in ok)
    dry = [r for r in ok if r["hits"]]
    far = [r for r in ok if max(r["startOffKm"], r["endOffKm"]) > 1.0]
    hair = [r for r in ok if r["turn"] >= 150]
    print(json.dumps({
        "pairs": len(rows),
        "errors": len(rows) - len(ok),
        "landPairs": len(dry),
        "landLegsPct": round(100 * sum(r["n"] for r in dry) / max(legs, 1), 2),
        "landKmTotal": round(sum(max(h["km"] for h in r["hits"]) for r in dry), 1),
        "endpointOver1Km": len(far),
        "hairpins150": len(hair),
        "arcs": sum(1 for r in ok if r.get("arc")),
    }, indent=1))


def evaluate(a, land, cl, p):
    chk = cl["check"]
    A = [p["fromLatLon"][1], p["fromLatLon"][0]]
    B = [p["toLatLon"][1], p["toLatLon"][0]]
    c, err = route(a.base, A, B, a.penalty)
    if err:
        return {"pair": p["key"], "error": err, "pass": False}
    m = {"pair": p["key"], "lengthKm": round(length(c), 1),
         "startOffKm": round(hav(c[0], A), 2), "endOffKm": round(hav(c[-1], B), 2)}
    t = chk["type"]
    if t in ("land", "clean"):
        hits = land.hits(c, bbox=chk["bbox"] if t == "land" else None)
        m["landKm"] = max([h["km"] for h in hits], default=0.0)
        m["landAt"] = [hits[0]["lat"], hits[0]["lon"]] if hits else None
        ok = m["landKm"] < a.max_land_km
        if t == "clean":
            ok = ok and max(m["startOffKm"], m["endOffKm"]) <= chk.get("maxEndKm", 1.0)
    elif t == "endpoint":
        m["gapKm"] = m["startOffKm"] if p["from"] == chk["port"] else m["endOffKm"]
        ok = m["gapKm"] <= chk["maxKm"]
    elif t == "length":
        exp = chk["expectedKm"].get(p["key"])
        m["expectedKm"] = exp
        ok = exp is None or m["lengthKm"] <= chk["maxRatio"] * exp
    elif t == "arc":
        c1, _ = route(a.base, A, B, 1)
        m["deviationKm"] = deviation(c, c1)[0] if c1 else None
        m["length1Km"] = round(length(c1), 1) if c1 else None
        ok = c1 is not None and not is_arc(m["deviationKm"], m["lengthKm"], m["length1Km"], chk["maxDeviationKm"])
    elif t == "turn":
        m["maxTurnDeg"] = max_turn(c, chk["minLegKm"])[0]
        m["loopKm"] = loop_excess(c)
        ok = m["maxTurnDeg"] < chk["maxAngle"] and m["loopKm"] <= chk.get("loopMaxKm", 5.0)
    elif t == "avoid":
        m["minDistKm"] = round(min(hav(q, chk["point"]) for q in c), 1)
        ok = m["minDistKm"] >= chk["minKm"]
    else:
        ok = True
    m["pass"] = bool(ok)
    return m


def cmd_score(a, land):
    reg = json.load(open(a.regression))
    todo = [cl for cl in reg["clusters"] if not a.only or cl["id"] in a.only.split(",")]
    jobs = [(cl, p) for cl in todo for p in cl["pairs"]]
    with cf.ThreadPoolExecutor(a.workers) as ex:
        res = list(ex.map(lambda j: evaluate(a, land, *j), jobs))
    by = {}
    for (cl, p), r in zip(jobs, res):
        by.setdefault(cl["id"], []).append(r)
    keys = ("landKm", "gapKm", "lengthKm", "length1Km", "deviationKm", "maxTurnDeg", "loopKm", "minDistKm")
    passed = failed = 0
    legs_open = 0
    by_cat = {}
    for cl in todo:
        rs = by[cl["id"]]
        ok = all(r["pass"] for r in rs)
        passed += ok
        failed += not ok
        legs_open += 0 if ok else cl["legs"]
        cat = by_cat.setdefault(cl["category"], [0, 0])
        cat[0 if ok else 1] += 1
        if a.fail_only and ok:
            continue
        parts = []
        for r in rs:
            if "error" in r:
                parts.append(f"{r['pair']}: ERROR {r['error']}")
                continue
            shown = [k for k in keys if r.get(k) is not None and not (k == "lengthKm" and cl["check"]["type"] not in ("length", "arc"))]
            met = " ".join(f"{k}={r[k]}" for k in shown)
            if r.get("landAt"):
                met += f" at={r['landAt'][0]},{r['landAt'][1]}"
            parts.append(f"{r['pair']}: {met}")
        print(f"{'PASS' if ok else 'FAIL'} {cl['id']:<52} {cl['check']['type']:<8} legs={cl['legs']:<5} " + " | ".join(parts))
    print("\nby category (pass/fail): " + ", ".join(f"{k} {v[0]}/{v[1]}" for k, v in sorted(by_cat.items())))
    print(f"{passed} pass, {failed} fail; legs in failing clusters: {legs_open}")
    if a.json:
        json.dump(by, open(a.json, "w"), indent=1)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["sweep", "score", "summary"])
    ap.add_argument("base", help="Marlin base URL, or the sweep file for summary")
    ap.add_argument("--penalty", type=float, default=8)
    ap.add_argument("--pairs", default=PAIRS)
    ap.add_argument("--regression", default=REGRESSION)
    ap.add_argument("--mask")
    ap.add_argument("--cache", default=CACHE)
    ap.add_argument("--out", default="sweep.json")
    ap.add_argument("--json")
    ap.add_argument("--only")
    ap.add_argument("--arcs", action="store_true", help="sweep: also route at penalty 1 and record the deviation")
    ap.add_argument("--fail-only", action="store_true")
    ap.add_argument("--limit", type=int)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--max-land-km", type=float, default=0.1)
    ap.add_argument("--berth-km", type=float, default=0.5)
    a = ap.parse_args()
    if a.cmd == "summary":
        summarize(json.load(open(a.base)))
        return
    a.base = a.base.rstrip("/")
    land = RealLand(a.cache, NearLand(a.mask) if a.mask else None, berth_km=a.berth_km)
    (cmd_sweep if a.cmd == "sweep" else cmd_score)(a, land)


if __name__ == "__main__":
    main()
