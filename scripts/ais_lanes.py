#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy", "scipy", "scikit-image", "skan", "shapely>=2", "pandas"]
# ///
"""Build data/ais-lanes.geojson.gz, the lanes cruise ships sail, from AIS fixes.

    load    track cache (and/or CSV fixes) -> <work>/pts.npz
    grid    pts.npz -> <work>/cells.npz, a 0.004 deg grid of moving fixes (also check_ais.py's reference)
    lanes   cells.npz -> <work>/lanes.geojson, the skeleton of the busy cells
    export  lanes.geojson -> data/ais-lanes.geojson.gz, coastal stretches with >= --min-passages
    all     every step in order

    uv run scripts/ais_lanes.py all --tracks /path/to/track-cache --mask data/osm_land_simplified.geojson.json.raster

Inputs. --tracks is a track cache (`index*.jsonl`, `full-done.txt`, `raw/<id>.json.gz`).
--csv adds fixes as `imo,unix_seconds,lon,lat,speed_kn` rows (speed may be empty), e.g. an export of the
box's ais_track_days. --mask is Marlin's land raster cache (written by `marlin warm`), used to keep long
gaps between fixes only where the straight line stays in water.

grid: per cell, passages = distinct (hull, UTC day) with a fix or chord sample in it, hulls = distinct
hulls. Single-fix spikes (> 40 kn in and out) are dropped and only fixes at >= 4 kn are kept (no berths,
anchorages or drifting). Consecutive moving fixes are joined by chords: <= 8 km and <= 40 min always;
8-80 km and <= 3 h (<= 30 kn implied) only when every 1 km sample is off land.

lanes: per 10 deg tile (padded 0.3 deg), keep cells within one cell of >= --min-hulls hulls where the
smoothed passage count is >= 1 and at least 40% of the highest within 5 km, so a wide fan of tracks
becomes the bundles inside it rather than one blob. Close 2-cell gaps, drop blobs < 40 cells, fill
holes < 200 cells, skeletonise, trace branches, drop dangling spurs < 5 km, smooth (5-point moving
average), simplify (0.0015 deg), clip to the tile.
"""
import argparse, csv, gzip, json, math, os, sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
WORK = os.path.join(ROOT, "data/.cache/ais")
OUT = os.path.join(ROOT, "data/ais-lanes.geojson.gz")

RES = 0.004
NC = int(round(360 / RES))
MIN_KN, MAX_KN = 4.0, 40.0
CHORD_KM, CHORD_S, STEP_KM = 8.0, 2400, 0.15
LONG_KM, LONG_S, LONG_KN, LONG_CHECK_KM, LONG_STEP_KM = 80.0, 3 * 3600, 30.0, 1.0, 0.3
DAY0 = 15000
RIDGE_CELLS, RIDGE_SHARE = 12, 0.4


def hav(x1, y1, x2, y2):
    la1, la2 = np.radians(y1), np.radians(y2)
    a = np.sin((la2 - la1) / 2) ** 2 + np.cos(la1) * np.cos(la2) * np.sin(np.radians(x2 - x1) / 2) ** 2
    return 2 * 6371 * np.arcsin(np.sqrt(a))


def ship_mmsi(s):
    return bool(s) and len(s) == 9 and s[0] in "234567"


def load_tracks(tracks):
    done = set(open(os.path.join(tracks, "full-done.txt")).read().split())
    ids = {}
    for f in ("index.jsonl", "index-rev.jsonl", "index-final.jsonl"):
        path = os.path.join(tracks, f)
        if not os.path.exists(path):
            continue
        for line in open(path):
            try:
                e = json.loads(line)
            except ValueError:
                continue
            for i in e.get("ids") or []:
                ids[i["id"]] = (e["imo"], i)
    rows, rejected = [], {}
    for vid in sorted(done):
        if vid not in ids:
            rejected["no_index"] = rejected.get("no_index", 0) + 1
            continue
        imo, ident = ids[vid]
        if not ship_mmsi(ident.get("ssvid")):
            rejected["tender"] = rejected.get("tender", 0) + 1
            continue
        if ident.get("imo") and ident["imo"] != imo:
            rejected["other_imo"] = rejected.get("other_imo", 0) + 1
            continue
        body = json.load(gzip.open(os.path.join(tracks, "raw", vid + ".json.gz")))
        for feat in body.get("features", []):
            c = feat.get("geometry", {}).get("coordinates") or []
            cp = feat.get("properties", {}).get("coordinateProperties", {})
            ts = cp.get("times") or []
            sp = cp.get("speeds") or [None] * len(ts)
            if c and len(c) == len(ts):
                a = np.array(c, dtype=np.float64)
                rows.append((imo, vid, np.array(ts, dtype=np.float64) / 1000.0, a[:, 0], a[:, 1],
                             np.array([s if isinstance(s, (int, float)) else np.nan for s in sp], dtype=np.float64)))
    print("track cache", len(rows), "rejected ids", rejected, flush=True)
    return rows


def load_csv(path):
    by = {}
    for r in csv.reader(open(path)):
        if not r or not r[1].strip().lstrip("-").replace(".", "", 1).isdigit():
            continue
        by.setdefault(r[0].strip(), []).append((float(r[1]), float(r[2]), float(r[3]), float(r[4]) if r[4:] and r[4] else np.nan))
    rows = []
    for imo, fx in by.items():
        a = np.array(sorted(fx))
        rows.append((imo, "csv:" + imo, a[:, 0], a[:, 1], a[:, 2], a[:, 3]))
    print("csv tracks", len(rows), flush=True)
    return rows


def cmd_load(a):
    rows = (load_tracks(os.path.expanduser(a.tracks)) if a.tracks else []) + (load_csv(a.csv) if a.csv else [])
    if not rows:
        sys.exit("no fixes: pass --tracks and/or --csv")
    hulls = sorted({r[0] for r in rows})
    vids = sorted({r[1] for r in rows})
    hi, vi = {h: i for i, h in enumerate(hulls)}, {v: i for i, v in enumerate(vids)}
    H = np.concatenate([np.full(len(r[2]), hi[r[0]], np.int32) for r in rows])
    V = np.concatenate([np.full(len(r[2]), vi[r[1]], np.int32) for r in rows])
    T = np.concatenate([r[2] for r in rows]).astype(np.int64)
    X = np.concatenate([r[3] for r in rows]); Y = np.concatenate([r[4] for r in rows]); SP = np.concatenate([r[5] for r in rows])
    o = np.lexsort((T, V))
    np.savez(os.path.join(a.work, "pts.npz"), h=H[o], v=V[o], t=T[o], lon=X[o], lat=Y[o], sp=SP[o], hulls=np.array(hulls))
    print("hulls", len(hulls), "tracks", len(vids), "fixes", len(T), flush=True)


class Land:
    """Marlin's 0.02 deg land raster cache: 24-byte header, then little-endian bits, row 0 at -90."""

    CELL, COLS, ROWS = 0.02, 18000, 9000

    def __init__(self, path):
        raw = np.fromfile(path, dtype=np.uint8)[24:]
        self.bits = np.unpackbits(raw, bitorder="little")[: self.COLS * self.ROWS].reshape(self.ROWS, self.COLS).astype(bool)

    def __call__(self, lon, lat):
        col = np.clip(((lon + 180.0) / self.CELL).astype(int), 0, self.COLS - 1)
        row = np.clip(((lat + 90.0) / self.CELL).astype(int), 0, self.ROWS - 1)
        return self.bits[row, col]


class NearLand:
    """Tiles holding land, mirroring rust/src/lanes.rs: a point is near land when
    the 0.25 deg tile around it or one of the eight neighbours holds any land."""

    TILE = 0.25
    STEPS = 13

    def __init__(self, land):
        self.land = land
        self.cols = int(360 / self.TILE)
        self.rows = int(180 / self.TILE)
        self.tiles = {}

    def _tile_has_land(self, col, row):
        if not 0 <= row < self.rows:
            return False
        lon = col * self.TILE - 180.0 + (np.arange(self.STEPS) + 0.5) * Land.CELL
        lat = row * self.TILE - 90.0 + (np.arange(self.STEPS) + 0.5) * Land.CELL
        return bool(self.land(np.repeat(lon[None, :], self.STEPS, 0), np.repeat(lat[:, None], self.STEPS, 1)).any())

    def __call__(self, x, y):
        col = math.floor((x + 180.0) / self.TILE)
        row = math.floor((y + 90.0) / self.TILE)
        for dc in (-1, 0, 1):
            for dr in (-1, 0, 1):
                key = ((col + dc) % self.cols, row + dr)
                hit = self.tiles.get(key)
                if hit is None:
                    hit = self.tiles[key] = self._tile_has_land(*key)
                if hit:
                    return True
        return False


def coastal_span(coords, near, step_km=1.0):
    """The part of a lane the graph builder can use: the segments with a point
    within a tile of land, densified at step_km as rust/src/lanes.rs does."""
    usable = []
    for p, q in zip(coords, coords[1:]):
        n = max(1, int(np.ceil(hav(p[0], p[1], q[0], q[1]) / step_km)))
        t = np.arange(n) / n
        pts = np.stack([p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])], 1)
        usable.append(any(near(x, y) for x, y in list(pts) + [q]))
    idx = [i for i, ok in enumerate(usable) if ok]
    if not idx:
        return None
    return coords[idx[0]:idx[-1] + 2]



def cmd_grid(a):
    d = np.load(os.path.join(a.work, "pts.npz"))
    H, V, T = d["h"], d["v"], d["t"]
    X, Y, SP = d["lon"].astype(np.float64), d["lat"].astype(np.float64), d["sp"].astype(np.float64)

    same = np.r_[False, V[1:] == V[:-1]]
    dist = np.r_[0, hav(X[:-1], Y[:-1], X[1:], Y[1:])]
    dt = np.r_[0, T[1:] - T[:-1]].astype(float)
    kn = np.where(dt > 0, dist / np.maximum(dt, 1) * 3600 / 1.852, np.where(dist > 0.05, 999, 0))
    jump = same & (kn > MAX_KN) & np.r_[same[1:], False] & (np.r_[kn[1:], 0] > MAX_KN)
    sp = np.where(np.isnan(SP), kn, SP)
    keep = ~jump & (sp >= MIN_KN) & (np.abs(Y) < 85)
    print("dropped spikes", int(jump.sum()), "kept moving", int(keep.sum()), flush=True)
    H, V, T, X, Y = H[keep], V[keep], T[keep], X[keep], Y[keep]
    day = (T // 86400).astype(np.int64)

    def cell(x, y):
        return np.floor((y + 90) / RES).astype(np.int64) * NC + np.floor(((x + 180) % 360) / RES).astype(np.int64)

    same = V[1:] == V[:-1]
    dd = hav(X[:-1], Y[:-1], X[1:], Y[1:])
    dts = T[1:] - T[:-1]
    flat = np.abs(X[1:] - X[:-1]) < 180

    def densify(idx, step):
        n = np.ceil(dd[idx] / step).astype(int)
        rep = np.repeat(np.arange(len(idx)), n)
        frac = (np.arange(n.sum()) - np.repeat(np.cumsum(n) - n, n)) / np.repeat(n, n)
        i0 = idx[rep]
        return rep, i0, X[i0] + frac * (X[i0 + 1] - X[i0]), Y[i0] + frac * (Y[i0 + 1] - Y[i0])

    short = np.nonzero(same & (dd <= CHORD_KM) & (dd > STEP_KM) & (dts <= CHORD_S) & flat)[0]
    land = Land(a.mask)
    long_ = np.nonzero(same & (dd > CHORD_KM) & (dd <= LONG_KM) & (dts <= LONG_S)
                       & (dd / np.maximum(dts, 1) * 3600 / 1.852 <= LONG_KN) & flat)[0]
    wet = []
    for s0 in range(0, len(long_), 200_000):
        part = long_[s0:s0 + 200_000]
        rep, _, lx, ly = densify(part, LONG_CHECK_KM)
        wet.append(part[np.bincount(rep, weights=land(lx, ly), minlength=len(part)) == 0])
    del land
    long_ = np.concatenate(wet) if wet else long_[:0]
    print("short chords", len(short), "long chords over water", len(long_), flush=True)

    step_h = H[:-1]
    allc, allp = [], []
    for h in np.unique(H):
        m = H == h
        parts = [cell(X[m], Y[m]) * 8192 + (day[m] - DAY0)]
        for idx, stp in ((short[step_h[short] == h], STEP_KM), (long_[step_h[long_] == h], LONG_STEP_KM)):
            for s0 in range(0, len(idx), 50_000):
                _, i0, cx, cy = densify(idx[s0:s0 + 50_000], stp)
                parts.append(np.unique(cell(cx, cy) * 8192 + (day[i0] - DAY0)))
        k = np.unique(np.concatenate(parts))
        c, n = np.unique(k // 8192, return_counts=True)
        allc.append(c); allp.append(n.astype(np.int32))
    C = np.concatenate(allc); Pn = np.concatenate(allp)
    o = np.argsort(C, kind="stable")
    C, Pn = C[o], Pn[o]
    cells, first, hcount = np.unique(C, return_index=True, return_counts=True)
    passages = np.add.reduceat(Pn, first)
    np.savez(os.path.join(a.work, "cells.npz"), cell=cells, passages=passages.astype(np.int32), hulls=hcount.astype(np.int32), res=RES)
    print("cells", len(cells), "hulls>=2", int((hcount >= 2).sum()), "max passages", int(passages.max()), flush=True)


def cmd_lanes(a):
    from scipy import ndimage
    from skimage.morphology import skeletonize, remove_small_objects, remove_small_holes
    from skan import Skeleton, summarize
    import shapely
    from shapely.geometry import LineString, box

    d = np.load(os.path.join(a.work, "cells.npz"))
    cell, pas, hul = d["cell"], d["passages"], d["hulls"]
    row, col = cell // NC, cell % NC
    tile, pad = int(round(10 / RES)), int(round(0.3 / RES))
    feats = []
    for tr, tc in np.unique(np.stack([row // tile, col // tile], 1), axis=0):
        r0, c0 = tr * tile - pad, tc * tile - pad
        n = tile + 2 * pad
        m = (row >= r0) & (row < r0 + n) & (col >= c0) & (col < c0 + n)
        if m.sum() < 50:
            continue
        P = np.zeros((n, n), np.float32); Hh = np.zeros((n, n), np.float32)
        P[row[m] - r0, col[m] - c0] = pas[m]; Hh[row[m] - r0, col[m] - c0] = hul[m]
        S = ndimage.gaussian_filter(P, 2.5)
        ridge = S >= RIDGE_SHARE * ndimage.maximum_filter(S, 2 * RIDGE_CELLS + 1)
        mask = (ndimage.maximum_filter(Hh, 3) >= a.min_hulls) & (S >= 1.0) & ridge
        mask = remove_small_objects(ndimage.binary_closing(mask, iterations=2), max_size=40)
        mask = remove_small_holes(mask, max_size=200)
        if mask.sum() == 0:
            continue
        sk = skeletonize(mask)
        if sk.sum() < 5:
            continue
        S = Skeleton(sk)
        summ = summarize(S, separator="_")
        pmax = ndimage.maximum_filter(P, 5); hmax = ndimage.maximum_filter(Hh, 5)
        bp = {i: float(np.median(pmax[S.path_coordinates(i)[:, 0].astype(int), S.path_coordinates(i)[:, 1].astype(int)]))
              for i in summ.index}
        nodemax = {}
        for i, br in summ.iterrows():
            for nd in (br["node_id_src"], br["node_id_dst"]):
                nodemax[nd] = max(nodemax.get(nd, 0), bp[i])
        core = box(c0 + pad, r0 + pad, c0 + pad + tile, r0 + pad + tile)
        for i, br in summ.iterrows():
            pc = S.path_coordinates(i)
            if len(pc) < 2:
                continue
            rr, cc = pc[:, 0].astype(int), pc[:, 1].astype(int)
            lat0 = (r0 + pc[:, 0] + 0.5) * RES - 90
            km = br["branch_distance"] * RES * 111 * max(0.3, np.cos(np.radians(lat0.mean())))
            if br["branch_type"] in (0, 1) and km < 5.0:
                continue
            if br["branch_type"] == 1 and km < 25 and bp[i] < 0.3 * max(nodemax[br["node_id_src"]], nodemax[br["node_id_dst"]]):
                continue
            line = LineString(np.stack([c0 + pc[:, 1] + 0.5, r0 + pc[:, 0] + 0.5], 1)).intersection(core)
            if line.is_empty:
                continue
            p_med = float(np.median(pmax[rr, cc])); h_med = float(np.median(hmax[rr, cc]))
            for g in getattr(line, "geoms", [line]):
                if g.geom_type != "LineString" or g.length < 2:
                    continue
                xy = np.asarray(g.coords)
                if len(xy) >= 7:
                    k = np.ones(5) / 5
                    sm = np.stack([np.convolve(np.pad(xy[:, j], 2, mode="edge"), k, "valid") for j in (0, 1)], 1)
                    sm[0], sm[-1] = xy[0], xy[-1]
                    xy = sm
                gl = shapely.simplify(LineString(np.stack([xy[:, 0] * RES - 180, xy[:, 1] * RES - 90], 1)), 0.0015)
                feats.append({"type": "Feature", "properties": {"passages": int(p_med), "hulls": int(h_med), "km": round(float(km), 1)},
                              "geometry": {"type": "LineString", "coordinates": [[round(x, 5), round(y, 5)] for x, y in gl.coords]}})
    json.dump({"type": "FeatureCollection", "features": feats}, open(os.path.join(a.work, "lanes.geojson"), "w"))
    print("lanes", len(feats), "km", round(sum(f["properties"]["km"] for f in feats)), flush=True)


def cmd_export(a):
    g = json.load(open(os.path.join(a.work, "lanes.geojson")))
    near = NearLand(Land(a.mask))
    keep = []
    for f in g["features"]:
        if f["properties"]["passages"] < a.min_passages:
            continue
        span = coastal_span(f["geometry"]["coordinates"], near)
        if span is None:
            continue
        keep.append({"type": "Feature", "properties": {"passages": f["properties"]["passages"]},
                     "geometry": {"type": "LineString",
                                  "coordinates": [[round(x, 4), round(y, 4)] for x, y in span]}})
    keep.sort(key=lambda f: f["geometry"]["coordinates"][0])
    text = json.dumps({"type": "FeatureCollection", "features": keep}, separators=(",", ":"))
    with open(a.out, "wb") as fh:
        fh.write(gzip.compress(text.encode(), 9, mtime=0))
    print("exported", len(keep), "lanes,", sum(len(f["geometry"]["coordinates"]) for f in keep), "vertices,",
          os.path.getsize(a.out), "bytes ->", a.out, flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("step", choices=["load", "grid", "lanes", "export", "all"])
    ap.add_argument("--work", default=WORK)
    ap.add_argument("--tracks", help="track cache directory")
    ap.add_argument("--csv", help="extra fixes: imo,unix_seconds,lon,lat,speed_kn")
    ap.add_argument("--mask", default=os.path.join(ROOT, "data/osm_land_simplified.geojson.json.raster"))
    ap.add_argument("--min-hulls", type=int, default=3)
    ap.add_argument("--min-passages", type=int, default=10)
    ap.add_argument("--out", default=OUT)
    a = ap.parse_args()
    os.makedirs(a.work, exist_ok=True)
    steps = ["load", "grid", "lanes", "export"] if a.step == "all" else [a.step]
    for s in steps:
        globals()["cmd_" + s](a)


if __name__ == "__main__":
    main()
