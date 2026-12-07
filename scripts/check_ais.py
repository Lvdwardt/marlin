#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy", "scipy"]
# ///
"""How far Marlin's routes stray from where cruise ships actually sail (AIS).

Reference: the 0.004 deg grid of moving cruise-ship fixes and water-only chords that
`scripts/ais_lanes.py grid` writes (`data/.cache/ais/cells.npz`). A lane cell is one at
least --min-hulls different hulls crossed. Each route is sampled every --step-km; per
sample, the distance to the nearest lane cell.

- coveredShare: share of the route within --cover-km of a lane cell. Further out the AIS
  says nothing (no fleet traffic there), so those samples are neither on nor off.
- offShare / offKm: covered length more than --off-km from a lane.
- maxDevKm / p95DevKm: largest and 95th-percentile covered deviation.

The first and last --port-km are skipped: berth manoeuvring is below the 4 kn fix filter.
A pair passes when maxDevKm <= --max-dev-km and, with --ais-ref, lengthRatio <= --max-ratio.

--pairs takes a regression file (clusters of pairs, the default) or a sweep pairs list
(`rust/tests/fixtures/route-pairs.json`), where every pair is its own cluster.

    uv run scripts/check_ais.py http://localhost:3001
    uv run scripts/check_ais.py http://localhost:3001 --pairs rust/tests/fixtures/ais-pairs.json
    uv run scripts/check_ais.py http://localhost:3001 --pairs rust/tests/fixtures/route-pairs.json --fail-only --json out.json
"""
import argparse, concurrent.futures as cf, json, math, os, urllib.request

import numpy as np
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
R = 6371.0
USER_AGENT = "marlin-route-check"


def hav(p, q):
    la1, la2 = math.radians(p[1]), math.radians(q[1])
    h = math.sin((la2 - la1) / 2) ** 2 + math.cos(la1) * math.cos(la2) * math.sin(math.radians(q[0] - p[0]) / 2) ** 2
    return 2 * R * math.asin(min(1.0, math.sqrt(h)))


def xyz(lat, lon):
    return np.stack([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)], 1)


def load_clusters(path):
    raw = json.load(open(path))
    if isinstance(raw, dict):
        return raw["clusters"]
    return [{"id": f"{p['a']}|{p['b']}", "legs": p.get("n", 0),
             "pairs": [{"key": f"{p['a']}|{p['b']}", "fromLatLon": [p["alat"], p["alon"]], "toLatLon": [p["blat"], p["blon"]]}]}
            for p in raw]


def route(base, p, penalty):
    body = json.dumps({"ports": [[p["fromLatLon"][1], p["fromLatLon"][0]], [p["toLatLon"][1], p["toLatLon"][0]]],
                       "penalty": penalty}).encode()
    req = urllib.request.Request(base + "/route/multi", data=body,
                                 headers={"Content-Type": "application/json", "User-Agent": USER_AGENT})
    try:
        with urllib.request.urlopen(req, timeout=300) as r:
            j = json.load(r)
    except Exception as e:
        return None, repr(e)
    if "error" in j:
        return None, j["error"]
    f = {x["properties"]["name"]: x for x in j["features"]}
    c = f["final"]["geometry"]["coordinates"]
    return (c, None) if len(c) >= 2 else (None, "degenerate geometry")


class Lanes:
    def __init__(self, path, min_hulls):
        d = np.load(path)
        res = float(d["res"])
        nc = int(round(360 / res))
        cell = d["cell"][d["hulls"] >= min_hulls]
        self.tree = cKDTree(xyz(np.radians((cell // nc + 0.5) * res - 90), np.radians((cell % nc + 0.5) * res - 180)))

    def measure(self, c, a):
        lon, lat, dist, total = sample(c, a.step_km)
        dq, _ = self.tree.query(xyz(np.radians(lat), np.radians(lon)), distance_upper_bound=2 * math.sin(a.cover_km / R / 2))
        km = np.where(np.isfinite(dq), 2 * R * np.arcsin(np.minimum(dq, 2) / 2), np.inf)
        inner = (dist >= a.port_km) & (dist <= total - a.port_km)
        cov = inner & np.isfinite(km)
        w = np.gradient(dist) if len(dist) > 1 else np.ones(1)
        cov_len = w[cov].sum()
        off = cov & (km > a.off_km)
        m = {"lengthKm": round(total, 1), "coveredShare": round(float(cov_len / (w[inner].sum() or 1.0)), 3)}
        if cov.any():
            j = int(np.argmax(np.where(cov, km, -1)))
            kc = km[cov]
            m.update(offKm=round(float(w[off].sum()), 1), offShare=round(float(w[off].sum() / max(cov_len, 1e-9)), 3),
                     maxDevKm=round(float(kc.max()), 2), p95DevKm=round(float(np.percentile(kc, 95)), 2),
                     maxAt=[round(float(lat[j]), 4), round(float(lon[j]), 4)])
        else:
            m.update(offKm=0.0, offShare=0.0, maxDevKm=None, p95DevKm=None, maxAt=None)
        return m


def sample(c, step_km):
    lons, lats, dist, run = [], [], [], 0.0
    for p, q in zip(c, c[1:]):
        dd = hav(p, q)
        dx = q[0] - p[0]
        if abs(dx) > 180:
            dx -= math.copysign(360, dx)
        n = max(1, int(math.ceil(dd / step_km)))
        t = np.arange(n) / n
        lons.append(p[0] + t * dx); lats.append(p[1] + t * (q[1] - p[1])); dist.append(run + t * dd)
        run += dd
    lons.append([c[-1][0]]); lats.append([c[-1][1]]); dist.append([run])
    return ((np.concatenate(lons) + 180) % 360) - 180, np.concatenate(lats), np.concatenate(dist), run


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("base")
    ap.add_argument("--penalty", type=float, default=8)
    ap.add_argument("--only", help="comma-separated cluster ids")
    ap.add_argument("--json", help="write per-pair results here")
    ap.add_argument("--fail-only", action="store_true")
    ap.add_argument("--pairs", default=os.path.join(ROOT, "rust/tests/fixtures/regression-pairs.json"))
    ap.add_argument("--cells", default=os.path.join(ROOT, "data/.cache/ais/cells.npz"))
    ap.add_argument("--min-hulls", type=int, default=2)
    ap.add_argument("--off-km", type=float, default=2.0)
    ap.add_argument("--cover-km", type=float, default=25.0)
    ap.add_argument("--max-dev-km", type=float, default=5.0)
    ap.add_argument("--port-km", type=float, default=3.0)
    ap.add_argument("--step-km", type=float, default=0.25)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--ais-ref", help="base URL of a router that follows the AIS cells; adds lengthRatio = route length / its length")
    ap.add_argument("--max-ratio", type=float, default=1.15)
    a = ap.parse_args()
    base = a.base.rstrip("/")
    lanes = Lanes(a.cells, a.min_hulls)

    def evaluate(p):
        c, err = route(base, p, a.penalty)
        if err:
            return {"pair": p["key"], "error": err, "pass": False}
        m = {"pair": p["key"], **lanes.measure(c, a)}
        m["pass"] = m["maxDevKm"] is None or m["maxDevKm"] <= a.max_dev_km
        if a.ais_ref:
            rc, _ = route(a.ais_ref.rstrip("/"), p, a.penalty)
            if rc:
                m["lengthRatio"] = round(m["lengthKm"] / max(sum(hav(x, y) for x, y in zip(rc, rc[1:])), 0.1), 2)
                m["pass"] = m["pass"] and m["lengthRatio"] <= a.max_ratio
        return m

    clusters = load_clusters(a.pairs)
    todo = [cl for cl in clusters if not a.only or cl["id"] in a.only.split(",")]
    jobs = [(cl, p) for cl in todo for p in cl["pairs"]]
    with cf.ThreadPoolExecutor(a.workers) as ex:
        res = list(ex.map(lambda j: evaluate(j[1]), jobs))
    by = {}
    for (cl, _), r in zip(jobs, res):
        by.setdefault(cl["id"], []).append(r)

    npass = nfail = legs_ok = legs_bad = 0
    for cl in todo:
        rs = by[cl["id"]]
        ok = all(r["pass"] for r in rs)
        npass += ok
        nfail += not ok
        if ok:
            legs_ok += cl.get("legs", 0)
        else:
            legs_bad += cl.get("legs", 0)
        if a.fail_only and ok:
            continue
        parts = []
        for r in rs:
            if "error" in r:
                parts.append(f"{r['pair']}: ERROR {r['error']}")
                continue
            met = f"cov={r['coveredShare']} off={r['offShare']} ({r['offKm']} km) maxDev={r['maxDevKm']} p95={r['p95DevKm']}"
            if "lengthRatio" in r:
                met += f" ratio={r['lengthRatio']}"
            if r["maxAt"] and not r["pass"]:
                met += f" at={r['maxAt'][0]},{r['maxAt'][1]}"
            parts.append(f"{r['pair']}: {met}")
        print(f"{'PASS' if ok else 'FAIL':4} {cl['id']:<52} legs={cl.get('legs', 0):<5} " + " | ".join(parts))

    ok_rs = [r for rs in by.values() for r in rs if "error" not in r]
    cov_len = sum(r["lengthKm"] * r["coveredShare"] for r in ok_rs)
    off_len = sum(r["offKm"] for r in ok_rs)
    devs = [r["maxDevKm"] for r in ok_rs if r["maxDevKm"] is not None]
    print(f"\n{npass} pass, {nfail} fail (maxDev <= {a.max_dev_km} km). Legs in passing clusters: {legs_ok}; failing: {legs_bad}")
    print(f"pairs {len(ok_rs)}, errors {len(res) - len(ok_rs)}, covered {cov_len:.0f} km of {sum(r['lengthKm'] for r in ok_rs):.0f} km, "
          f"off-lane (> {a.off_km} km) {off_len:.0f} km = {off_len / max(cov_len, 1):.1%} of covered; median pair offShare "
          f"{np.median([r['offShare'] for r in ok_rs]):.3f}, median maxDev {np.median(devs) if devs else float('nan'):.2f} km, "
          f"p95 maxDev {np.percentile(devs, 95) if devs else float('nan'):.2f} km")
    if a.json:
        json.dump(by, open(a.json, "w"), indent=1)


if __name__ == "__main__":
    main()
