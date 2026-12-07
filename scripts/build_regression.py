#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.10"
# dependencies = ["shapely>=2", "numpy"]
# ///
"""Build rust/tests/fixtures/regression-pairs.json from a sweep of a reference graph.

Every problem the sweep found becomes a cluster with a check that
`route_check.py score` can run against any graph:

    land      real-water crossings within 10 km of each other, checked in their bbox
    arc       penalty 8 strays more than 60 km from the penalty 1 route and is 2% longer
    endpoint  the line ends more than 1 km from a port's pin
    turn      a hairpin of 150 degrees or more, or a loop
    case:*    the named cases below, by port pair

    uv run scripts/route_check.py sweep http://localhost:3001 --arcs --out sweep-main.json --mask ...
    uv run scripts/build_regression.py sweep-main.json --reference "main 9803d8e"
"""
import argparse, collections, json, math, os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
from osm_water import hav  # noqa: E402

CORINTH = [22.97, 37.93]

CASES = [
    ("corinth-canal-big-ships", "Piraeus (Athens)", "Katakolon", {"type": "avoid", "point": CORINTH, "minKm": 3.0}),
    ("kanmon-strait-closed", "Hiroshima", "Shimonoseki", {"type": "length", "expectedKm": {"Hiroshima|Shimonoseki": 200}, "maxRatio": 1.3}),
    ("new-york-over-brooklyn", "Kings Wharf", "New York", "clean"),
    ("skjolden-corridor-over-mountains", "Skjolden", "Olden", "clean"),
    ("flam-corridor-over-land", "Ålesund", "Flåm", "clean"),
    ("dubrovnik-over-lapad", "Dubrovnik", "Kotor", "clean"),
    ("nagasaki-over-peninsula", "Busan", "Nagasaki", "clean"),
    ("icy-strait-juneau-long-way", "Icy Strait Point", "Juneau", {"type": "length", "expectedKm": {"Icy Strait Point|Juneau": 160}, "maxRatio": 1.3}),
    ("motril-never-reaches-port", "Motril", "Gibraltar", "endpoint:Motril"),
    ("bordeaux-stops-in-gironde", "Bilbao", "Bordeaux", "endpoint:Bordeaux"),
    ("mo-i-rana-47km-short", "Mo i Rana", "Leknes-Gravdal", "endpoint:Mo i Rana"),
    ("chacabuco-26km-short", "Puerto Montt", "Puerto Chacabuco", "endpoint:Puerto Chacabuco"),
    ("tracy-arm-short-and-over-land", "Tracy Arm Fjord", "Juneau", "clean"),
    ("limassol-hairpin", "Limassol", "Rhodes", "turn"),
    ("jacksonville-over-marsh", "Jacksonville", "Celebration Key", "clean"),
    ("mississippi-delta-marsh", "Cozumel", "New Orleans", "clean"),
    ("panama-scenic-spike", "Panama Canal", "Puntarenas", "turn"),
    ("florida-keys-cut", "Mobile", "Celebration Key", "clean"),
    ("ketchikan-off-pin", "Ketchikan", "Vancouver", "endpoint:Ketchikan"),
    ("fiordland-never-enters", "Dunedin", "Fiordland National Park", "endpoint:Fiordland National Park"),
    ("ok-dardanelles-marmara", "Kusadasi", "Istanbul", "clean"),
    ("ok-glacier-bay", "Skagway", "Glacier Bay", "clean"),
    ("ok-dateline-suva-apia", "Suva", "Apia", "clean"),
    ("ok-hellesylt-geiranger", "Hellesylt", "Geiranger", "clean"),
    ("juneau-skagway-short-way", "Juneau", "Skagway", {"type": "length", "expectedKm": {"Juneau|Skagway": 165}, "maxRatio": 1.3}),
    ("quebec-montreal-river", "Quebec City", "Montreal", "clean"),
]
PORT_CASES = ["Norfolk", "Sydney", "Saigon", "Port Canaveral", "Miami"]


def slug(s):
    return re.sub(r"[^a-z0-9]+", "-", s.lower()).strip("-")


def pair_entry(p):
    return {"key": f"{p['a']}|{p['b']}", "from": p["a"], "to": p["b"],
            "fromLatLon": [round(p["alat"], 5), round(p["alon"], 5)],
            "toLatLon": [round(p["blat"], 5), round(p["blon"], 5)], "itineraries": p["n"]}


def groups(points, km):
    """Union points closer than `km`; returns lists of indices."""
    parent = list(range(len(points)))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    cell = km / 111.0
    grid = collections.defaultdict(list)
    for i, (lon, lat) in enumerate(points):
        grid[(int(lon // cell), int(lat // cell))].append(i)
    for (gx, gy), members in grid.items():
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for j in grid.get((gx + dx, gy + dy), ()):
                    for i in members:
                        if i < j and hav(points[i], points[j]) <= km:
                            parent[find(i)] = find(j)
    out = collections.defaultdict(list)
    for i in range(len(points)):
        out[find(i)].append(i)
    return list(out.values())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("sweep")
    ap.add_argument("--pairs", default=os.path.join(ROOT, "rust/tests/fixtures/route-pairs.json"))
    ap.add_argument("--waterways", default=os.path.join(ROOT, "data/waterways.geojson"))
    ap.add_argument("--out", default=os.path.join(ROOT, "rust/tests/fixtures/regression-pairs.json"))
    ap.add_argument("--reference", default="")
    a = ap.parse_args()

    pairs = {f"{p['a']}|{p['b']}": p for p in json.load(open(a.pairs))}
    sweep = [r for r in json.load(open(a.sweep)) if "error" not in r]
    ports = {}
    for p in pairs.values():
        ports.setdefault(p["a"], [p["alon"], p["alat"]])
        ports.setdefault(p["b"], [p["blon"], p["blat"]])
    names = list(ports)

    def nearest(pt):
        return min(names, key=lambda n: hav(ports[n], pt))

    lines = [f["geometry"]["coordinates"] for f in json.load(open(a.waterways))["features"]]
    corridor_pts = [q for line in lines for q in line]

    def in_corridor(pt):
        return any(hav(q, pt) < 3.0 for q in corridor_pts if abs(q[1] - pt[1]) < 0.05)

    clusters, used = [], collections.Counter()

    def add(prefix, place, category, check, members, legs):
        base = f"{prefix}-{slug(place)}"
        used[base] += 1
        cid = base if used[base] == 1 else f"{base}-{used[base]}"
        clusters.append({"id": cid, "category": category, "location": place, "legs": legs,
                         "check": check, "pairs": [pair_entry(pairs[k]) for k in members]})

    def pick(rows, worst):
        ex = max(rows, key=lambda r: r["n"])["k"]
        wk = max(rows, key=worst)["k"]
        return [ex] if wk == ex else [ex, wk]

    hits = [(r, h) for r in sweep for h in r.get("hits", [])]
    for g in groups([[h["lon"], h["lat"]] for _, h in hits], 10.0):
        rows = {hits[i][0]["k"]: hits[i][0] for i in g}
        pts = [[hits[i][1]["lon"], hits[i][1]["lat"]] for i in g]
        lon0, lat0 = min(p[0] for p in pts), min(p[1] for p in pts)
        lon1, lat1 = max(p[0] for p in pts), max(p[1] for p in pts)
        center = [(lon0 + lon1) / 2, (lat0 + lat1) / 2]
        near_end = sum(
            min(hav(pt, [pairs[k]["alon"], pairs[k]["alat"]]), hav(pt, [pairs[k]["blon"], pairs[k]["blat"]])) < 3.0
            for pt, k in zip(pts, (hits[i][0]["k"] for i in g))
        )
        category = ("port-approach" if near_end * 2 >= len(g)
                    else "corridor" if in_corridor(center) else "mid-route")
        km_at = {hits[i][0]["k"]: hits[i][1]["km"] for i in g}
        members = pick(list(rows.values()), lambda r: km_at[r["k"]])
        bbox = [round(lon0 - 0.05, 3), round(lat0 - 0.05, 3), round(lon1 + 0.05, 3), round(lat1 + 0.05, 3)]
        add("land", nearest(center), category, {"type": "land", "bbox": bbox}, members, sum(r["n"] for r in rows.values()))

    arcs = [r for r in sweep if r.get("arc")]
    for g in groups([r["devAt"] for r in arcs], 50.0):
        rows = [arcs[i] for i in g]
        add("arc", nearest(rows[0]["devAt"]), "arc", {"type": "arc", "maxDeviationKm": 60.0},
            pick(rows, lambda r: r["devKm"]), sum(r["n"] for r in rows))

    far = collections.defaultdict(list)
    for r in sweep:
        a_, b_ = r["k"].split("|")
        if r["startOffKm"] > 1.0:
            far[a_].append(r)
        if r["endOffKm"] > 1.0:
            far[b_].append(r)
    for port, rows in far.items():
        add("endpoint", port, "endpoint", {"type": "endpoint", "port": port, "maxKm": 1.0},
            pick(rows, lambda r: max(r["startOffKm"], r["endOffKm"])), sum(r["n"] for r in rows))

    turns = [r for r in sweep if (r["turn"] >= 150 and r.get("turnAt")) or r["loopKm"] > 5.0]
    for g in groups([r["turnAt"] or [pairs[r["k"]]["alon"], pairs[r["k"]]["alat"]] for r in turns], 10.0):
        rows = [turns[i] for i in g]
        at = rows[0]["turnAt"] or [pairs[rows[0]["k"]]["alon"], pairs[rows[0]["k"]]["alat"]]
        add("turn", nearest(at), "turn", {"type": "turn", "maxAngle": 150, "minLegKm": 2.0, "loopMaxKm": 5.0},
            pick(rows, lambda r: r["turn"]), sum(r["n"] for r in rows))

    def find_pair(frm, to):
        for k in (f"{frm}|{to}", f"{to}|{frm}"):
            if k in pairs:
                return k
        if frm in ports and to in ports:
            pairs[f"{frm}|{to}"] = {"a": frm, "b": to, "alon": ports[frm][0], "alat": ports[frm][1],
                                    "blon": ports[to][0], "blat": ports[to][1], "n": 0}
            return f"{frm}|{to}"
        return None

    missing = []
    for cid, frm, to, kind in CASES:
        k = find_pair(frm, to)
        if not k:
            missing.append(f"{frm}|{to}")
            continue
        if kind == "clean":
            check = {"type": "clean", "maxEndKm": 1.0}
        elif kind == "turn":
            check = {"type": "turn", "maxAngle": 150, "minLegKm": 2.0, "loopMaxKm": 5.0}
        elif isinstance(kind, str) and kind.startswith("endpoint:"):
            check = {"type": "endpoint", "port": kind.split(":", 1)[1], "maxKm": 1.0}
        else:
            check = dict(kind)
            if check["type"] == "length":
                check["expectedKm"] = {k: v for v in check["expectedKm"].values()}
        clusters.append({"id": f"case:{cid}", "category": "case", "location": f"{frm} - {to}",
                         "legs": pairs[k]["n"], "check": check, "pairs": [pair_entry(pairs[k])]})
    for name in PORT_CASES:
        rows = [p for k, p in pairs.items() if name in p["a"] or name in p["b"]]
        if not rows:
            missing.append(name)
            continue
        top = max(rows, key=lambda p: p["n"])
        clusters.append({"id": f"case:port-{slug(name)}", "category": "case", "location": name, "legs": top["n"],
                         "check": {"type": "clean", "maxEndKm": 1.0}, "pairs": [pair_entry(top)]})

    out = {"reference": a.reference, "pairs": len(pairs), "clusters": clusters}
    with open(a.out, "w") as fh:
        json.dump(out, fh, ensure_ascii=False, indent=1)
        fh.write("\n")
    cats = collections.Counter(c["category"] for c in clusters)
    print(f"{len(clusters)} clusters -> {a.out}: " + ", ".join(f"{k} {v}" for k, v in sorted(cats.items())))
    if missing:
        print("no pair for: " + ", ".join(missing), file=sys.stderr)


if __name__ == "__main__":
    main()
