# /// script
# dependencies = ["matplotlib", "pyproj", "shapely"]
# ///
"""Draw docs/images/routes.png: Marlin routes on a Natural Earth land outline.

Fetch the routes from a running server, one file per pair:

    curl -o routes/southampton-newyork.json \
      "http://localhost:3001/route?from=-1.40006,50.8911&to=-73.9986,40.7664&geometry=final&penalty=8"
    curl -o routes/barcelona-singapore.json \
      "http://localhost:3001/route?from=2.17252,41.3499&to=103.859,1.26641&geometry=final&penalty=8"
    curl -o routes/miami-losangeles.json \
      "http://localhost:3001/route?from=-80.174,25.7789&to=-118.187,33.7501&geometry=final&penalty=8"

Then, with ne_50m_land.geojson from github.com/nvkelso/natural-earth-vector:

    uv run scripts/readme_map.py ne_50m_land.geojson routes docs/images/routes.png
"""
import json
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import PathPatch
from matplotlib.path import Path
from pyproj import Transformer
from shapely.geometry import box, shape

land_path, routes_dir, out_png = sys.argv[1:4]
out_svg = sys.argv[4] if len(sys.argv) > 4 else None

BRAND = "#0d5bbd"
DOT = "#0a2540"
SEA = "#eef4fb"
LAND = "#ffffff"
COAST = "#c9d6e3"
LABEL = "#33475b"

ROUTES = [
    ("southampton-newyork", "Southampton", "New York"),
    ("barcelona-singapore", "Barcelona", "Singapore"),
    ("miami-losangeles", "Miami", "Los Angeles"),
]
# label offsets in points, (dx, dy, ha)
LABELS = {
    "Southampton": (6, 6, "left"),
    "New York": (-7, 5, "right"),
    "Barcelona": (-7, 7, "right"),
    "Singapore": (-7, -12, "right"),
    "Miami": (7, 2, "left"),
    "Los Angeles": (7, 4, "left"),
}
NOTES = [("Suez Canal", 32.4, 30.4, 10, -2, "left"), ("Panama Canal", -79.9, 9.2, 8, -10, "left")]

W, S, E, N = -126.0, -6.0, 110.0, 63.0
tr = Transformer.from_crs("EPSG:4326", "+proj=natearth +lon_0=-8", always_xy=True)


def proj(coords):
    xs, ys = tr.transform([c[0] for c in coords], [c[1] for c in coords])
    return list(zip(xs, ys))


(x0, _), (x1, _) = proj([(W, 0), (E, 0)])
(_, y0), (_, y1) = proj([(0, S), (0, N)])
fig = plt.figure(figsize=(12, 12 * (y1 - y0) / (x1 - x0)), dpi=200)
ax = fig.add_axes([0, 0, 1, 1])
ax.set_axis_off()
fig.patch.set_facecolor(SEA)
ax.set_facecolor(SEA)

clip = box(W - 30, S - 30, E + 30, N + 30)
land = json.load(open(land_path))
for feat in land["features"]:
    geom = shape(feat["geometry"]).intersection(clip)
    if geom.is_empty:
        continue
    polys = getattr(geom, "geoms", [geom])
    for poly in polys:
        if poly.geom_type != "Polygon":
            continue
        verts, codes = [], []
        for ring in [poly.exterior, *poly.interiors]:
            pts = proj(list(ring.coords))
            verts += pts
            codes += [Path.MOVETO] + [Path.LINETO] * (len(pts) - 2) + [Path.CLOSEPOLY]
        ax.add_patch(PathPatch(Path(verts, codes), facecolor=LAND, edgecolor=COAST, linewidth=0.5))

ends = {}
for name, a, b in ROUTES:
    fc = json.load(open(f"{routes_dir}/{name}.json"))
    coords = fc["features"][0]["geometry"]["coordinates"]
    pts = proj(coords)
    xs, ys = zip(*pts)
    ax.plot(xs, ys, color="white", linewidth=4.2, solid_capstyle="round", solid_joinstyle="round", zorder=3)
    ax.plot(xs, ys, color=BRAND, linewidth=2.0, solid_capstyle="round", solid_joinstyle="round", zorder=4)
    ends[a], ends[b] = pts[0], pts[-1]

for label, (x, y) in ends.items():
    ax.plot(x, y, "o", markersize=6.5, markerfacecolor=DOT, markeredgecolor="white", markeredgewidth=1.6, zorder=5)
    dx, dy, ha = LABELS[label]
    ax.annotate(label, (x, y), xytext=(dx, dy), textcoords="offset points", ha=ha, va="center",
                fontsize=9.5, color=LABEL, fontweight="semibold", zorder=6)

for text, lon, lat, dx, dy, ha in NOTES:
    (x, y), = proj([(lon, lat)])
    ax.annotate(text, (x, y), xytext=(dx, dy), textcoords="offset points", ha=ha, va="center",
                fontsize=8, color=BRAND, fontstyle="italic", zorder=6)

ax.set_xlim(x0, x1)
ax.set_ylim(y0, y1)
ax.set_aspect("equal")

fig.savefig(out_png, facecolor=SEA, dpi=200)
if out_svg:
    fig.savefig(out_svg, facecolor=SEA)
print("wrote", out_png, out_svg or "")
