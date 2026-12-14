# 🌊 Marlin

Generates realistic-looking maritime routes between any two ports on Earth for display on maps. Routes avoid land, traverse canals (Suez, Panama), and produce smooth, map-ready GeoJSON polylines.

## Prerequisites

### Land Data

The routing graph is built from land polygon data. You need to download land data before generating the graph:

**Recommended: OSM Land Polygons (high fidelity, ~313MB)**

```bash
# Download from OpenStreetMap
curl -L "https://osmdata.openstreetmap.de/download/simplified-land-polygons-complete-3857.zip" -o /tmp/land.zip

# Or generate the GeoJSON from Natural Earth (smaller, ~17MB, lower resolution):
# Download ne_10m_land from https://www.naturalearthdata.com/downloads/10m-physical-vectors/
```

Place the GeoJSON file as `data/osm_land_simplified.geojson.json` (preferred) or `data/ne_10m_land.geojson.json` (fallback).

The server will automatically use the OSM file if present, falling back to Natural Earth.

**Full-detail coastline near ports.** The simplified polygons fill dock basins
and drop moles and islets. `build-detail` cuts the full-detail
`land-polygons-split-4326` shapefile down to cells within 20km of a port in
`rust/tests/fixtures/ports.json`, 5km of a corridor or canal and 2km of an AIS
lane. Outside those cells it keeps the convex hull of every islet under 0.05°
that the simplified set drops and that lies more than 0.1km off it. It writes
`data/land-detail.bin` (about 235MB). When that file sits next to the land file,
every exact land test answers from it inside those cells and adds the islets
everywhere else; the raster stays on the simplified set. Rebuild it after the
port fixture, the corridors or the lanes change.

```bash
curl -L https://osmdata.openstreetmap.de/download/land-polygons-split-4326.zip -o /tmp/split.zip
unzip -q /tmp/split.zip -d /tmp
cd rust && ./target/release/marlin build-detail /tmp/land-polygons-split-4326/land_polygons.shp ../data
```

The land raster is cached next to the land file, or in `MARLIN_CACHE_DIR` (the
system temp dir by default) when that directory is read-only. `marlin warm
[data-dir]` builds the cache ahead of serving; the Docker image runs it at build
time.

## Quick Start

```bash
# Build (requires Rust)
cd rust && cargo build --release

# Generate the routing graph (one-time, ~5 min for depth 16)
./target/release/marlin generate 16 ../data

# Start the server
./target/release/marlin serve ../data
```

Open http://localhost:3001/viewer to visualize routes.

## API

### `GET /route?from=lon,lat&to=lon,lat`

Find a route between two points. Optional `penalty` (default 5.0) is the cost
multiplier for edges in the tightest coastal cells (depth ratio above 0.9);
higher values keep routes off the coast in narrow water without pushing them
offshore around every headland.

```bash
curl "http://localhost:3001/route?from=-1.4,50.9&to=2.17,41.38&penalty=8"
```

Returns GeoJSON FeatureCollection with `raw`, `los` (line-of-sight simplified), and `final` (smoothed) paths.
`distanceKm` is the geodesic length of the `final` line.

Pass `geometry=final` to get only the `final` feature, carrying the summary
properties. `geometry=all` (the default) keeps the three-feature response.

### `POST /route/multi`

Multi-leg route (cruise itinerary).

```bash
curl -X POST http://localhost:3001/route/multi \
  -H "Content-Type: application/json" \
  -d '{"ports": [[-1.4, 50.9], [2.17, 41.38], [12.5, 41.9]], "penalty": 8}'
```

Takes `"geometry": "final"` the same way.

Requests run in parallel on a pool of routers, one per thread. `MARLIN_ROUTERS`
sets the pool size (default: CPU count, at most 4); each router holds 16
bytes of scratch per graph node, about 120MB on the depth-16 graph.

## Waterway corridors

OSM land polygons are derived from the coastline, and the simplified set this
uses also closes estuaries and harbours. Ports above that line have no water
anywhere near them at any graph resolution: Hamburg on the Elbe, Manaus 1,000km
up the Amazon, Sydney inside its own harbour.

`data/waterways.geojson` lists those channels as LineStrings. The classifier
paints each one into the land raster as water before the quadtree is built, so
ordinary cells form along it and the graph builder wires them up like any other
coastal water.

The raster carves `halfWidthKm` + 1.1km so a cell straddling the bank still
counts as water. That band is wider than the channel, so the graph also lays a
chain of nodes 0.5km apart down each centreline, linked to clear cells within
3km. Cells that are only water because of the carve get the deepest depth and
pay the full coastal penalty, so routes take the chain. Graph edges and drawn
lines (simplification, smoothing, port links) count corridor water only within
`halfWidthKm`, and at most 150m of the centreline, so a cell-to-cell edge
cannot cut a bend.

That only applies where the land polygons fill the channel, as they do a river.
A stretch of corridor whose centreline is water in the full-detail coastline (a
fjord, strait or harbour) is carved into the raster so cells form, but points,
edges and drawn lines there follow the coastline itself.

```json
{"type": "Feature",
 "properties": {"name": "Hamburg — Elbe", "port": "Hamburg", "halfWidthKm": 1.2},
 "geometry": {"type": "LineString", "coordinates": [[10.005, 53.539], ...]}}
```

Every corridor follows real water. `scripts/trace-corridor.py` draws each one
through the OSM water polygons (the `water` layer of the OpenFreeMap vector
tiles: sea from the coastline plus every river, lake and dock), holding
mid-channel, from the port pin to the corridor's seaward end. Downloads are
cached in `data/.cache/` (gitignored), and the scripts declare their own
dependencies, so they run with [uv](https://docs.astral.sh/uv/) and nothing else:

```bash
uv run scripts/trace-corridor.py "Flåm channel"           # redraw one corridor
uv run scripts/trace-corridor.py --all                    # redraw every curated corridor
uv run scripts/trace-corridor.py --add "Bordeaux - Garonne and Gironde" Bordeaux -1.25,45.63
uv run scripts/build-waterways.py                         # splice curated corridors into waterways.geojson
```

Where the shortest water path picks the wrong channel, give the feature a
`via` list of `[lon, lat]` points (Quebec City takes the south channel past
Île d'Orléans this way) and trace it again.

Fjords and straits the raster cannot see can also be found against the exact
land geometry, which writes `data/waterways-channels.geojson`:

```bash
cd rust && cargo run --release -- find-channels
```

`build-waterways.py` merges three sources, in precedence order:

| File | Source | Wins over |
|---|---|---|
| `waterways-manual.geojson` | curated, traced | everything |
| `waterways-channels.geojson` | `find-channels`, traced | generated |
| `waterways.geojson` | generated output | — |

By default it only re-splices the first two into `waterways.geojson` and keeps
the generated corridors, so a curated edit needs no downloads. After the port
fixture changes, regenerate the port corridors too:

```bash
cd rust && cargo build --release && cd ..
uv run scripts/build-waterways.py --regenerate
```

That builds a corridor-free land raster with the router (`marlin generate 1`)
and fetches the Natural Earth river centerlines, both once, into `data/.cache/`.

Every run then checks each corridor against the OSM water and fails if its
centreline crosses more than 0.3 km of land (the first 0.6 km from the pin is
ignored, berths sit on the quay). A lock or dam the water polygons stop at can
raise its own limit with a `landOkKm` property. The same check runs in CI as
`scripts/test_waterways.py`. Never edit `waterways.geojson` by hand; it is
overwritten. Changing it invalidates the cached raster automatically, and a
push to main that touches `data/` regenerates the graph.

## AIS shipping lanes

The shortest water path is often not the one ships take: inside passage
fjords, Bahamas banks, harbour approaches. `data/ais-lanes.geojson.gz` holds
the lanes cruise ships actually sail, built from AIS
fixes of about 200 cruise ships by `scripts/ais_lanes.py`:

```bash
uv run scripts/ais_lanes.py all --tracks /path/to/track-cache
# or from a CSV of imo,unix_seconds,lon,lat,speed_kn rows
uv run scripts/ais_lanes.py all --csv ais_track_days.csv
```

It grids fixes at 0.004°, counts passages and distinct hulls per cell, keeps
the ridge of each traffic band and traces it into LineStrings. Each lane keeps
its `passages`. `export` also writes only the coastal stretches: geometry
further than a 0.25° tile from land never reaches the graph, so it is not
stored. Work files land in `data/.cache/ais`.

The graph builder keeps lanes with at least 10 passages, and only where land
lies within about 25km. Open sea stays on great circles. Lane nodes sit 1km
apart, each segment passes the exact land test, and each node links to clear
cells within 2km. Graph edges within 1km of a lane cost 0.8 of their length,
and lane edges cost 0.7 at query time (`LANE_COST`), so a route follows a lane
where one exists. Line-of-sight and Douglas-Peucker may only drop a lane node
when the new chord stays within 0.3km of it. `build-detail` gives every lane
2km of full-detail land on each side.

`scripts/check_ais.py` scores routes against the traffic grid: the share of
the line more than 2km from any cell two hulls used, and the worst deviation.
A pair passes at 5km or less. With `--ais-ref` it also compares the length
against a reference router.

```bash
uv run scripts/check_ais.py http://localhost:3001 --pairs rust/tests/fixtures/ais-pairs.json
```

## Testing

Unit tests run with no data:

```bash
cd rust && cargo test
```

The corridor check fetches OSM water tiles on first run:

```bash
uv run --with pytest --with shapely --with numpy --with scipy --with scikit-image \
  --with pillow --with mapbox-vector-tile pytest scripts
```

The port audit needs the full graph and land data, so it is behind `--ignored`:

```bash
cd rust && cargo test --release -- --ignored
```

It checks every port in `rust/tests/fixtures/ports.json` (exported from the
cruisello database by `scripts/export-ports.sh`):

| Test | Asserts |
|---|---|
| `every_port_has_a_clear_connector` | the port attaches to the graph over open water, so the drawn line reaches the pin |
| `every_port_snaps_within_budget` | the attach point is within 100m of the port |
| `no_port_sits_beside_stranded_water` | no port has closer water in a component the router never indexes |
| `raster_cannot_see_the_bosphorus` | pins the raster blind spot the exact test exists to cover |
| `no_port_snap_regressed_against_baseline` | no port got worse than `tests/fixtures/snap-baseline.json` |
| `is_land_precise_matches_known_geography` | the exact land test resolves the Bosphorus, Dardanelles and fjords |

`every_port_has_a_port_node` also runs in the graph workflow: a port the graph
could not link fails the regeneration.

### Route regression check

`rust/tests/fixtures/route-pairs.json` holds every back-to-back port pair in
real itineraries, exported read-only from the cruisello database, and
`regression-pairs.json` the problems a sweep of main (9803d8e) found among
them, clustered, plus named cases. `scripts/route_check.py` judges routes
against real OSM water: a land check fails on any dry stretch of 0.1km or more
that is not a berth of up to 0.5km at either end. An arc fails when the
penalty 8 line strays over 60km from the penalty 1 line and is over 2% longer.

```bash
uv run scripts/route_check.py score http://localhost:3001          # PASS/FAIL per cluster
uv run scripts/route_check.py sweep http://localhost:3001 --arcs \
  --mask ../data/osm_land_simplified.geojson.json.raster --out sweep.json
uv run scripts/build_regression.py sweep.json --reference "main 9803d8e"
```

For a ranked report instead of a pass/fail:

```bash
cd rust && cargo run --release -- audit
# --write-baseline freezes the current result as the regression baseline
```

## Architecture

```
┌─────────────────────────────────────────────┐
│  GeoJSON land polygons (OSM / NE)           │
│  + waterways.geojson corridors carved in    │
│  ↓                                          │
│  Quadtree subdivision (adaptive depth 16)   │
│  ↓                                          │
│  Coarsening (merge open-ocean cells)        │
│  ↓                                          │
│  Adjacency graph (CSR format)               │
│  + Canal waypoints (Suez, Panama)           │
│  + One node per port, linked over open water│
│  ↓                                          │
│  A* pathfinding + coastal penalty           │
│  ↓                                          │
│  Line-of-sight simplification               │
│  ↓                                          │
│  Chaikin smoothing (land-constrained)       │
└─────────────────────────────────────────────┘
```

**Key optimizations:**
- **CSR graph** — cache-friendly edge traversal
- **R-tree spatial index** — O(log n) nearest-node lookup
- **Connected components** — always route on the main ocean graph
- **Lazy raster cache** — `is_land()` becomes O(1) after first query per cell
- **Douglas-Peucker compression** — reduces raw A* paths by 50%+
- **Segmented bbox rejection** — skips open-ocean LOS checks entirely
- **Canal injection** — manual waypoints for the Suez and Panama canals
- **Port nodes** — every port is a graph node, so routes start at the berth
- **Exact land test below 2.2km** — the quadtree uses ring geometry, not the
  raster, once cells are smaller than a raster cell; that is what resolves the
  Bosphorus and the Norwegian fjords
- **Exact segment test** — graph edges, port links, bridges, simplification and
  smoothing test each segment against the ring edges, so an island or mole
  narrower than a raster cell still blocks it. A port link may leave the quay
  over up to 1km of land, and each km of it costs 10km, so the router picks the
  link that crosses the least. A port within 1.5km of a canal waypoint links to
  it whatever the land data says, since lock chambers are land in the polygons
- **Stranded ports** — piers in the full-detail coastline can cut a harbour
  basin or river mouth off the main graph. A port whose node lands in such a
  component gets the shortest clear link from it to the main graph within 5km,
  or else one that hops at most 0.5km of land at the quay rate

## Performance

Depth 16 graph (~5.3M nodes, ~8.1M edges):

| Route | Time |
|-------|------|
| Southampton → Barcelona | ~30ms |
| Marseille → Shanghai (via Suez) | ~500ms |
| Miami → Nassau | ~1ms |

## Docker

```bash
# Build image (generates graph during build)
docker build -t marlin .

# Run
docker run -p 3001:3001 marlin
```

> **Note:** The build downloads OSM land polygons (~873MB) and generates the routing graph during the image build. If you have `data/osm_land_simplified.geojson.json` locally, it'll use that instead (faster rebuild).

## License

MIT
