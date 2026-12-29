# Marlin

Realistic sea routes between any two points on Earth, as GeoJSON you can draw on a map.

[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)
[![Build](https://github.com/Lvdwardt/marlin/actions/workflows/docker.yml/badge.svg)](https://github.com/Lvdwardt/marlin/actions/workflows/docker.yml)
[![Rust 1.95+](https://img.shields.io/badge/rust-1.95%2B-orange.svg)](rust/Cargo.toml)

![Marlin routes: Southampton to New York, Barcelona to Singapore through the Suez Canal, Miami to Los Angeles through the Panama Canal](docs/images/routes.png)

<sub>Three routes from the current graph at penalty 8: Southampton to New York (5,789 km), Barcelona to Singapore through Suez (12,468 km) and Miami to Los Angeles through Panama (8,045 km). Routes © OpenStreetMap contributors. Land outline: Natural Earth.</sub>

Marlin is a maritime router written in Rust. Give it two coordinates and it returns a line that stays off land, takes the Suez and Panama canals, follows the lanes cruise ships actually sail, reaches up rivers and fjords to the berth, and is smooth enough to draw as is. It is built for maps, not navigation.

## Used by

Marlin powers the cruise route maps on [Cruisello](https://cruisello.com), a cruise price comparison site. Every itinerary map there is a Marlin route.

[![A seven-night Caribbean itinerary on Cruisello: Port Canaveral, Costa Maya, Roatan, Cozumel and Great Stirrup Cay](docs/images/cruisello-route-map.png)](https://cruisello.com/cruises/cobalt-shallows-roatan-cozumel-costa-maya~NCL-EPIC-20270131-7)

<sub>A Norwegian Epic itinerary on [cruisello.com](https://cruisello.com/cruises/cobalt-shallows-roatan-cozumel-costa-maya~NCL-EPIC-20270131-7). Map data © OpenStreetMap contributors.</sub>

Using Marlin somewhere? Open an issue or a PR and add it here.

## Quick start

You need about 3 GB of free memory. The server holds the whole graph in RAM.

### Docker

```bash
docker run --rm -p 3001:3001 ghcr.io/lvdwardt/marlin:latest
```

The image ships the graph and land data, so it serves as soon as it starts. It is built for `linux/amd64`; on Apple Silicon add `--platform linux/amd64`.

### From source

Download the prebuilt graph and land polygons from the [`graph-depth-16` release](https://github.com/Lvdwardt/marlin/releases/tag/graph-depth-16) (125 MB compressed), then build and serve:

```bash
git clone https://github.com/Lvdwardt/marlin && cd marlin
mkdir -p data/graph
base=https://github.com/Lvdwardt/marlin/releases/download/graph-depth-16
curl -L $base/sea-graph.json.gz | gunzip > data/graph/sea-graph.json
curl -L $base/osm_land_simplified.geojson.json.gz | gunzip > data/osm_land_simplified.geojson.json

cd rust
cargo build --release
./target/release/marlin serve ../data
```

The first start rasterises the land polygons and caches the result next to them. After that the server is ready in about 5 seconds.

### Your first route

Miami to Nassau:

```bash
curl "http://localhost:3001/route?from=-80.174,25.7789&to=-77.3431,25.0786&geometry=final"
```

```json
{
  "type": "FeatureCollection",
  "features": [{
    "type": "Feature",
    "geometry": {
      "type": "LineString",
      "coordinates": [[-80.174, 25.7789], [-80.122, 25.7604], "...", [-77.3431, 25.0786]]
    },
    "properties": {
      "name": "final", "color": "#ff4444", "pointCount": 596,
      "distanceKm": 369, "nodesExplored": 3163, "timeMs": 1
    }
  }]
}
```

Coordinates are `lon,lat`. Open http://localhost:3001/viewer to click routes on a map.

## Features

- **Land avoidance.** Graph edges, simplification and smoothing are all tested against the land polygons, not only a raster, so a line does not cut across an island or a mole narrower than a raster cell.
- **Canals.** The Suez and Panama canals are built into the graph as traced waypoints.
- **Rivers, fjords and harbours.** 92 corridors in [`data/waterways.geojson`](data/waterways.geojson) open water the coastline data closes: the Elbe to Hamburg, the Amazon to Manaus, the Norwegian fjords, Sydney Harbour, the Inside Passage.
- **AIS lanes and traffic.** Routes prefer the lanes cruise ships actually sail, built from AIS position reports: the busier the lane, the harder it pulls. Every edge is also priced by how many cruise ships crossed its water, so a route keeps to the crossings and offshore tracks the fleet uses instead of hugging the shortest coast. Open ocean nobody sails stays on the shortest path.
- **Coastal penalty.** A tunable cost for the tightest coastal water keeps routes off the coast in narrow seas without sending them far offshore around every headland.
- **Port snapping.** Any coordinate snaps to the nearest graph node it can reach over open water, so a port on the wrong side of an island still gets a clean line. The 654 ports in [`rust/tests/fixtures/ports.json`](rust/tests/fixtures/ports.json) are nodes in the graph, so their routes start at the berth.
- **Smooth output.** Line-of-sight simplification and land-constrained Chaikin smoothing turn the raw grid path into a line that looks sailed.
- **GeoJSON out.** A `FeatureCollection` of `LineString`s, ready for MapLibre, Mapbox, Leaflet or anything else that reads GeoJSON. Lines that cross the antimeridian keep continuous longitudes.
- **Multi-leg itineraries.** One request routes a whole cruise and joins the legs.
- **Fast.** The search is A* with landmark lower bounds (ALT) and a radix heap. Recent legs and port snaps are cached.

Measured on an Apple M4 Pro with the release build and the depth-16 graph, first request for each pair, default penalty:

| Route | Distance | Time |
|---|---:|---:|
| Miami to Nassau | 369 km | 1 ms |
| Miami to Los Angeles (Panama) | 8,044 km | 7 ms |
| Southampton to New York | 5,789 km | 16 ms |
| Barcelona to Singapore (Suez) | 12,476 km | 38 ms |

## How it works

```
 land polygons (OSM) ──┐
 river and fjord       ├─► land raster (0.02°) ──► quadtree, depth 16 ──► merge open-ocean cells
 corridors carved in ──┘     + exact polygon tests        │
                                                          ▼
                       graph: one node per water cell, edges between neighbours
                       + canal waypoints + corridor chains + AIS lane chains + port nodes
                                                          │
 request: from, to ──► snap to water ──► A* (ALT) ──► line-of-sight ──► Chaikin ──► GeoJSON
```

1. **Land.** The simplified OSM land polygons are rasterised once into an 18,000 × 9,000 bit grid (about 2.2 km cells) for fast tests. Below that size Marlin tests against the polygon rings themselves, which is what resolves the Bosphorus and the Norwegian fjords.
2. **Quadtree.** The world is split into cells down to depth 16. Cells that touch land keep splitting; open-ocean cells far from land are merged back into large ones. Every water cell becomes a graph node.
3. **Graph.** Neighbouring cells are joined by edges that pass the land test. Canal waypoints, river and fjord corridors, AIS lanes and the port fixture are added as chains of nodes. The released graph has about 8.0 million nodes and 20.2 million edges, stored in CSR form.
4. **Search.** A* with eight landmarks finds the cheapest path. An edge costs its length, more in the tightest coastal cells (the penalty), up to a quarter less where many cruise ships sailed, and 0.7 to 0.6 of its length on an AIS lane, by how busy the lane is. If that route is more than 2% and 15 km longer than a second search that ignores traffic and offshore lanes, the second one is used, so a busy lane bound elsewhere cannot pull a route the long way round.
5. **Drawing.** Douglas-Peucker and line-of-sight passes drop the grid's stair steps where the chord stays in water, and four rounds of Chaikin smoothing round the corners without letting them touch land. In between, stretches of up to 40 km that swing to both sides of a straight course are replaced by the straight line (`straighten.rs`): only where that saves at least 120° of turning, stays 4 km clear of land, runs over water at least six cruise ships crossed, brings the line nearer to the middle of their traffic, and moves the route as a whole by less than about 0.1 km. The search has no cost for turning, so without this a route zigzags where two lanes lie a few kilometres apart.

## API

The server listens on port 3001 (set `PORT` to change it) and allows any origin.

| Endpoint | Input | Returns |
|---|---|---|
| `GET /route` | `from=lon,lat`, `to=lon,lat`, optional `penalty`, optional `geometry` | One route |
| `POST /route/multi` | JSON body `{"ports": [[lon, lat], ...], "penalty": 8, "geometry": "final"}`, two or more ports | All legs joined into one line |
| `POST /coast` | JSON body `{"line": [[lon, lat], ...], "stepKm": 2}`, a route line (2 to 50,000 points) | Nearest land off each side of the ship along the line |
| `GET /viewer` | | A map page for trying routes (also at `/`) |

| Parameter | Default | Meaning |
|---|---|---|
| `penalty` | `5.0` | Cost multiplier for edges in the tightest coastal cells. Higher keeps routes further off the coast in narrow water. Cruisello uses 8. |
| `geometry` | `all` | `final` returns only the smoothed line. `all` also returns the raw A* path (`raw`) and the line-of-sight simplification (`los`). |

Each feature's `properties` has `name` (`raw`, `los` or `final`), a suggested `color` and `pointCount`. The first feature also carries the summary: `distanceKm` (length of the smoothed line), `nodesExplored`, `timeMs` and, for `/route/multi`, `legs`.

Malformed coordinates or an unknown `geometry` return `400` with `{"error": "..."}`. When no route exists the response is `200` with `{"error": "No route found"}` (or `"No route for leg N"`).

```bash
curl -X POST http://localhost:3001/route/multi \
  -H "Content-Type: application/json" \
  -d '{"ports": [[-1.40006, 50.8911], [2.17252, 41.3499], [12.5, 41.9]], "geometry": "final"}'
```

### Coast profile

`POST /coast` walks the line every `stepKm` (default 2, clamped to 0.5–50 and widened so a line never yields more than 40,000 samples). At each sample it casts three rays off each beam, at 60°, 90° and 120° from the heading, and steps outward 1 km at a time. The first land hit is that side's distance. Steps within 4 km use the exact polygons; farther ones use the raster.

```json
{"stepKm": 2, "maxKm": 25, "none": 255, "port": [3, 3, 4, 255], "starboard": [12, 11, 255, 255]}
```

`port[i]` and `starboard[i]` are whole kilometres to the nearest land at `i * stepKm` along the line, or `255` when there is none within 25 km. Port is the left side facing the direction of travel.

| Environment variable | Default | Meaning |
|---|---|---|
| `PORT` | `3001` | HTTP port |
| `MARLIN_ROUTERS` | CPU count, at most 4 | Concurrent searches. Each holds 16 bytes per graph node, about 128 MB. |
| `MARLIN_CACHE_DIR` | system temp dir | Where the land raster cache goes when the data directory is read-only |

## CLI

| Command | What it does |
|---|---|
| `marlin serve [data-dir]` | Start the HTTP server |
| `marlin generate [depth] [data-dir]` | Build the routing graph from the land data (default depth 16) |
| `marlin warm [data-dir]` | Build the land raster cache ahead of serving |
| `marlin build-detail <land_polygons.shp> [data-dir]` | Cut the full-detail OSM coastline down to the areas near ports, corridors and lanes |
| `marlin find-channels [data-dir]` | Search the exact coastline for channels to ports the graph cannot reach |
| `marlin audit [ports.json] [data-dir]` | Report how far each port snaps to the graph (`--write-baseline` freezes the result) |
| `marlin bench <pairs.json> [data-dir] [out.jsonl]` | Time a list of route pairs |
| `marlin coast <line.json> [data-dir] [step-km]` | Print the coast profile of a route line (a JSON array of `[lon, lat]`) |

`data-dir` defaults to `../data`, which is right when you run from `rust/`.

## Data and attribution

| Data | Source | License |
|---|---|---|
| Land polygons, and the graph built from them | [OpenStreetMap](https://www.openstreetmap.org) via [osmdata.openstreetmap.de](https://osmdata.openstreetmap.de/data/land-polygons.html) | [ODbL 1.0](https://opendatacommons.org/licenses/odbl/) |
| River and fjord corridors | Traced through OpenStreetMap water ([OpenFreeMap](https://openfreemap.org) tiles) and [Natural Earth](https://www.naturalearthdata.com) rivers | ODbL / public domain |
| Fallback land, README basemap | [Natural Earth](https://www.naturalearthdata.com) | Public domain |

**What you have to credit.** Routes from the standard graph are derived from OpenStreetMap data. The ODbL treats a map or image that shows them as a Produced Work, which must credit OpenStreetMap. Wherever you display Marlin routes, show:

> © OpenStreetMap contributors

linked to https://www.openstreetmap.org/copyright. If your basemap already comes from OpenStreetMap, its attribution covers this too. The [OSM attribution guidelines](https://osmfoundation.org/wiki/Licence/Attribution_Guidelines) explain where it can go. If you publish the route data itself, rather than a picture of it, the ODbL's share-alike terms apply to that database.

This is a summary, not legal advice.

## License

The code is MIT. See [LICENSE](LICENSE). The data has its own licenses, listed above.

### If you use Marlin

You don't have to, but if Marlin draws routes for you, we would love a credit in your map's attribution:

> Routes by [Marlin](https://github.com/Lvdwardt/marlin) · [Cruisello](https://cruisello.com)

MapLibre GL JS or Mapbox GL JS:

```js
const map = new maplibregl.Map({
  container: "map",
  style: "https://tiles.openfreemap.org/styles/liberty",
  attributionControl: {
    customAttribution:
      'Routes by <a href="https://github.com/Lvdwardt/marlin">Marlin</a> · <a href="https://cruisello.com">Cruisello</a> · © <a href="https://www.openstreetmap.org/copyright">OpenStreetMap</a> contributors',
  },
});
```

For Mapbox GL JS, use `mapboxgl.Map` and pass the same string as `customAttribution` on a `mapboxgl.AttributionControl`.

Leaflet:

```js
map.attributionControl.addAttribution(
  'Routes by <a href="https://github.com/Lvdwardt/marlin">Marlin</a> · <a href="https://cruisello.com">Cruisello</a>'
);
```

Leaflet's OpenStreetMap tile layers already carry the OSM credit. If yours does not, add it to the same string.

## Building your own graph

The prebuilt graph is enough to serve routes. Build your own when you change the land data, the ports, the corridors or the graph code.

**Land data.** Marlin reads `data/osm_land_simplified.geojson.json` and falls back to `data/ne_10m_land.geojson.json` (Natural Earth) when it is missing. osmdata.openstreetmap.de publishes the simplified OSM polygons only in EPSG:3857, so reproject them to GeoJSON in EPSG:4326:

```bash
curl -L https://osmdata.openstreetmap.de/download/simplified-land-polygons-complete-3857.zip -o /tmp/land.zip
unzip -q /tmp/land.zip -d /tmp/land
ogr2ogr -f GeoJSON -t_srs EPSG:4326 -lco COORDINATE_PRECISION=6 \
  data/osm_land_simplified.geojson.json \
  /tmp/land/simplified-land-polygons-complete-3857/simplified_land_polygons.shp
```

The [Refresh Land Data workflow](.github/workflows/refresh-land-data.yml) does the same and also caches the files on the release.

**Full-detail coastline near ports.** The simplified polygons fill dock basins and drop moles and islets. `build-detail` cuts the full-detail `land-polygons-split-4326` shapefile (932 MB zipped) down to cells within 20 km of a port in `rust/tests/fixtures/ports.json`, 5 km of a corridor or canal and 2 km of an AIS lane. Outside those cells it keeps the convex hull of every islet under 0.05° that the simplified set drops and that lies more than 0.1 km off it. It writes `data/land-detail.bin` (about 235 MB). When that file sits next to the land file, every exact land test answers from it inside those cells and adds the islets everywhere else; the raster stays on the simplified set. The release has a prebuilt copy, `land-detail.bin.gz`. Rebuild it after the port fixture, the corridors or the lanes change.

```bash
curl -L https://osmdata.openstreetmap.de/download/land-polygons-split-4326.zip -o /tmp/split.zip
unzip -q /tmp/split.zip -d /tmp
cd rust && ./target/release/marlin build-detail /tmp/land-polygons-split-4326/land_polygons.shp ../data
```

**Graph.** Run from `rust/` (or the repo root) so `generate` finds the port fixture:

```bash
cd rust && ./target/release/marlin generate 16 ../data
```

This writes `data/graph/sea-graph.json` (about 670 MB). A push to `main` that changes graph-shaping code or data regenerates it in CI and uploads it to the release.

The land raster is cached next to the land file, or in `MARLIN_CACHE_DIR` when that directory is read-only. `marlin warm [data-dir]` builds the cache ahead of serving; the Docker image runs it at build time.

### Waterway corridors

OSM land polygons are derived from the coastline, and the simplified set also closes estuaries and harbours. Ports above that line have no water anywhere near them at any graph resolution: Hamburg on the Elbe, Manaus 1,000 km up the Amazon, Sydney inside its own harbour.

`data/waterways.geojson` lists those channels as LineStrings. The classifier paints each one into the land raster as water before the quadtree is built, so ordinary cells form along it and the graph builder wires them up like any other coastal water.

The raster carves `halfWidthKm` + 1.1 km so a cell straddling the bank still counts as water. That band is wider than the channel, so the graph also lays a chain of nodes 0.5 km apart down each centreline, linked to clear cells within 3 km. Cells that are only water because of the carve get the deepest depth and pay the full coastal penalty, so routes take the chain. Graph edges and drawn lines (simplification, smoothing, port links) count corridor water only within `halfWidthKm`, and at most 150 m of the centreline, so a cell-to-cell edge cannot cut a bend.

That only applies where the land polygons fill the channel, as they do a river. A stretch of corridor whose centreline is water in the full-detail coastline (a fjord, strait or harbour) is carved into the raster so cells form, but points, edges and drawn lines there follow the coastline itself.

```json
{"type": "Feature",
 "properties": {"name": "Hamburg - Lower Elbe", "port": "Hamburg", "halfWidthKm": 1.2},
 "geometry": {"type": "LineString", "coordinates": [[10.005, 53.539], ...]}}
```

Every corridor follows real water. `scripts/trace-corridor.py` draws each one through the OSM water polygons (the `water` layer of the OpenFreeMap vector tiles: sea from the coastline plus every river, lake and dock), holding mid-channel, from the port pin to the corridor's seaward end. Downloads are cached in `data/.cache/` (gitignored), and the scripts declare their own dependencies, so they run with [uv](https://docs.astral.sh/uv/) and nothing else:

```bash
uv run scripts/trace-corridor.py "Flåm channel"           # redraw one corridor
uv run scripts/trace-corridor.py --all                    # redraw every curated corridor
uv run scripts/trace-corridor.py --add "Bordeaux - Garonne and Gironde" Bordeaux -1.25,45.63
uv run scripts/build-waterways.py                         # splice curated corridors into waterways.geojson
```

Where the shortest water path picks the wrong channel, give the feature a `via` list of `[lon, lat]` points (Quebec City takes the south channel past Île d'Orléans this way) and trace it again.

Fjords and straits the raster cannot see can also be found against the exact land geometry, which writes `data/waterways-channels.geojson`:

```bash
cd rust && cargo run --release -- find-channels
```

`build-waterways.py` merges three sources, in precedence order:

| File | Source | Wins over |
|---|---|---|
| `waterways-manual.geojson` | curated, traced | everything |
| `waterways-channels.geojson` | `find-channels`, traced | generated |
| `waterways.geojson` | generated output | nothing |

By default it only re-splices the first two into `waterways.geojson` and keeps the generated corridors, so a curated edit needs no downloads. After the port fixture changes, regenerate the port corridors too:

```bash
cd rust && cargo build --release && cd ..
uv run scripts/build-waterways.py --regenerate
```

That builds a corridor-free land raster with the router (`marlin generate 1`) and fetches the Natural Earth river centerlines, both once, into `data/.cache/`.

Every run then checks each corridor against the OSM water and fails if its centreline crosses more than 0.3 km of land (the first 0.6 km from the pin is ignored, berths sit on the quay). A lock or dam the water polygons stop at can raise its own limit with a `landOkKm` property. The same check runs in CI as `scripts/test_waterways.py`. Never edit `waterways.geojson` by hand; it is overwritten. Changing it invalidates the cached raster automatically, and a push to main that touches `data/` regenerates the graph.

### AIS shipping lanes

The shortest water path is often not the one ships take: inside passage fjords, Bahamas banks, harbour approaches. `data/ais-lanes.geojson.gz` holds the lanes cruise ships actually sail, built from AIS fixes of about 200 cruise ships by `scripts/ais_lanes.py`:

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

The graph builder keeps lanes with at least 10 passages. Lane nodes sit 1 km apart, each segment passes the exact land test, and each node links to clear cells within 2 km. Graph edges within 1 km of a lane cost 0.8 of their length. A km along a lane costs `LANE_COST` (0.7) for a lane sailed 10 times, falling on a log scale to `BUSY_LANE_COST` (0.6) for one sailed 150 times or more (`graph_builder::lane_cost`): a faint lane is one ship's habit, a busy one is where the fleet goes. A lane node stores its cost as a negative depth, and an edge between two lane nodes pays the dearer of the two; graphs built before this mark lane nodes with depth 0 and pay the flat 0.7. Stretches more than about 25 km from land are kept too but cost at least `OFFSHORE_LANE_COST` (0.8): out at sea a lane is one line through traffic that fans out for kilometres, so it nudges a crossing onto the fleet's track without capturing routes bound elsewhere. Line-of-sight and Douglas-Peucker may only drop a lane node when the new chord stays within 0.3 km of it. `build-detail` gives every lane 2 km of full-detail land on each side.

### AIS traffic

Lanes are thin traced lines with gaps: a crossing the fleet sails every week can have no lane at all. `data/ais-traffic.bin.gz` holds how many distinct cruise ships crossed each 0.025° cell (about 2.6 million cells), cut down from the same 0.004° grid by `scripts/ais_traffic.py`:

```bash
uv run scripts/ais_lanes.py grid ...      # writes data/.cache/ais/cells.npz
uv run scripts/ais_traffic.py             # writes data/ais-traffic.bin.gz
```

The graph builder prices every cell edge by the traffic at its ends and middle (`traffic.rs`): two ships count as none, 40 or more as full, on a log scale, and full traffic takes 25% off the edge's cost. Water the fleet sails is cheaper than water nobody does, so routes keep off a coast ships give a wide berth and take the offshore separation schemes and direct crossings they use. Without the file the graph is built as before. The server loads the same file to straighten kinks; without it they stay in the lines.

`scripts/check_ais.py` scores routes against the traffic grid: the share of the line more than 2 km from any cell two hulls used, and the worst deviation. A pair passes at 5 km or less. With `--ais-ref` it also compares the length against a reference router.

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

It checks every port in `rust/tests/fixtures/ports.json`:

| Test | Asserts |
|---|---|
| `every_port_has_a_clear_connector` | the port attaches to the graph over open water, so the drawn line reaches the pin |
| `every_port_snaps_within_budget` | the attach point is within 100 m of the port |
| `no_port_sits_beside_stranded_water` | no port has closer water in a component the router never indexes |
| `raster_cannot_see_the_bosphorus` | pins the raster blind spot the exact test exists to cover |
| `no_port_snap_regressed_against_baseline` | no port got worse than `tests/fixtures/snap-baseline.json` |
| `is_land_precise_matches_known_geography` | the exact land test resolves the Bosphorus, Dardanelles and fjords |

`every_port_has_a_port_node` also runs in the graph workflow: a port the graph could not link fails the regeneration.

### Route regression check

`rust/tests/fixtures/route-pairs.json` holds every back-to-back port pair in real Cruisello itineraries, and `regression-pairs.json` the problems a sweep of main (9803d8e) found among them, clustered, plus named cases. `scripts/route_check.py` judges routes against real OSM water: a land check fails on any dry stretch of 0.1 km or more that is not a berth of up to 0.5 km at either end. An arc fails when the penalty 8 line strays over 60 km from the penalty 1 line and is over 2% longer.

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

## Contributing

Issues and pull requests are welcome. A bad route is the most useful bug report: include the `from` and `to` coordinates, the `penalty`, and what the line should do instead.

Before opening a PR, run `cd rust && cargo test`. If you touch corridors, run the corridor check above. If you change how the graph is built, say so in the PR: CI regenerates the graph on merge.

---

Built by Leon van de Wardt for [Cruisello](https://cruisello.com).
