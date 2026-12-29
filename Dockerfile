# ── Stage 1: Build the Rust binary ──────────────────────────────────────────
FROM rust:1.95-slim-bookworm AS builder

WORKDIR /build

# Cache dependencies: copy manifests first
COPY rust/Cargo.toml rust/Cargo.lock ./
RUN mkdir src && \
    echo 'fn main() { println!("dummy"); }' > src/main.rs && \
    cargo build --release --locked 2>/dev/null || true && \
    rm -rf src

# Build the real binary
COPY rust/src/ src/
RUN touch src/main.rs && cargo build --release --locked

# ── Stage 2: Minimal runtime ─────────────────────────────────────────────────
FROM debian:bookworm-slim

RUN apt-get update && \
    apt-get install -y --no-install-recommends curl tini && \
    rm -rf /var/lib/apt/lists/* && \
    groupadd -r sea && useradd -r -g sea sea

WORKDIR /app

COPY --from=builder /build/target/release/marlin /app/marlin

# Pre-built graph and land data — generated once via generate-graph workflow,
# provided in the build context by the CI workflow.
COPY data/graph/sea-graph.json /app/data/graph/sea-graph.json
COPY data/osm_land_simplified.geojson.json /app/data/osm_land_simplified.geojson.json

# Navigable corridors the land polygons omit (rivers, sealed harbours). The
# classifier looks for this next to the land file and paints it into the raster
# at startup, so the server must agree with whatever built the graph.
COPY data/waterways.geojson /app/data/waterways.geojson

COPY data/land-detail.bin /app/data/land-detail.bin

# Where cruise ships sail: the server takes a kink out of a line only over water
# they are known to use.
COPY data/ais-traffic.bin.gz /app/data/ais-traffic.bin.gz

# Build the land raster cache now: /app/data is read-only to the sea user.
RUN /app/marlin warm /app/data

COPY viewer.html /app/viewer.html

USER sea

EXPOSE 3001

HEALTHCHECK --interval=30s --timeout=5s --start-period=10s --retries=3 \
    CMD curl -sf http://localhost:3001/route?from=0,51\&to=1,51 || exit 1

ENTRYPOINT ["/usr/bin/tini", "--"]
CMD ["/app/marlin", "serve", "/app/data"]
