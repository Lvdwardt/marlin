#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy"]
# ///
"""Write data/ais-traffic.bin.gz: how many cruise ships crossed each 0.025 deg cell.

Input: the 0.004 deg grid `scripts/ais_lanes.py grid` writes (`data/.cache/ais/cells.npz`): per cell, the
distinct hulls whose moving fixes or water-only chords cross it. Cells crossed by fewer than MIN_HULLS hulls are
left out. Each output cell keeps the most hulls of the fine cells inside it.

The graph builder prices every edge by the traffic along it (`traffic.rs`): water the fleet sails costs less than
water nobody does, so a route keeps to the crossings and offshore lanes ships use instead of the shortest coast.

Format (little endian): b"MRLNTRF1", f64 cell size in degrees, u32 n, n x u32 cell index
(row * cols + col, row 0 at 90S, col 0 at 180W, sorted), n x u8 hulls (capped at 255). Gzipped.

    uv run scripts/ais_traffic.py [cells.npz] [out]
"""
import gzip, os, struct, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RES = 0.025
MIN_HULLS = 2

src = sys.argv[1] if len(sys.argv) > 1 else os.path.join(ROOT, "data/.cache/ais/cells.npz")
out = sys.argv[2] if len(sys.argv) > 2 else os.path.join(ROOT, "data/ais-traffic.bin.gz")
d = np.load(src)
res = float(d["res"]); nc = int(round(360 / res))
keep = d["hulls"] >= MIN_HULLS
cell, hulls = d["cell"][keep], d["hulls"][keep]
lat = (cell // nc + 0.5) * res - 90
lon = (cell % nc + 0.5) * res - 180
cols = int(round(360 / RES))
idx = ((lat + 90) // RES).astype(np.int64) * cols + ((lon + 180) // RES).astype(np.int64)
order = np.argsort(idx, kind="stable")
idx, hulls = idx[order], hulls[order]
uniq, start = np.unique(idx, return_index=True)
most = np.minimum(np.maximum.reduceat(hulls, start), 255).astype(np.uint8)
blob = b"MRLNTRF1" + struct.pack("<dI", RES, len(uniq)) + uniq.astype("<u4").tobytes() + most.tobytes()
with open(out, "wb") as f:
    f.write(gzip.compress(blob, 9))
print(f"{len(uniq)} cells, {os.path.getsize(out) / 1e6:.1f} MB -> {out}")
