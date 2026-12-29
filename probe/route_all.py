import concurrent.futures as cf, gzip, json, sys, time, urllib.request

pairs = json.load(gzip.open(sys.argv[1], "rt"))
t0 = time.time()

def one(p):
    body = json.dumps({"ports": [p[:2], p[2:]], "penalty": 8}).encode()
    req = urllib.request.Request("http://127.0.0.1:3001/route/multi", body, {"Content-Type": "application/json"})
    t = time.time()
    try:
        fc = json.load(urllib.request.urlopen(req, timeout=60))
        r = {f["properties"]["name"]: [[round(x, 5), round(y, 5)] for x, y in f["geometry"]["coordinates"]] for f in fc["features"]}
    except Exception as e:
        return {"error": str(e)}, 0
    return r, time.time() - t

with cf.ThreadPoolExecutor(4) as ex:
    out = list(ex.map(one, pairs))
ms = sorted(1000 * t for _, t in out)
with gzip.open(sys.argv[2], "wt", compresslevel=5) as f:
    for r, _ in out:
        f.write(json.dumps(r, separators=(",", ":")) + "\n")
print(len(out), "routes,", sum("error" in r for r, _ in out), "failed,", round(time.time() - t0), "s; ms median",
      round(ms[len(ms) // 2]), "p95", round(ms[int(len(ms) * .95)]), "max", round(ms[-1]))
