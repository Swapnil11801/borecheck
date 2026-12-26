"""Put the results into the page template and write docs/index.html (one file, no outside links needed)."""
import json
import os

from ves import RESULTS, ROOT, S, drill_holes, sites, soundings

load = lambda n: json.load(open(os.path.join(RESULTS, n + ".json"), encoding="utf-8"))
data = {n: load(n) for n in ("fourier", "layers", "power", "guided", "resolution")}
data["ab2"] = S.tolist()
data["readings"] = {str(k): v.tolist() for k, v in soundings().items()}
data["sites"] = {str(k): {"lat": a, "lon": o, "village": v} for k, (a, o, v) in sites().items()}
data["holes"] = {str(k): v for k, v in drill_holes().items()}
page = open(os.path.join(ROOT, "src", "page.html"), encoding="utf-8").read()
out = page.replace("/*DATA*/null", json.dumps(data, ensure_ascii=False, separators=(",", ":")).replace("</", "<\\/"))
open(os.path.join(ROOT, "docs", "index.html"), "w", encoding="utf-8").write(out)
print("docs/index.html", len(out) // 1024, "KB")
