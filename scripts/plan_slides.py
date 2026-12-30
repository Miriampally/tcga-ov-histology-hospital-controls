"""Plan the slide download for the TCGA-OV slide staging paper. Downloads NOTHING.
Rule (fixed before looking at any results):
  - primary-tumour samples only (sample code 01), frozen slides only (TS = top, BS = bottom),
    so tissue preparation is the same for every patient (diagnostic FFPE 'DX' slides are excluded);
  - one slide per patient: TS before BS; then the lowest slide name (alphabetical).
  - patients need a known FIGO stage: early = I-II, advanced = III-IV.
Usage: python plan_slides.py      Writes slide_plan.csv and slide_plan_by_site.csv"""
import requests, json, csv, collections

def gdc(endpoint, filt, fields, size=5000):
    r = requests.get("https://api.gdc.cancer.gov/" + endpoint, params={
        "filters": json.dumps(filt), "fields": fields, "size": str(size), "format": "JSON"}, timeout=180)
    r.raise_for_status(); return r.json()["data"]["hits"]

stage = {}
for h in gdc("cases", {"op": "in", "content": {"field": "project.project_id", "value": ["TCGA-OV"]}},
             "submitter_id,diagnoses.figo_stage"):
    f = ((h.get("diagnoses") or [{}])[0].get("figo_stage") or "").upper().replace("STAGE", "").strip()
    stage[h["submitter_id"]] = "ADVANCED" if f.startswith(("III", "IV")) else ("EARLY" if f.startswith("I") else "UNKNOWN")

filt = {"op": "and", "content": [
    {"op": "in", "content": {"field": "cases.project.project_id", "value": ["TCGA-OV"]}},
    {"op": "in", "content": {"field": "data_type", "value": ["Slide Image"]}}]}
files = gdc("files", filt, "file_id,file_name,file_size,cases.submitter_id")
print("slide files:", len(files))

best = {}
skipped = collections.Counter()
for h in files:
    name = h["file_name"]; stem = name.split(".")[0]          # TCGA-04-1331-01A-01-TS1
    parts = stem.split("-")
    if len(parts) < 6: skipped["odd name"] += 1; continue
    pid = "-".join(parts[:3]); sample = parts[3][:2]; kind = parts[5][:2]   # '01', 'TS'
    if sample != "01": skipped["not primary tumour"] += 1; continue
    if kind not in ("TS", "BS"): skipped["not frozen TS/BS"] += 1; continue
    if stage.get(pid, "UNKNOWN") == "UNKNOWN": skipped["stage unknown"] += 1; continue
    key = (0 if kind == "TS" else 1, stem)
    if pid not in best or key < best[pid][0]:
        best[pid] = (key, dict(patient=pid, site=parts[1], group=stage[pid], slide=stem, kind=kind,
                               file_id=h["file_id"], size_gb=round(h["file_size"] / 1e9, 3)))
print("skipped files:", dict(skipped))
rows = [v[1] for v in best.values()]
rows.sort(key=lambda r: r["patient"])
with open("slide_plan.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

tab = collections.defaultdict(collections.Counter); gb = collections.defaultdict(float)
for r in rows: tab[r["site"]][r["group"]] += 1; gb[r["group"]] += r["size_gb"]
print("\nsite early advanced")
for s in sorted(tab): print(s, tab[s]["EARLY"], tab[s]["ADVANCED"])
usable = [s for s in tab if tab[s]["EARLY"] >= 1 and tab[s]["ADVANCED"] >= 1]
pairs = sum(tab[s]["EARLY"] * tab[s]["ADVANCED"] for s in usable)
print("\npatients:", len(rows), "| early", sum(t["EARLY"] for t in tab.values()),
      "| advanced", sum(t["ADVANCED"] for t in tab.values()))
print("sites with both stages:", len(usable), "| within-site early-advanced pairs:", pairs)
print("download size, all planned slides: %.0f GB (early %.0f, advanced %.0f)" % (
      sum(gb.values()), gb["EARLY"], gb["ADVANCED"]))
with open("slide_plan_by_site.csv", "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["site", "early", "advanced"])
    for s in sorted(tab): w.writerow([s, tab[s]["EARLY"], tab[s]["ADVANCED"]])
