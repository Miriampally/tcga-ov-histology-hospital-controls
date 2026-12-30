"""Multimodal census for TCGA-OV: patients with CT on TCIA AND whole-slide images
in GDC AND a known FIGO stage, split by tissue source site.
Needs internet. Usage: python overlap_census.py
Writes overlap_patients.csv and overlap_site_by_stage.csv"""
import requests, csv, json, collections

def gdc(endpoint, filt, fields, size=5000):
    r = requests.get("https://api.gdc.cancer.gov/" + endpoint, params={
        "filters": json.dumps(filt), "fields": fields, "size": str(size), "format": "JSON"}, timeout=180)
    r.raise_for_status()
    return r.json()["data"]["hits"]

proj = {"op": "in", "content": {"field": "project.project_id", "value": ["TCGA-OV"]}}

# 1) FIGO stage
stage = {}
for h in gdc("cases", proj, "submitter_id,diagnoses.figo_stage"):
    d = h.get("diagnoses") or [{}]
    stage[h["submitter_id"]] = (d[0].get("figo_stage") or "").strip()

# 2) Whole-slide images (all types; DX = diagnostic FFPE, TS/BS = frozen)
filt = {"op": "and", "content": [
        {"op": "in", "content": {"field": "cases.project.project_id", "value": ["TCGA-OV"]}},
        {"op": "in", "content": {"field": "data_type", "value": ["Slide Image"]}}]}
wsi, dx = collections.Counter(), collections.Counter()
hits = gdc("files", filt, "file_name,experimental_strategy,cases.submitter_id")
print("slide files found:", len(hits))
for h in hits:
    pid = h["cases"][0]["submitter_id"]
    wsi[pid] += 1
    if "DX" in h["file_name"].split("-")[-1].split(".")[0] or h.get("experimental_strategy") == "Diagnostic Slide": dx[pid] += 1

# 3) CT on TCIA
r = requests.get("https://services.cancerimagingarchive.net/nbia-api/services/v1/getSeries",
                 params={"Collection": "TCGA-OV", "Modality": "CT", "format": "json"}, timeout=300)
r.raise_for_status()
ct = collections.Counter(s["PatientID"] for s in r.json())

def group(f):
    f = f.upper().replace("STAGE", "").strip()
    if f.startswith(("III", "IV")): return "ADVANCED"
    if f.startswith("I"): return "EARLY"
    return "UNKNOWN"

print("patients: stage known", sum(1 for v in stage.values() if group(v) != "UNKNOWN"),
      "| with WSI", len(wsi), "| with DX slides", len(dx), "| with CT", len(ct))
rows = []
for pid in sorted(set(ct) | set(wsi)):
    rows.append([pid, pid.split("-")[1], stage.get(pid, ""), group(stage.get(pid, "")),
                 ct.get(pid, 0), wsi.get(pid, 0), dx.get(pid, 0)])
with open("overlap_patients.csv", "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["patient","site","figo","group","n_ct","n_wsi","n_dx"]); w.writerows(rows)

def table(name, keep):
    tab = collections.defaultdict(collections.Counter)
    for r_ in rows:
        if keep(r_): tab[r_[1]][r_[3]] += 1
    tot = collections.Counter()
    print("\n" + name + "\nsite early advanced unknown")
    for s in sorted(tab):
        print(s, tab[s]["EARLY"], tab[s]["ADVANCED"], tab[s]["UNKNOWN"]); tot.update(tab[s])
    print("TOTAL", dict(tot))
table("CT AND any slide", lambda r_: r_[4] > 0 and r_[5] > 0)
table("CT AND diagnostic (DX) slide", lambda r_: r_[4] > 0 and r_[6] > 0)
table("any slide (no CT needed)", lambda r_: r_[5] > 0)
table("DX slide (no CT needed)", lambda r_: r_[6] > 0)
