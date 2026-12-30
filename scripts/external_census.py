"""Which OTHER ovarian slide cohorts exist in GDC, and do they have stage?
Counts ovarian cases outside TCGA-OV by project: with slide images, with FIGO stage, early vs advanced.
Usage: python external_census.py     (needs internet; writes external_census.csv)"""
import requests, json, collections, csv
def gdc(ep, filt, fields, size=5000):
    r = requests.get("https://api.gdc.cancer.gov/" + ep, params={"filters": json.dumps(filt), "fields": fields,
                     "size": str(size), "format": "JSON"}, timeout=180); r.raise_for_status()
    return r.json()["data"]["hits"]
ov = {"op": "in", "content": {"field": "primary_site", "value": ["Ovary"]}}
cases = gdc("cases", ov, "submitter_id,project.project_id,diagnoses.figo_stage,diagnoses.tumor_stage,diagnoses.primary_diagnosis")
proj = collections.defaultdict(lambda: collections.Counter())
stage_of = {}
for h in cases:
    p = h["project"]["project_id"]
    dg = (h.get("diagnoses") or [{}])[0]
    f = (dg.get("figo_stage") or dg.get("tumor_stage") or "").upper().replace("STAGE", "").strip()
    g = "ADVANCED" if f.startswith(("III", "IV")) else ("EARLY" if f.startswith("I") else "UNKNOWN")
    proj[p]["cases"] += 1; proj[p][g] += 1; stage_of[h["submitter_id"]] = (p, g)
files = gdc("files", {"op": "and", "content": [ov and {"op": "in", "content": {"field": "cases.primary_site", "value": ["Ovary"]}},
            {"op": "in", "content": {"field": "data_type", "value": ["Slide Image"]}}]}, "file_name,cases.submitter_id,cases.project.project_id")
pat = collections.defaultdict(set)
for h in files:
    c = h["cases"][0]; pat[c["project"]["project_id"]].add(c["submitter_id"])
print("project | ovarian cases | with slides | early | advanced | stage unknown | early WITH slides | advanced WITH slides")
rows = []
for p in sorted(proj):
    sl = pat.get(p, set())
    e = sum(1 for c in sl if stage_of.get(c, ("", ""))[1] == "EARLY"); a = sum(1 for c in sl if stage_of.get(c, ("", ""))[1] == "ADVANCED")
    r = [p, proj[p]["cases"], len(sl), proj[p]["EARLY"], proj[p]["ADVANCED"], proj[p]["UNKNOWN"], e, a]; rows.append(r)
    print(" | ".join(map(str, r)))
ex = [c for p in pat if p != "TCGA-OV" for c in pat[p]][:8]
print("example case IDs from non-TCGA-OV projects:", ex)
csv.writer(open("external_census.csv", "w", newline="")).writerows([["project","cases","with_slides","early","advanced","unknown","early_with_slides","advanced_with_slides"]] + rows)
