"""EXTENSION: same sites, ALL advanced patients (not just the first 15). Already-downloaded slides are skipped.
Download the planned TCGA-OV slides (open access, no login needed).
Usage:  python download_slides.py <slide_plan.csv> <output_folder> [dry]
Selection rule, fixed in advance (written down before any model is run):
  - only sites that have BOTH early and advanced patients (12 sites),
  - all early patients, plus the first 15 advanced patients per site in patient-ID order.
Resumes safely: finished files are skipped, partial ones restart. Add 'dry' to only list."""
import csv, os, sys, shutil, collections, requests

plan, out = sys.argv[1], sys.argv[2]
dry = len(sys.argv) > 3 and sys.argv[3] == "dry"
rows = list(csv.DictReader(open(plan)))
sites = collections.defaultdict(lambda: collections.defaultdict(list))
for r in rows: sites[r["site"]][r["group"]].append(r)
pick = []
for s, g in sorted(sites.items()):
    if g["EARLY"] and g["ADVANCED"]:
        pick += g["EARLY"] + sorted(g["ADVANCED"], key=lambda r: r["patient"])
os.makedirs(out, exist_ok=True)
with open(os.path.join(out, "selected_slides_extended.csv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(pick)
need = sum(float(r["size_gb"]) for r in pick)
n_e = sum(r["group"] == "EARLY" for r in pick)
print(f"selected {len(pick)} slides ({n_e} early, {len(pick)-n_e} advanced), about {need:.0f} GB")
free = shutil.disk_usage(out).free / 1e9
print(f"free space on that drive: {free:.0f} GB")
if dry: sys.exit()
if free < need * 1.1:
    sys.exit("Not enough free space. Free up disk or choose another folder.")
import time
def fetch(url, dest):
    """Resume-capable download: keeps the .part file and continues with a Range request."""
    part = dest + ".part"
    for attempt in range(1, 26):
        have = os.path.getsize(part) if os.path.exists(part) else 0
        try:
            hdr = {"Range": "bytes=%d-" % have} if have else {}
            with requests.get(url, headers=hdr, stream=True, timeout=(30, 60)) as resp:
                if resp.status_code == 416:            # already complete
                    os.replace(part, dest); return True
                resp.raise_for_status()
                mode = "ab" if (have and resp.status_code == 206) else "wb"
                with open(part, mode) as fh:
                    for chunk in resp.iter_content(1 << 20): fh.write(chunk)
            os.replace(part, dest); return True
        except Exception as e:
            got = os.path.getsize(part) / 1e6 if os.path.exists(part) else 0
            print("   attempt", attempt, os.path.basename(dest), "broke at %.0f MB, resuming (%s)" % (got, type(e).__name__))
            time.sleep(min(60, 3 * attempt))
    return False

from concurrent.futures import ThreadPoolExecutor, as_completed
todo = [(i, r) for i, r in enumerate(pick, 1) if not os.path.exists(os.path.join(out, r["slide"] + ".svs"))]
print(len(pick) - len(todo), "already done,", len(todo), "to go, 8 at a time")
def work(item):
    i, r = item
    dest = os.path.join(out, r["slide"] + ".svs")
    return i, r, fetch("https://api.gdc.cancer.gov/data/" + r["file_id"], dest)
done_n = len(pick) - len(todo)
with ThreadPoolExecutor(8) as ex:
    for f in as_completed([ex.submit(work, t) for t in todo]):
        i, r, ok = f.result()
        done_n += ok
        print("%d/%d %s %s" % (done_n, len(pick), "ok" if ok else "FAILED", r["slide"]))
print("done")
