"""Slide features for the TCGA-OV staging paper (EfficientNetB0, ImageNet weights, CPU).
Per slide: find tissue on a thumbnail, take up to N tiles of 224x224 px at ~20x chosen by a
fixed random seed (derived from the slide name), embed each tile (1280-d), save the mean as the
slide feature. Nothing is fitted to stage here. All files stay on D:.
Usage: python extract_features.py <slides_folder> <output_folder> [max_tiles=128]"""
import os, sys, glob, hashlib, numpy as np, pandas as pd
slides_dir, out_dir = sys.argv[1], sys.argv[2]
N = int(sys.argv[3]) if len(sys.argv) > 3 else 128
os.makedirs(out_dir, exist_ok=True)
os.environ.setdefault("TORCH_HOME", os.path.join(out_dir, "torch_cache"))   # model weights go to D:
import torch, torchvision
import openslide
from openslide import OpenSlide
torch.set_num_threads(max(1, (os.cpu_count() or 4) - 1))
weights = torchvision.models.EfficientNet_B0_Weights.IMAGENET1K_V1
model = torchvision.models.efficientnet_b0(weights=weights).eval()
model.classifier = torch.nn.Identity()
mean = torch.tensor([0.485, 0.456, 0.406]).view(1, 3, 1, 1); std = torch.tensor([0.229, 0.224, 0.225]).view(1, 3, 1, 1)
T = 224

def tissue_tiles(sl, level, ds_level):
    thumb = np.asarray(sl.get_thumbnail((1500, 1500)).convert("RGB")).astype(np.float32) / 255
    mx, mn = thumb.max(2), thumb.min(2)
    sat = (mx - mn) / (mx + 1e-6)
    mask = (sat > 0.12) & (mx < 0.97)                       # not white background
    W0, H0 = sl.dimensions; tw, th = thumb.shape[1], thumb.shape[0]
    sx, sy = tw / W0, th / H0
    step0 = int(T * ds_level)                                 # tile size in level-0 pixels
    cands = []
    for y in range(0, H0 - step0, step0):
        for x in range(0, W0 - step0, step0):
            m = mask[int(y * sy):max(int(y * sy) + 1, int((y + step0) * sy)),
                     int(x * sx):max(int(x * sx) + 1, int((x + step0) * sx))]
            if m.size and m.mean() > 0.6: cands.append((x, y))
    return cands

rows = []
for path in sorted(glob.glob(os.path.join(slides_dir, "*.svs"))):
    name = os.path.basename(path)[:-4]; dest = os.path.join(out_dir, name + ".npy")
    if os.path.exists(dest): continue
    try:
        sl = OpenSlide(path)
        mag = float(sl.properties.get("openslide.objective-power") or sl.properties.get("aperio.AppMag") or 20)
        lvl = sl.get_best_level_for_downsample(mag / 20.0); ds = sl.level_downsamples[lvl]
        cands = tissue_tiles(sl, lvl, ds)
        if len(cands) < 10: print("SKIP few tissue tiles:", name, len(cands)); continue
        rng = np.random.default_rng(int(hashlib.md5(name.encode()).hexdigest()[:8], 16))
        pick = [cands[i] for i in rng.choice(len(cands), min(N, len(cands)), replace=False)]
        feats = []
        for b in range(0, len(pick), 16):
            ims = [np.asarray(sl.read_region(p, lvl, (T, T)).convert("RGB")) for p in pick[b:b + 16]]
            x = torch.from_numpy(np.stack(ims)).permute(0, 3, 1, 2).float() / 255
            with torch.no_grad(): feats.append(model((x - mean) / std).numpy())
        f = np.concatenate(feats).mean(0); np.save(dest, f)
        print("ok", name, "tiles", len(pick), "of", len(cands), "mag", mag)
    except Exception as e:
        print("FAILED", name, type(e).__name__, e)
names = [os.path.basename(p)[:-4] for p in sorted(glob.glob(os.path.join(out_dir, "TCGA*.npy")))]
df = pd.DataFrame([np.load(os.path.join(out_dir, n + ".npy")) for n in names], index=names)
df.index.name = "slide"; df.to_csv(os.path.join(out_dir, "slide_features.csv"))
print("saved slide_features.csv with", len(df), "slides")
