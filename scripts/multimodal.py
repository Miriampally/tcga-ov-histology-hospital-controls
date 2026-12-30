"""Multimodal check: slide features vs CT features vs both, on patients who have both. Hospital-controlled.
Usage: python multimodal.py <slide_features.csv> <selected_slides_ct56.csv> <REBUILT_FEATURES_spacing.csv> [n_perm=200]
Each modality is standardised and reduced to 5 principal components INSIDE each training fold; the fused model
concatenates the two sets of components -> class-balanced logistic regression (C = 0.1).
Scores (AUC; 0.5 = no signal): B within-hospital (5-fold CV x3), C leave-one-hospital-out scored within the held-out
hospital. P-values: stage labels shuffled WITHIN hospital, n_perm times. Also the fused-minus-slide-only difference.
Writes multimodal_results.csv"""
import sys, numpy as np, pandas as pd, warnings
from sklearn.base import BaseEstimator, TransformerMixin
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.decomposition import PCA
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold, LeaveOneGroupOut, cross_val_predict
warnings.filterwarnings("ignore")
feat_csv, sel_csv, ct_csv = sys.argv[1:4]
n_perm = int(sys.argv[4]) if len(sys.argv) > 4 else 200
K = 5

sel = pd.read_csv(sel_csv).set_index("slide")
S = pd.read_csv(feat_csv).set_index("slide")
d = sel.join(S, how="inner")
ct = pd.read_csv(ct_csv).drop_duplicates("tcga_patient_id").set_index("tcga_patient_id")
num = ct.select_dtypes("number"); num = num.loc[:, num.std() > 0]
d = d[d["patient"].isin(num.index)].copy()
Xs = d[list(S.columns)].values; Xc = num.loc[d["patient"].values].values
y = (d["group"] == "ADVANCED").astype(int).values; site = d["site"].astype(str).values
print("patients:", len(d), "| early", int((1 - y).sum()), "| advanced", int(y.sum()))
print("early by hospital:", dict(pd.Series(site[y == 0]).value_counts()))
print("advanced by hospital:", dict(pd.Series(site[y == 1]).value_counts()))
ns = Xs.shape[1]

class Fuse(BaseEstimator, TransformerMixin):
    """columns [:ns] = slide, [ns:] = CT; use=('s'),('c') or ('s','c'); PCA fitted on the training fold only."""
    def __init__(self, use=("s", "c")): self.use = use
    def fit(self, X, y=None):
        self.p = {}
        for m, sl in (("s", slice(0, ns)), ("c", slice(ns, None))):
            if m in self.use: self.p[m] = (sl, make_pipeline(StandardScaler(), PCA(K, random_state=0)).fit(X[:, sl]))
        return self
    def transform(self, X): return np.hstack([p.transform(X[:, sl]) for sl, p in self.p.values()])
def model(use): return make_pipeline(Fuse(use), LogisticRegression(C=0.1, class_weight="balanced", max_iter=2000))

def within_auc(score, y, site):
    num_ = den = 0.0
    for s in np.unique(site):
        m = site == s; e = score[m & (y == 0)]; a = score[m & (y == 1)]
        if len(e) and len(a):
            diff = a[:, None] - e[None, :]; num_ += (diff > 0).sum() + 0.5 * (diff == 0).sum(); den += diff.size
    return num_ / den if den else np.nan
X = np.hstack([Xs, Xc])
def stats(use, yy, reps=3):
    b = np.mean([within_auc(cross_val_predict(model(use), X, yy, cv=StratifiedKFold(5, shuffle=True, random_state=r),
                 method="predict_proba")[:, 1], yy, site) for r in range(reps)])
    c = within_auc(cross_val_predict(model(use), X, yy, groups=site, cv=LeaveOneGroupOut(), method="predict_proba")[:, 1], yy, site)
    return np.array([b, c])
def shuffle(yy, rng):
    yp = yy.copy()
    for s in np.unique(site):
        ix = np.where(site == s)[0]; yp[ix] = yy[rng.permutation(ix)]
    return yp
mods = {"slide only": ("s",), "CT only": ("c",), "slide + CT": ("s", "c")}
obs = {k: stats(u, y) for k, u in mods.items()}
rng = np.random.default_rng(11); nulls = {k: [] for k in mods}
for _ in range(n_perm):
    yp = shuffle(y, rng)
    for k, u in mods.items(): nulls[k].append(stats(u, yp, 1))
nulls = {k: np.array(v) for k, v in nulls.items()}
rows = []
print("\n                  B within-hosp CV (null97.5, p)       C leave-one-hosp-out (null97.5, p)")
for k in mods:
    out = []
    for i in (0, 1):
        p = (1 + (nulls[k][:, i] >= obs[k][i]).sum()) / (1 + n_perm); q = np.nanquantile(nulls[k][:, i], .975)
        out.append((obs[k][i], q, p)); rows.append([k, "BC"[i], round(obs[k][i], 3), round(q, 3), round(p, 3)])
    print(f"  {k:12s}   {out[0][0]:.3f} ({out[0][1]:.3f}, {out[0][2]:.3f})            {out[1][0]:.3f} ({out[1][1]:.3f}, {out[1][2]:.3f})")
print("\nDoes adding CT improve the slide model? (fused minus slide-only; permutation p for a positive difference)")
for i, lab in enumerate(["B", "C"]):
    dobs = obs["slide + CT"][i] - obs["slide only"][i]
    dn = nulls["slide + CT"][:, i] - nulls["slide only"][:, i]
    p = (1 + (dn >= dobs).sum()) / (1 + n_perm)
    print(f"  {lab}: difference {dobs:+.3f}   p = {p:.3f}"); rows.append(["fused - slide", lab, round(dobs, 3), "", round(p, 3)])
pd.DataFrame(rows, columns=["model", "test", "auc_or_diff", "null_975", "p"]).to_csv("multimodal_results.csv", index=False)
print("\nsaved multimodal_results.csv")
