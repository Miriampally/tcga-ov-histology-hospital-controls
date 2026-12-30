"""Slide-based staging (early vs advanced) with hospital-site controls. TCGA-OV frozen slides.
Usage: python analyze_slides.py <slide_features.csv> <selected_slides.csv> [ct_features.csv] [n_perm=200]
Model: standardise -> PCA(20) -> logistic regression (class-balanced). One slide per patient.
Reports (AUC 0.5 = no signal):
  A  5-fold CV, patients pooled: AUC (mixes between-site and within-site information)
  B  the same predictions scored WITHIN sites only (early-vs-advanced pairs from the same hospital)
  C  leave-one-site-out, scored within the held-out site
  D  site-only model (hospital one-hot) and 'can the slide image features tell the hospital?'
  p-values: labels shuffled WITHIN each site (keeps each hospital's early rate), n_perm times.
Optional: CT check on patients with both slide and CT features."""
import sys, numpy as np, pandas as pd, warnings
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.decomposition import PCA
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold, LeaveOneGroupOut, cross_val_predict
from sklearn.metrics import roc_auc_score
warnings.filterwarnings("ignore")
feat_csv, sel_csv = sys.argv[1], sys.argv[2]
ct_csv = sys.argv[3] if len(sys.argv) > 3 and sys.argv[3].lower().endswith(".csv") else None
n_perm = int([a for a in sys.argv[3:] if a.isdigit()][0]) if any(a.isdigit() for a in sys.argv[3:]) else 200

sel = pd.read_csv(sel_csv).set_index("slide")
F = pd.read_csv(feat_csv).set_index("slide")
d = sel.join(F, how="inner")
cols = [c for c in F.columns]
y = (d["group"] == "ADVANCED").astype(int).values
site = d["site"].astype(str).values
X = d[cols].values
print("slides:", len(d), "| early", int((1 - y).sum()), "| advanced", int(y.sum()), "| sites", len(set(site)))

def model(k=20): return make_pipeline(StandardScaler(), PCA(k, random_state=0), LogisticRegression(C=0.1, class_weight="balanced", max_iter=2000))

def within_auc(score, y, site):
    num = den = 0.0
    for s in np.unique(site):
        m = site == s; e = score[m & (y == 0)]; a = score[m & (y == 1)]
        if len(e) and len(a):
            diff = a[:, None] - e[None, :]          # advanced should score higher
            num += (diff > 0).sum() + 0.5 * (diff == 0).sum(); den += diff.size
    return num / den if den else np.nan

def cv_scores(X, y, seed):
    return cross_val_predict(model(), X, y, cv=StratifiedKFold(5, shuffle=True, random_state=seed), method="predict_proba")[:, 1]
def loso_scores(X, y, site):
    return cross_val_predict(model(), X, y, groups=site, cv=LeaveOneGroupOut(), method="predict_proba")[:, 1]

def stats(X, y, site, reps=3):
    a = np.mean([roc_auc_score(y, cv_scores(X, y, r)) for r in range(reps)])
    b = np.mean([within_auc(cv_scores(X, y, r), y, site) for r in range(reps)])
    c = within_auc(loso_scores(X, y, site), y, site)
    return a, b, c

def perm_within_site(y, site, rng):
    yp = y.copy()
    for s in np.unique(site):
        ix = np.where(site == s)[0]; yp[ix] = y[rng.permutation(ix)]
    return yp

def report(name, X, y, site, reps=3):
    obs = stats(X, y, site, reps)
    rng = np.random.default_rng(7); nulls = np.array([stats(X, perm_within_site(y, site, rng), site, 1) for _ in range(n_perm)])
    out = []
    for i, lab in enumerate(["A pooled CV AUC", "B within-site CV AUC", "C leave-one-site-out within-site AUC"]):
        p = (1 + (nulls[:, i] >= obs[i]).sum()) / (1 + n_perm)
        print(f"  {lab:40s} {obs[i]:.3f}   null 97.5%: {np.nanquantile(nulls[:, i], .975):.3f}   p = {p:.3f}")
        out.append([name, lab, round(obs[i], 3), round(float(np.nanquantile(nulls[:, i], .975)), 3), round(p, 3)])
    return out

res = []
print("\n[1] All slides"); res += report("all slides", X, y, site)
ts = (d["kind"] == "TS").values
print("\n[2] Top-slide (TS) only, n =", int(ts.sum())); res += report("TS only", X[ts], y[ts], site[ts])

print("\n[3] Hospital controls")
S = pd.get_dummies(pd.Series(site)).values.astype(float)
a_site = np.mean([roc_auc_score(y, cross_val_predict(LogisticRegression(C=1.0, class_weight="balanced", max_iter=1000), S, y,
                  cv=StratifiedKFold(5, shuffle=True, random_state=r), method="predict_proba")[:, 1]) for r in range(3)])
print(f"  site-only model, pooled CV AUC            {a_site:.3f}   (what the hospital alone predicts)")
big = pd.Series(site).value_counts(); keep = np.isin(site, big[big >= 5].index)
acc = np.mean(cross_val_predict(make_pipeline(StandardScaler(), PCA(20, random_state=0), LogisticRegression(C=0.1, max_iter=2000)),
              X[keep], site[keep], cv=StratifiedKFold(5, shuffle=True, random_state=0)) == site[keep])
print(f"  image features -> hospital, CV accuracy   {acc:.3f}   (always guessing the biggest site: {big.max()/big.sum():.3f})")
res.append(["site only", "A pooled CV AUC", round(a_site, 3), "", ""]); res.append(["features->site", "accuracy", round(acc, 3), "", ""])

if ct_csv:
    print("\n[4] Does CT add anything? (patients with slide + CT features)")
    ct = pd.read_csv(ct_csv).drop_duplicates("tcga_patient_id").set_index("tcga_patient_id")
    num = ct.select_dtypes("number"); num = num.loc[:, num.std() > 0]
    pid = d["patient"].values; has = np.isin(pid, num.index)
    print("  patients with both:", int(has.sum()), "| early", int((1 - y[has]).sum()), "| sites", sorted(set(site[has])))
    if has.sum() >= 20 and (1 - y[has]).sum() >= 5:
        Xs, Xc = X[has], num.loc[pid[has]].values; yy, ss = y[has], site[has]
        for nm, XX in [("slide only", Xs), ("CT only", Xc), ("slide + CT", np.hstack([Xs, Xc]))]:
            r = report(nm, XX, yy, ss, reps=3)
            res += [[("CT check: " + nm)] + x[1:] for x in r]
    else: print("  too few to test.")
pd.DataFrame(res, columns=["analysis", "measure", "value", "null_975", "p"]).to_csv("slide_results.csv", index=False)
print("\nsaved slide_results.csv")
