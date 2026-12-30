"""Does CT predict overall survival in TCGA-OV? Quick check with site controls.
Usage: python survival_check.py <REBUILT_FEATURES_csv>
Needs: pip install lifelines requests pandas scikit-learn
Prints cross-validated C-index (0.5 = no signal) with a permutation test, for:
 - CT features (91 whole-volume features -> 5 PCA components -> penalised Cox)
 - site only (tissue source site dummies) as the confounding baseline
 - stage only (early vs advanced) as the clinical baseline
 - CT features after stratifying by site (within-site ranking)
Writes survival_clinical.csv and survival_results.csv"""
import sys, json, warnings, requests, numpy as np, pandas as pd
from lifelines import CoxPHFitter
from lifelines.utils import concordance_index
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import KFold
warnings.filterwarnings("ignore")

feat = pd.read_csv(sys.argv[1])
feat = feat.drop_duplicates("tcga_patient_id").set_index("tcga_patient_id")
num = feat.drop(columns=[c for c in ["endpoint"] if c in feat.columns]).select_dtypes("number")
num = num.loc[:, num.std() > 0]

r = requests.get("https://api.gdc.cancer.gov/cases", params={
    "filters": json.dumps({"op": "in", "content": {"field": "project.project_id", "value": ["TCGA-OV"]}}),
    "fields": "submitter_id,demographic.vital_status,demographic.days_to_death,"
              "diagnoses.days_to_last_follow_up,diagnoses.figo_stage",
    "size": "1000", "format": "JSON"}, timeout=120)
r.raise_for_status()
rows = []
for h in r.json()["data"]["hits"]:
    dm = h.get("demographic") or {}; dg = (h.get("diagnoses") or [{}])[0]
    dead = (dm.get("vital_status") or "").lower() == "dead"
    t = dm.get("days_to_death") if dead else dg.get("days_to_last_follow_up")
    f = (dg.get("figo_stage") or "").upper().replace("STAGE", "").strip()
    rows.append(dict(pid=h["submitter_id"], time=t, event=int(dead),
                     advanced=int(f.startswith(("III", "IV"))), stage_known=int(f.startswith("I"))))
clin = pd.DataFrame(rows).set_index("pid")
clin.to_csv("survival_clinical.csv")
d = clin.join(num, how="inner").dropna(subset=["time"])
d = d[(d.time > 0) & (d.stage_known == 1)]
d["site"] = d.index.str.split("-").str[1]
print("patients:", len(d), "| deaths:", int(d.event.sum()), "| median follow-up (days):", int(d.time.median()))
cols = list(num.columns)
sites = pd.get_dummies(d["site"], prefix="s", dtype=float)
sites = sites.loc[:, sites.sum() >= 1]

def cv_c(make_X, df, time, event, seed=0, reps=5, strata=None):
    """Mean cross-validated C-index. make_X(train_idx, test_idx) -> (Xtr, Xte)."""
    cs = []
    for rep in range(reps):
        kf = KFold(5, shuffle=True, random_state=seed + rep)
        pred = np.zeros(len(df))
        for tr, te in kf.split(df):
            Xtr, Xte = make_X(tr, te)
            tr_df = pd.DataFrame(Xtr, columns=[f"x{i}" for i in range(Xtr.shape[1])])
            tr_df["T"] = time[tr]; tr_df["E"] = event[tr]
            try:
                m = CoxPHFitter(penalizer=1.0).fit(tr_df, "T", "E")
                pred[te] = m.predict_partial_hazard(pd.DataFrame(Xte, columns=tr_df.columns[:-2])).values
            except Exception:
                pred[te] = 0.0
        cs.append(concordance_index(time, -pred, event))
    return float(np.mean(cs))

def ct_X(df, k=5):
    X = df[cols].values
    def f(tr, te):
        sc = StandardScaler().fit(X[tr]); p = PCA(min(k, len(tr) - 1)).fit(sc.transform(X[tr]))
        return p.transform(sc.transform(X[tr])), p.transform(sc.transform(X[te]))
    return f
def fixed_X(M):
    return lambda tr, te: (M[tr], M[te])

def perm_p(make_X, df, time, event, obs, n=100, seed=1):
    rng = np.random.default_rng(seed); null = []
    for i in range(n):
        p = rng.permutation(len(df))
        null.append(cv_c(make_X, df, time[p], event[p], seed=100 + i, reps=1))
    null = np.array(null)
    return float((1 + (null >= obs).sum()) / (1 + n)), float(np.quantile(null, 0.975))

T, E = d.time.values.astype(float), d.event.values.astype(int)
out = []
tests = [("CT features (all)", ct_X(d)),
         ("site only", fixed_X(sites.values)),
         ("stage only (advanced vs early)", fixed_X(d[["advanced"]].values.astype(float)))]
for name, mk in tests:
    c = cv_c(mk, d, T, E)
    p, q = perm_p(mk, d, T, E, c)
    print(f"{name:34s} C-index {c:.3f}  permutation p {p:.3f}  null 97.5% {q:.3f}")
    out.append([name, round(c, 3), round(p, 3), round(q, 3)])

# within-site: pair-wise C-index only over patients of the same site
def within_site(df, scores):
    conc = disc = 0
    for s, g in df.groupby("site"):
        idx = np.where(df.site.values == s)[0]
        for i in idx:
            for j in idx:
                if E[i] == 1 and T[i] < T[j]:
                    conc += scores[i] > scores[j]; disc += scores[i] < scores[j]
    return conc / (conc + disc) if conc + disc else np.nan
def cv_scores(seed=0, y_perm=None):
    kf = KFold(5, shuffle=True, random_state=seed); pred = np.zeros(len(d)); mk = ct_X(d)
    TT, EE = (T, E) if y_perm is None else (T[y_perm], E[y_perm])
    for tr, te in kf.split(d):
        Xtr, Xte = mk(tr, te)
        tdf = pd.DataFrame(Xtr, columns=[f"x{i}" for i in range(Xtr.shape[1])]); tdf["T"] = TT[tr]; tdf["E"] = EE[tr]
        try:
            m = CoxPHFitter(penalizer=1.0).fit(tdf, "T", "E")
            pred[te] = m.predict_partial_hazard(pd.DataFrame(Xte, columns=tdf.columns[:-2])).values
        except Exception: pass
    return pred
obs = np.nanmean([within_site(d, -cv_scores(s)) for s in range(5)])
rng = np.random.default_rng(2); null = []
Tb, Eb = T.copy(), E.copy()
for i in range(100):
    # shuffle survival within each site so site is preserved
    p = np.arange(len(d))
    for s in d.site.unique():
        ix = np.where(d.site.values == s)[0]; p[ix] = rng.permutation(ix)
    null.append(within_site(d, -cv_scores(100 + i, p)))
null = np.array(null)
pw = (1 + (null >= obs).sum()) / (1 + len(null))
print(f"{'CT features, within-site only':34s} C-index {obs:.3f}  permutation p {pw:.3f}  null 97.5% {np.nanquantile(null,0.975):.3f}")
out.append(["CT within-site", round(obs, 3), round(pw, 3), round(float(np.nanquantile(null, 0.975)), 3)])
pd.DataFrame(out, columns=["model", "c_index", "perm_p", "null_975"]).to_csv("survival_results.csv", index=False)
print("\nsaved survival_results.csv")
