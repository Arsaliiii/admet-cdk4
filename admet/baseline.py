import sys
import time
import numpy as np
import pandas as pd
from pathlib import Path
from sklearn.ensemble import (RandomForestRegressor, RandomForestClassifier,
                              HistGradientBoostingRegressor, HistGradientBoostingClassifier)
from sklearn.impute import SimpleImputer
from sklearn.metrics import (mean_squared_error, r2_score,
                             roc_auc_score, matthews_corrcoef)

from admet.split import scaffold_split
from admet.features import morgan, rdkit_desc

N_SEEDS = {"solubility": 5, "herg": 20, "cyp3a4": 5}
TRIVIAL = ["MolWt", "MolLogP"]
PRED_ROWS = []

def get_features(name, smiles):
    cache = Path(f"data/feat_{name}.npz")
    if cache.exists():
        print(f"[{name}] loading cached features", flush=True)
        z = np.load(cache, allow_pickle=True)
        return z["fp"], z["desc"], list(z["names"])
    t = time.time()
    print(f"[{name}] computing features for {len(smiles)} molecules...", flush=True)
    fp = morgan(smiles)
    desc, names = rdkit_desc(smiles)
    np.savez_compressed(cache, fp=fp, desc=desc, names=np.array(names))
    print(f"[{name}] features done in {time.time()-t:.0f}s", flush=True)
    return fp, desc, names


def make_model(task, seed, kind="rf"):
    if kind == "rf":
        kw = dict(n_estimators=300, n_jobs=-1, random_state=seed)
        return RandomForestRegressor(**kw) if task == "regression" else RandomForestClassifier(**kw)
    kw = dict(max_iter=300, learning_rate=0.05, random_state=seed)
    return (HistGradientBoostingRegressor(**kw) if task == "regression"
            else HistGradientBoostingClassifier(**kw))


def score(task, model, X, y):
    if task == "regression":
        p = model.predict(X)
        return {"rmse": mean_squared_error(y, p) ** 0.5, "r2": r2_score(y, p)}
    p = model.predict_proba(X)[:, 1]
    return {"auroc": roc_auc_score(y, p), "mcc": matthews_corrcoef(y, p > 0.5)}


def run(name):
    df = pd.read_csv(f"data/clean_{name}.csv")
    task = df["task"].iloc[0]
    y = df["y"].values
    fp, desc, names = get_features(name, df["smiles"])
    X_full = np.hstack([fp, desc])
    X_triv = desc[:, [names.index(c) for c in TRIVIAL]]

    rows = []
    for seed in range(N_SEEDS[name]):
        tr, te = scaffold_split(df["smiles"], seed=seed)
        for label, X, kind in [("rf_full", X_full, "rf"),
                               ("hgb_full", X_full, "hgb"),
                               ("trivial_mw_logp", X_triv, "rf")]:
            imp = SimpleImputer(strategy="median").fit(X[tr])
            m = make_model(task, seed, kind).fit(imp.transform(X[tr]), y[tr])
            Xte = imp.transform(X[te])
            s = score(task, m, Xte, y[te])
            if task != "regression":
                prob = m.predict_proba(Xte)[:, 1]
                for i, yt, pp in zip(te, y[te], prob):
                    PRED_ROWS.append({"endpoint": name, "model": label, "seed": seed,
                                      "smiles": df["smiles"].iloc[i],
                                      "y_true": int(yt), "y_prob": float(pp)})
            print(f"[{name}] seed {seed} {label}: {s}", flush=True)
            rows.append({"endpoint": name, "model": label, "seed": seed, **s})
    return pd.DataFrame(rows)


def paired_report(res, name):
    d = res[res.endpoint == name]
    col = "rmse" if name == "solubility" else "auroc"
    p = d.pivot(index="seed", columns="model", values=col)
    diff = p["hgb_full"] - p["rf_full"]
    better = (diff < 0).sum() if col == "rmse" else (diff > 0).sum()
    print(f"{name}: hgb - rf on {col}: mean {diff.mean():.3f}, "
          f"std {diff.std():.3f}, hgb better in {better}/{len(diff)} seeds")


if __name__ == "__main__":
    names_to_run = sys.argv[1:] or list(N_SEEDS)
    res = pd.concat([run(n) for n in names_to_run], ignore_index=True)
    tag = "_".join(names_to_run)
    res.to_csv(f"out/baseline_runs_{tag}.csv", index=False)
    summary = res.drop(columns="seed").groupby(["endpoint", "model"]).agg(["mean", "std"]).round(3)
    print(summary)
    summary.to_csv(f"out/baseline_summary_{tag}.csv")
    if PRED_ROWS:
        pd.DataFrame(PRED_ROWS).to_csv(f"out/predictions_{tag}.csv", index=False)
    for n in names_to_run:
        paired_report(res, n)