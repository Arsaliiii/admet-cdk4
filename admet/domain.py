import sys
import numpy as np
import pandas as pd
from sklearn.impute import SimpleImputer
from sklearn.metrics import roc_auc_score, accuracy_score

from admet.baseline import get_features, make_model, N_SEEDS
from admet.split import scaffold_split

BEST = {"solubility": "hgb", "herg": "rf", "cyp3a4": "hgb"}
BINS = [0.0, 0.4, 0.6, 0.8, 1.01]
LABELS = ["<0.4", "0.4-0.6", "0.6-0.8", ">=0.8"]


def max_tanimoto(Xq, Xref, chunk=1000):
    """Max Tanimoto of each query fingerprint to any reference fingerprint."""
    Xq = Xq.astype(np.float32)
    Xref = Xref.astype(np.float32)
    nq, nr = Xq.sum(1), Xref.sum(1)
    out = np.empty(len(Xq), dtype=np.float32)
    for i in range(0, len(Xq), chunk):
        inter = Xq[i:i + chunk] @ Xref.T
        union = nq[i:i + chunk, None] + nr[None, :] - inter
        out[i:i + chunk] = (inter / np.maximum(union, 1)).max(1)
    return out


def collect(name):
    df = pd.read_csv(f"data/clean_{name}.csv")
    task = df["task"].iloc[0]
    y = df["y"].values
    fp, desc, names = get_features(name, df["smiles"])
    X = np.hstack([fp, desc])

    parts = []
    for seed in range(N_SEEDS[name]):
        tr, te = scaffold_split(df["smiles"], seed=seed)
        imp = SimpleImputer(strategy="median").fit(X[tr])
        m = make_model(task, seed, BEST[name]).fit(imp.transform(X[tr]), y[tr])
        Xte = imp.transform(X[te])
        pred = m.predict(Xte) if task == "regression" else m.predict_proba(Xte)[:, 1]
        parts.append(pd.DataFrame({
            "endpoint": name, "seed": seed,
            "sim": max_tanimoto(fp[te], fp[tr]), "y": y[te], "pred": pred}))
        print(f"[{name}] seed {seed} done", flush=True)
    return pd.concat(parts, ignore_index=True), task


def report(d, task, name):
    d = d.copy()
    d["bin"] = pd.cut(d["sim"], BINS, labels=LABELS, right=False)
    print(f"\n=== {name} ({BEST[name]}) | test max-sim quantiles 10/50/90: "
          f"{d.sim.quantile([.1, .5, .9]).round(2).tolist()} ===")
    for b, g in d.groupby("bin", observed=True):
        if task == "regression":
            rmse = float(np.sqrt(np.mean((g.pred - g.y) ** 2)))
            print(f"  sim {b:8s} n={len(g):5d}  rmse={rmse:.3f}")
        else:
            acc = accuracy_score(g.y, g.pred > 0.5)
            auc = roc_auc_score(g.y, g.pred) if g.y.nunique() == 2 else float("nan")
            print(f"  sim {b:8s} n={len(g):5d}  auroc={auc:.3f}  acc={acc:.3f}")


if __name__ == "__main__":
    for n in (sys.argv[1:] or list(N_SEEDS)):
        d, task = collect(n)
        d.to_csv(f"out/domain_{n}.csv", index=False)
        report(d, task, n)