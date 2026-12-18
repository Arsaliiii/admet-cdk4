import sys
import numpy as np
import pandas as pd
from sklearn.metrics import (roc_auc_score, average_precision_score, brier_score_loss,
                             matthews_corrcoef, roc_curve)

ep = sys.argv[1]                                   # herg or cyp3a4
chosen = sys.argv[2] if len(sys.argv) > 2 else "rf_full"
d = pd.read_csv(f"out/predictions_{ep}.csv")


def spec_at_sens(y, p, target=0.95):
    fpr, tpr, _ = roc_curve(y, p)
    return 1 - fpr[tpr >= target].min()


rows = []
for (model, seed), g in d.groupby(["model", "seed"]):
    y, p = g["y_true"].values, g["y_prob"].values
    pred = p > 0.5
    tp = int(((pred) & (y == 1)).sum()); fn = int(((~pred) & (y == 1)).sum())
    tn = int(((~pred) & (y == 0)).sum()); fp = int(((pred) & (y == 0)).sum())
    rows.append({
        "model": model, "seed": seed, "n_test": len(y), "prevalence": y.mean(),
        "auroc": roc_auc_score(y, p), "mcc": matthews_corrcoef(y, pred),
        "sensitivity": tp / (tp + fn), "specificity": tn / (tn + fp),
        "fnr": fn / (tp + fn), "precision": tp / (tp + fp) if tp + fp else np.nan,
        "pr_auc": average_precision_score(y, p), "brier": brier_score_loss(y, p),
        "spec_at_95sens": spec_at_sens(y, p),
    })

r = pd.DataFrame(rows)
r.to_csv(f"out/{ep}_metrics_per_seed.csv", index=False)
summary = r.drop(columns="seed").groupby("model").agg(["mean", "std"]).round(3)
print(f"=== {ep}: metrics at threshold 0.5, mean/std over seeds ===")
print(summary.T.to_string())

c = d[d["model"] == chosen].copy()
c["bin"] = pd.cut(c["y_prob"], np.linspace(0, 1, 11), include_lowest=True)
cal = (c.groupby("bin", observed=True)
         .agg(n=("y_true", "size"), mean_pred=("y_prob", "mean"), observed=("y_true", "mean"))
         .round(3))
cal.to_csv(f"out/{ep}_calibration_{chosen}.csv")
print(f"\n=== calibration, {chosen}, pooled over seeds ===")
print(cal.to_string())