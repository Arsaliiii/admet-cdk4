import sys
import numpy as np
import pandas as pd
from sklearn.impute import SimpleImputer

from admet.baseline import get_features, make_model
from admet.features import morgan, rdkit_desc
from admet.standardize import standardize_smiles, element_status
from admet.domain import max_tanimoto, BEST

ENDPOINTS = ["solubility", "herg", "cyp3a4"]
CONF_BINS, CONF_LABELS = [0, 0.4, 0.6, 1.01], ["low", "medium", "high"]


def prepare(path, col):
    df = pd.read_csv(path).copy()
    df["input_smiles"] = df[col]
    df["status"] = df["input_smiles"].apply(element_status)
    df["smiles"] = None
    ok = df["status"] == "ok"
    df.loc[ok, "smiles"] = df.loc[ok, "input_smiles"].apply(standardize_smiles)
    df.loc[ok & df["smiles"].isna(), "status"] = "standardize_failed"
    return df


def predict_endpoint(name, smiles):
    train = pd.read_csv(f"data/clean_{name}.csv")
    task = train["task"].iloc[0]
    fp, desc, _ = get_features(name, train["smiles"])
    X = np.hstack([fp, desc])
    imp = SimpleImputer(strategy="median").fit(X)
    model = make_model(task, 0, BEST[name]).fit(imp.transform(X), train["y"].values)

    q_fp = morgan(smiles)
    q_desc, _ = rdkit_desc(smiles)
    Xq = imp.transform(np.hstack([q_fp, q_desc]))
    pred = model.predict(Xq) if task == "regression" else model.predict_proba(Xq)[:, 1]
    return pred, max_tanimoto(q_fp, fp)


if __name__ == "__main__":
    path, col = sys.argv[1], sys.argv[2]
    df = prepare(path, col)
    ok = df["status"] == "ok"
    smi = df.loc[ok, "smiles"].tolist()
    print("status counts:", df["status"].value_counts().to_dict(), flush=True)

    for n in ENDPOINTS:
        pred, sim = predict_endpoint(n, smi)
        df.loc[ok, f"{n}_pred"] = pred
        df.loc[ok, f"{n}_sim"] = sim
        df[f"{n}_conf"] = pd.cut(df[f"{n}_sim"], CONF_BINS, labels=CONF_LABELS, right=False)
        print(f"[{n}] done", flush=True)

    df["flag_low_solubility"] = df["solubility_pred"] < -4          # logS < -4 (convention)
    df["flag_herg_risk"] = df["herg_pred"] >= 0.5
    df["flag_cyp3a4_inhibitor"] = df["cyp3a4_pred"] >= 0.5
    df.to_csv("out/cdk4_admet_profile.csv", index=False)

    print("\n--- summary ---")
    for n in ENDPOINTS:
        s = df[f"{n}_sim"].dropna()
        print(f"{n}: median max-sim {s.median():.2f} | confidence "
              f"{df[f'{n}_conf'].value_counts().to_dict()}")
    for f in ["flag_low_solubility", "flag_herg_risk", "flag_cyp3a4_inhibitor"]:
        print(f"{f}: {int(df[f].sum())} of {int(ok.sum())}")