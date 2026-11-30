import pandas as pd
from rdkit import Chem, RDLogger
from tdc.single_pred import ADME, Tox

RDLogger.DisableLog("rdApp.*")

ENDPOINTS = {
    "solubility": (ADME, "Solubility_AqSolDB", "regression"),
    "herg": (Tox, "hERG", "classification"),
    "cyp3a4": (ADME, "CYP3A4_Veith", "classification"),
}


def load_endpoint(name):
    cls, tdc_name, task = ENDPOINTS[name]
    df = cls(name=tdc_name, path="data").get_data()
    df = df.rename(columns={"Drug": "smiles", "Y": "y"})
    df = df[["smiles", "y"]].copy()
    df["task"] = task
    return df


def inspect_endpoint(df, name=""):
    task = df["task"].iloc[0]
    print(f"\n=== {name} ({task}) ===")
    print("shape:", df.shape)
    print("nulls:", int(df.isna().sum().sum()))

    if task == "classification":
        print("label balance:", df["y"].value_counts().to_dict())
    else:
        print(f"y min/mean/max: {df['y'].min():.2f} / {df['y'].mean():.2f} / {df['y'].max():.2f}")
        print("10 lowest y:")
        print(df.nsmallest(10, "y")[["smiles", "y"]].to_string(index=False))

    invalid = sum(Chem.MolFromSmiles(s) is None for s in df["smiles"])
    print("invalid SMILES:", invalid)

    dup_mask = df["smiles"].duplicated(keep=False)
    print("rows with duplicated SMILES:", int(dup_mask.sum()))
    if dup_mask.any():
        g = df[dup_mask].groupby("smiles")["y"]
        if task == "classification":
            conflicts = int((g.nunique() > 1).sum())
        else:
            conflicts = int(((g.max() - g.min()) > 1.0).sum())
        print("duplicate groups with conflicting labels:", conflicts)


if __name__ == "__main__":
    for n in ENDPOINTS:
        inspect_endpoint(load_endpoint(n), n)