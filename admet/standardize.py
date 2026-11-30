import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem.MolStandardize import rdMolStandardize

from admet.load import ENDPOINTS, load_endpoint

RDLogger.DisableLog("rdApp.*")

ORGANIC = {1, 6, 7, 8, 9, 15, 16, 17, 35, 53}          # H C N O F P S Cl Br I
COUNTERIONS = {3, 11, 12, 19, 20}                      # Li Na Mg K Ca (allowed in raw salts)
RAW_ALLOWED = ORGANIC | COUNTERIONS

HEAVY_MIN, HEAVY_MAX = 5, 100   # applied to regression (solubility) only
SPREAD_MAX = 1.0                # max y spread inside a regression duplicate group


def element_status(smi):
    """Check the RAW molecule before fragment stripping removes metals."""
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        return "standardize_failed"
    if any(a.GetAtomicNum() not in RAW_ALLOWED for a in mol.GetAtoms()):
        return "non_organic"
    return "ok"


def standardize_smiles(smi):
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        return None
    try:
        mol = rdMolStandardize.Cleanup(mol)
        mol = rdMolStandardize.LargestFragmentChooser().choose(mol)
        mol = rdMolStandardize.Uncharger().uncharge(mol)
        out = Chem.MolToSmiles(mol)
        if not out or Chem.MolFromSmiles(out) is None:   # round-trip check
            return None
        return out
    except Exception:
        return None


def run_standardize(df, name):
    task = df["task"].iloc[0]
    df = df.reset_index(drop=True).copy()
    drops = []

    def drop(sub, reason):
        if len(sub):
            d = sub[["smiles", "y"]].copy()
            d["endpoint"], d["reason"] = name, reason
            drops.append(d)

    # 1. raw element check (invalid + metals), before standardization
    df["status"] = df["smiles"].apply(element_status)
    for reason in ("standardize_failed", "non_organic"):
        drop(df[df["status"] == reason], reason)
    df = df[df["status"] == "ok"].copy()

    # 2. standardize
    df["std"] = df["smiles"].apply(standardize_smiles)
    drop(df[df["std"].isna()], "standardize_failed")
    df = df[df["std"].notna()].copy()

    # 3. organic check on the kept fragment + heavy atom count
    mols = df["std"].apply(Chem.MolFromSmiles)
    df["heavy"] = mols.apply(lambda m: m.GetNumHeavyAtoms())
    bad = mols.apply(lambda m: any(a.GetAtomicNum() not in ORGANIC for a in m.GetAtoms()))
    drop(df[bad], "non_organic")
    df = df[~bad].copy()

    if task == "regression":
        out_of_size = (df["heavy"] < HEAVY_MIN) | (df["heavy"] > HEAVY_MAX)
        drop(df[out_of_size], "size_filter")
        df = df[~out_of_size].copy()

    # 4. deduplicate on standardized SMILES
    g = df.groupby("std")["y"]
    if task == "classification":
        conflict = g.transform("nunique") > 1
    else:
        conflict = (g.transform("max") - g.transform("min")) > SPREAD_MAX
    drop(df[conflict], "conflicting_duplicate")
    df = df[~conflict]

    n_before_merge = len(df)
    clean = df.groupby("std", as_index=False).agg(y=("y", "mean"))
    clean = clean.rename(columns={"std": "smiles"})
    clean["task"] = task
    merged = n_before_merge - len(clean)

    drop_log = pd.concat(drops, ignore_index=True) if drops else pd.DataFrame(
        columns=["smiles", "y", "endpoint", "reason"])
    return clean, drop_log, merged


if __name__ == "__main__":
    all_logs = []
    for n in ENDPOINTS:
        raw = load_endpoint(n)
        clean, log, merged = run_standardize(raw, n)
        clean.to_csv(f"data/clean_{n}.csv", index=False)
        all_logs.append(log)
        print(f"\n=== {n} ===")
        print(f"rows before: {len(raw)}   after: {len(clean)}")
        print("dropped by reason:", log["reason"].value_counts().to_dict())
        print("agreeing duplicates merged:", merged)
    pd.concat(all_logs).to_csv("out/drop_log.csv", index=False)