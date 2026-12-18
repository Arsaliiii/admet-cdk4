import sys
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import rdFingerprintGenerator

RDLogger.DisableLog("rdApp.*")

path, col = sys.argv[1], sys.argv[2]
d = pd.read_csv(path).drop_duplicates(subset=col).copy()

d["flat"] = [
    Chem.MolToSmiles(Chem.MolFromSmiles(s), isomericSmiles=False) for s in d[col]
]
# keep only compounds whose flat structure has more than one stereo form
d = d[d.groupby("flat")[col].transform("nunique") > 1].copy()
n_groups = d["flat"].nunique()
print(f"{path}: {len(d)} rows in {n_groups} stereo groups")

for chir in (False, True):
    gen = rdFingerprintGenerator.GetMorganGenerator(
        radius=2, fpSize=2048, includeChirality=chir
    )
    d["fp"] = [
        gen.GetFingerprintAsNumPy(Chem.MolFromSmiles(s)).tobytes() for s in d[col]
    ]
    per_group = d.groupby("flat")["fp"].nunique()
    n_ident = int((per_group == 1).sum())
    n_rows_lost = len(d) - d.groupby(["flat", "fp"]).ngroups
    print(
        f"  includeChirality={chir}: groups with identical vectors = {n_ident}/{n_groups}, "
        f"rows sharing a vector with a stereoisomer = {n_rows_lost}"
    )