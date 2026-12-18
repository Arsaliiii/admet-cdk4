# admet/check_label_conflict.py
import sys
import pandas as pd
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

path, task = sys.argv[1], sys.argv[2]        # task: cls or reg
d = pd.read_csv(path).drop_duplicates(subset="smiles").copy()
d["flat"] = [Chem.MolToSmiles(Chem.MolFromSmiles(s), isomericSmiles=False) for s in d["smiles"]]
d = d[d.groupby("flat")["smiles"].transform("nunique") > 1]
g = d.groupby("flat")["y"]
if task == "cls":
    bad = (g.nunique() > 1).sum()
else:
    bad = ((g.max() - g.min()) > 1.0).sum()   # same 1.0 log-unit limit as your dedup
print(f"{path}: {bad}/{d['flat'].nunique()} stereo groups have conflicting labels")