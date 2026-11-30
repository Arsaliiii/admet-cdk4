import pandas as pd
from rdkit import Chem, RDLogger
from collections import Counter

RDLogger.DisableLog("rdApp.*")

log = pd.read_csv("out/drop_log.csv")

# counts per endpoint and reason
print(log.groupby(["endpoint", "reason"]).size())

# which elements caused non_organic drops in solubility
allowed = {1, 6, 7, 8, 9, 15, 16, 17, 35, 53, 3, 11, 12, 19, 20}
no = log[(log.endpoint == "solubility") & (log.reason == "non_organic")]
c = Counter()
for s in no.smiles:
    m = Chem.MolFromSmiles(s)
    if m:
        c.update({a.GetSymbol() for a in m.GetAtoms() if a.GetAtomicNum() not in allowed})
print("\nelements in dropped solubility non_organic rows:", c.most_common(10))

# size filter breakdown
sz = log[(log.endpoint == "solubility") & (log.reason == "size_filter")].copy()
sz["heavy"] = sz.smiles.apply(lambda s: Chem.MolFromSmiles(s).GetNumHeavyAtoms())
print("size_filter: <5 heavy atoms:", int((sz.heavy < 5).sum()),
      "| >100 heavy atoms:", int((sz.heavy > 100).sum()))