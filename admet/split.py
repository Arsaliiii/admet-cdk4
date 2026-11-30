import numpy as np
from collections import defaultdict
from rdkit import Chem
from rdkit.Chem.Scaffolds import MurckoScaffold


def scaffold_of(smi):
    m = Chem.MolFromSmiles(smi)
    return MurckoScaffold.MurckoScaffoldSmiles(mol=m, includeChirality=False)


def scaffold_split(smiles, test_frac=0.2, seed=0):
    """Randomized scaffold split. Returns (train_idx, test_idx)."""
    smiles = list(smiles)
    groups = defaultdict(list)
    for i, s in enumerate(smiles):
        groups[scaffold_of(s)].append(i)

    rng = np.random.RandomState(seed)
    n_test = int(round(test_frac * len(smiles)))
    small = [g for g in groups.values() if len(g) <= n_test / 2]
    rng.shuffle(small)

    test = []
    for g in small:
        if len(test) + len(g) <= n_test:
            test.extend(g)
    train = sorted(set(range(len(smiles))) - set(test))
    return np.array(train), np.array(sorted(test))