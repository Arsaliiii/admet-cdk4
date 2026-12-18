import numpy as np
from joblib import Parallel, delayed
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, rdFingerprintGenerator

RDLogger.DisableLog("rdApp.*")

_names = [n for n, _ in Descriptors.descList]


def _fp(smi):
    gen = rdFingerprintGenerator.GetMorganGenerator(
        radius=2, fpSize=2048, includeChirality=True
    )
    return gen.GetFingerprintAsNumPy(Chem.MolFromSmiles(smi))

def _desc(smi):
    RDLogger.DisableLog("rdApp.*")
    m = Chem.MolFromSmiles(smi)
    return [f(m) for _, f in Descriptors.descList]


def morgan(smiles):
    out = Parallel(n_jobs=-1, batch_size=256)(delayed(_fp)(s) for s in smiles)
    return np.array(out, dtype=np.uint8)


def rdkit_desc(smiles):
    out = Parallel(n_jobs=-1, batch_size=64)(delayed(_desc)(s) for s in smiles)
    X = np.array(out, dtype=np.float64)
    X[~np.isfinite(X)] = np.nan
    return X, _names