import numpy as np
import pandas as pd
from rdkit.Chem import Descriptors

from admet.standardize import standardize_smiles, element_status, run_standardize
from admet.split import scaffold_split, scaffold_of
from admet.features import morgan, rdkit_desc
from admet.domain import max_tanimoto


# ---------- standardize ----------
def test_salt_stripped_and_neutralized():
    assert standardize_smiles("CC(=O)[O-].[Na+]") == "CC(=O)O"


def test_element_status():
    assert element_status("CCO") == "ok"
    assert element_status("[Cu+2]") == "non_organic"
    assert element_status("not_a_smiles") == "standardize_failed"


def test_classification_conflicting_duplicates_dropped():
    df = pd.DataFrame({"smiles": ["CCO", "OCC", "CCN"], "y": [0, 1, 1],
                       "task": "classification"})
    clean, log, merged = run_standardize(df, "t")
    assert list(clean["smiles"]) == ["CCN"]
    assert "conflicting_duplicate" in set(log["reason"])


def test_regression_duplicates_merged_or_dropped():
    agree = pd.DataFrame({"smiles": ["CCCCCO", "OCCCCC"], "y": [-1.0, -1.2],
                          "task": "regression"})
    clean, _, merged = run_standardize(agree, "t")
    assert len(clean) == 1 and merged == 1
    assert abs(clean["y"].iloc[0] - (-1.1)) < 1e-9

    disagree = pd.DataFrame({"smiles": ["CCCCCO", "OCCCCC"], "y": [-1.0, -3.0],
                             "task": "regression"})
    clean, log, _ = run_standardize(disagree, "t")
    assert len(clean) == 0 and "conflicting_duplicate" in set(log["reason"])


def test_regression_size_filter():
    df = pd.DataFrame({"smiles": ["CCO"], "y": [0.0], "task": "regression"})
    clean, log, _ = run_standardize(df, "t")
    assert len(clean) == 0 and "size_filter" in set(log["reason"])


# ---------- split ----------
RINGS = ["c1ccccc1", "c1ccncc1", "C1CCCCC1", "c1ccc2ccccc2c1", "c1ccoc1", "c1ccsc1",
         "C1CCNCC1", "C1CCOC1", "c1cnc2ccccc2c1", "c1ccc2[nH]ccc2c1", "C1CCCC1", "c1cncnc1"]
SMILES = [r + s for r in RINGS for s in ("C", "CC", "CCC")]


def test_scaffold_split_disjoint_and_complete():
    tr, te = scaffold_split(SMILES, test_frac=0.25, seed=0)
    assert set(tr).isdisjoint(te)
    assert len(tr) + len(te) == len(SMILES)
    assert len(te) > 0
    sc_tr = {scaffold_of(SMILES[i]) for i in tr}
    sc_te = {scaffold_of(SMILES[i]) for i in te}
    assert sc_tr.isdisjoint(sc_te)


def test_scaffold_split_seed_behaviour():
    a1 = scaffold_split(SMILES, 0.25, seed=0)[1]
    a2 = scaffold_split(SMILES, 0.25, seed=0)[1]
    assert np.array_equal(a1, a2)
    tests = {tuple(scaffold_split(SMILES, 0.25, seed=s)[1]) for s in range(5)}
    assert len(tests) > 1


# ---------- features ----------
def test_feature_shapes_and_determinism():
    smi = ["CCO", "c1ccccc1", "CCO"]
    fp = morgan(smi)
    assert fp.shape == (3, 2048) and fp.dtype == np.uint8
    assert np.array_equal(fp[0], fp[2])
    X, names = rdkit_desc(smi)
    assert X.shape == (3, len(Descriptors.descList)) and len(names) == X.shape[1]


# ---------- domain ----------
def test_max_tanimoto_values():
    ref = np.array([[1, 1, 0, 0], [0, 0, 1, 1]], dtype=np.uint8)
    assert max_tanimoto(np.array([[1, 1, 0, 0]], dtype=np.uint8), ref)[0] == 1.0
    assert max_tanimoto(np.array([[1, 0, 0, 0]], dtype=np.uint8),
                        np.array([[0, 1, 0, 0]], dtype=np.uint8))[0] == 0.0
    assert abs(max_tanimoto(np.array([[1, 1, 0, 0]], dtype=np.uint8),
                            np.array([[1, 0, 0, 0]], dtype=np.uint8))[0] - 0.5) < 1e-6