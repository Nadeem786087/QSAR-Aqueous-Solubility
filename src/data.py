"""ESOL input, structure grouping and a deliberately small descriptor panel."""

import hashlib
import io
import json
from pathlib import Path
from urllib.request import urlopen

import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors
from rdkit.Chem.Scaffolds.MurckoScaffold import MurckoScaffoldSmiles

ROOT = Path(__file__).resolve().parents[1]
CFG = json.loads((ROOT / "configs/run.json").read_text())
NAMES = "MolWt MolLogP TPSA NumHDonors NumHAcceptors NumRotatableBonds RingCount FractionCSP3 NumAromaticRings HeavyAtomCount LabuteASA BertzCT".split()


def describe(smiles):
    mol = Chem.MolFromSmiles(smiles.strip())
    if mol is None or not mol.GetNumAtoms():
        raise ValueError("Invalid or empty SMILES")
    key = Chem.MolToSmiles(mol)
    group = MurckoScaffoldSmiles(mol=mol, includeChirality=False) or "acyclic"
    return key, group, [getattr(Descriptors, n)(mol) for n in NAMES]


def data(path=None):
    b = Path(path).read_bytes() if path else urlopen(CFG["source"], timeout=60).read()
    if hashlib.sha256(b).hexdigest() != CFG["sha256"]:
        raise ValueError("Unexpected ESOL content")
    df = pd.read_csv(io.BytesIO(b))
    # Equal structure weights. Average repeated measurements before assigning whole groups.
    records = {}
    for s, y in zip(df.smiles, df["measured log solubility in mols per litre"]):
        key, group, x = describe(s)
        records.setdefault(key, (group, x, []))[2].append(y)
    groups, features, targets = zip(*records.values())
    x = np.asarray(features)
    y = np.array([np.mean(v) for v in targets])
    if not np.isfinite(x).all() or not np.isfinite(y).all():
        raise ValueError("Nonfinite value")
    return x, y, np.array(groups), len(df)
