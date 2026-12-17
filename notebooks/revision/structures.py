"""Resolve the three reagent identities shared by graph and fingerprint models."""

import pandas as pd
from rdkit import Chem


def structures(data, root):
    sources = [
        (name, pd.read_csv(root / "Data" / name))
        for name in ["Processed_Reactants.csv", "Processed_Reactants_backup.csv"]
    ]
    rows, mols = [], []
    for col, kind in [("B_Index", "B"), ("ini_Index", "ini"), ("S_Index", "S")]:
        for idx in sorted(data.records[col].unique()):
            for filename, source in sources:
                match = source[(source.Index == idx) & (source.Type == kind)]
                if len(match):
                    break
            if len(match) != 1:
                raise ValueError(f"Missing/ambiguous structure {idx}")
            smiles = match.Smiles.iloc[0]
            mol = Chem.MolFromSmiles(smiles)
            if mol is None:
                raise ValueError(f"Invalid structure {idx}")
            rows.append(
                dict(reagent_id=int(idx), component=kind, smiles=smiles, source_file=filename)
            )
            mols.append(mol)
    return pd.DataFrame(rows), mols
