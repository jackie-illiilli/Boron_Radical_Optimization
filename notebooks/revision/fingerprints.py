"""Table S12 reagent features from the fixed catalog and shared RDKit conformers."""

import inspect
import json
from pathlib import Path
import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem
import skfp
import skfp.fingerprints as sf
import revision_models as rm
from . import DATA, GROUPS
from .structures import structures
from skfp.fingerprints import (
    ECFPFingerprint,
    AvalonFingerprint,
    PubChemFingerprint,
    MAPFingerprint,
    ERGFingerprint,
    PharmacophoreFingerprint,
    SECFPFingerprint,
)


def standard():
    # Binary, connectivity-based ECFP4. The 8-bit MaxMin encoding is separate.
    ecfp = ECFPFingerprint(
        radius=2,
        fp_size=2048,
        use_pharmacophoric_invariants=False,
        include_chirality=False,
        use_bond_types=True,
        include_ring_membership=True,
        count=False,
        count_simulation=False,
        sparse=False,
        n_jobs=1,
    )
    return {
        "Morgan3_OneHot_site_solvent": ecfp,
        "Avalon": AvalonFingerprint(fp_size=2048, n_jobs=1),
        "PubChem": PubChemFingerprint(n_jobs=1),
        "MAP4_bit": MAPFingerprint(fp_size=2048, radius=2, variant="bit", random_state=0, n_jobs=1),
        "ErG_fuzzy": ERGFingerprint(
            variant="fuzzy", fuzz_increment=0.3, min_path=1, max_path=15, n_jobs=1
        ),
        "Pharmacophore2D": PharmacophoreFingerprint(
            variant="folded", fp_size=2048, min_points=2, max_points=3, use_3D=False, n_jobs=1
        ),
        "SECFP_R3": SECFPFingerprint(fp_size=2048, radius=3, n_jobs=1),
    }


def extended():
    result = {}
    for name in GROUPS["extended"]:
        if name.endswith("_3D"):
            continue
        cls = getattr(sf, name + "Fingerprint")
        sig = inspect.signature(cls)
        kwargs = {"n_jobs": 1}
        if "fp_size" in sig.parameters:
            kwargs["fp_size"] = 2048
        if "random_state" in sig.parameters:
            kwargs["random_state"] = 0
        result[name] = cls(**kwargs)
    result.update(
        {
            "Autocorr_3D": sf.AutocorrFingerprint(use_3D=True, n_jobs=1),
            "AtomPair_3D": sf.AtomPairFingerprint(use_3D=True, fp_size=2048, n_jobs=1),
            "Pharmacophore_3D": sf.PharmacophoreFingerprint(
                use_3D=True, variant="folded", fp_size=2048, n_jobs=1
            ),
            "Mordred_3D": sf.MordredFingerprint(use_3D=True, n_jobs=1),
        }
    )
    return result


def conformers(identities, mols, out):
    selected, log = [], []
    folder = out / "conformers"
    folder.mkdir(exist_ok=True)
    writer = Chem.SDWriter(str(folder / "selected_conformers.sdf"))
    try:
        for idx, original in zip(identities.reagent_id, mols):
            mol = Chem.AddHs(Chem.Mol(original))
            seed = 20261125 + int(idx)
            params = AllChem.ETKDGv3()
            params.randomSeed = seed
            params.numThreads = 1
            params.pruneRmsThresh = 0.25
            params.enforceChirality = True
            ids = list(AllChem.EmbedMultipleConfs(mol, numConfs=10, params=params))
            random_retry = False
            if not ids:
                params.useRandomCoords = True
                ids = list(AllChem.EmbedMultipleConfs(mol, numConfs=10, params=params))
                random_retry = True
            if not ids:
                raise ValueError(
                    f"ETKDG failed for reagent {idx}; no 3D results can use substituted coordinates"
                )
            # Force-field optimization cannot be assumed to support charged boron.
            mmff = AllChem.MMFFHasAllMoleculeParams(mol)
            uff = AllChem.UFFHasAllMoleculeParams(mol)
            method = "ETKDG_only"
            values = None
            optimization_error = None
            try:
                if mmff:
                    method = "MMFF94"
                    values = AllChem.MMFFOptimizeMoleculeConfs(mol, numThreads=1, maxIters=1000)
                elif uff:
                    method = "UFF"
                    values = AllChem.UFFOptimizeMoleculeConfs(mol, numThreads=1, maxIters=1000)
            except Exception as error:
                optimization_error = repr(error)
                method = "ETKDG_only_optimization_failed"
            candidates = []
            if values is not None:
                candidates = [
                    (float(energy), cid, status)
                    for cid, (status, energy) in zip(ids, values)
                    if status == 0 and np.isfinite(energy)
                ]
            if candidates:
                energy, cid, status = min(candidates)
                rule = "minimum_energy_among_converged"
            else:
                # Regenerate the original embedding if optimization was attempted but failed.
                if method != "ETKDG_only":
                    mol = Chem.AddHs(Chem.Mol(original))
                    ids = list(AllChem.EmbedMultipleConfs(mol, numConfs=10, params=params))
                    if not ids:
                        raise ValueError(f"Could not recover ETKDG coordinates for {idx}")
                cid = ids[0]
                energy, status = None, None
                rule = "first_ETKDG_conformer_no_converged_force_field"
            chosen = Chem.Mol(mol)
            conf = Chem.Conformer(mol.GetConformer(cid))
            chosen.RemoveAllConformers()
            chosen.AddConformer(conf, assignId=True)
            chosen.SetIntProp("conf_id", 0)
            chosen.SetProp("_Name", str(idx))
            chosen.SetIntProp("reagent_id", int(idx))
            assert chosen.GetConformer().Is3D()
            assert np.isfinite(chosen.GetConformer().GetPositions()).all()
            writer.write(chosen)
            # Binary RDKit molecules preserve precision and explicit Hs for all 3D methods.
            (folder / f"{idx}.molbin").write_bytes(
                chosen.ToBinary(Chem.PropertyPickleOptions.AllProps)
            )
            selected.append(chosen)
            log.append(
                dict(
                    reagent_id=int(idx),
                    seed=seed,
                    n_embedded=len(ids),
                    random_coords_retry=random_retry,
                    mmff_supported=mmff,
                    uff_supported=uff,
                    optimization=method,
                    selection=rule,
                    selected_source_conf_id=int(cid),
                    energy=energy,
                    converged=status == 0,
                    optimization_error=optimization_error,
                    explicit_hydrogens=True,
                )
            )
            pd.DataFrame(log).to_csv(folder / "conformer_audit.csv", index=False)
            print("Conformer", idx, method, rule, flush=True)
    finally:
        writer.close()
    return selected


def prepare(data, root, out, group):
    generators = {"skfp": standard, "extended": extended}[group]()
    if tuple(generators) != GROUPS[group]:
        raise ValueError("Fingerprint names do not match Table S12")
    out.mkdir(exist_ok=True, parents=True)
    identities, mols = structures(data, root, conformer_order=True)
    identities.to_csv(out / "reagent_structures.csv", index=False)
    mols3d = conformers(identities, mols, out) if group == "extended" else None
    ids = identities.reagent_id.to_list()
    arrays, metadata = {}, {}
    status = []
    for name, transformer in generators.items():
        is3d = transformer.requires_conformers
        metadata[name] = dict(
            class_name=type(transformer).__name__,
            requires_conformers=is3d,
            params=transformer.get_params(deep=False),
        )
        print("Generating", name, "3D=", is3d, flush=True)
        try:
            # Defensive copies isolate methods that annotate/modify Mol properties.
            inputs = [Chem.Mol(m) for m in (mols3d if is3d else mols)]
            if name == "GETAWAY":
                # RDKit regeneration varied across runs. Use the exact refit vectors.
                path = DATA / "reference_inputs/GETAWAY_fingerprints.npz"
                if rm.sha256(path) != "69486dba4c77b499ec5509a53bdb6a94a3563bf3868727e75dd624119587ba63":
                    raise ValueError("GETAWAY reference vectors changed")
                with np.load(path) as frozen:
                    values = np.stack([frozen[str(i)] for i in ids])
                metadata[name]["source"] = path.name
            else:
                values = np.asarray(transformer.transform(inputs), dtype=float)
            if values.ndim != 2 or values.shape[0] != len(ids):
                raise ValueError(f"Unexpected shape {values.shape}")
            inf_count = int(np.isinf(values).sum())
            overflow_count = int((np.abs(values) > np.finfo(np.float32).max).sum())
            values[~np.isfinite(values) | (np.abs(values) > np.finfo(np.float32).max)] = np.nan
            if np.any(np.all(np.isnan(values), axis=1)):
                bad = [i for i, v in zip(ids, values) if np.isnan(v).all()]
                raise ValueError(f"Entire fingerprint undefined for reagents {bad}")
            arrays[name] = values
            status.append(
                dict(
                    model=name,
                    status="ready",
                    requires_conformers=is3d,
                    width=values.shape[1],
                    nan_cells=int(np.isnan(values).sum()),
                    inf_cells=inf_count,
                    overflow_cells=overflow_count,
                    error="",
                )
            )
        except Exception as error:
            status.append(
                dict(
                    model=name,
                    status="failed_generation",
                    requires_conformers=is3d,
                    error=repr(error),
                )
            )
            pd.DataFrame(status).to_csv(out / "generation_status.csv", index=False)
            raise
        pd.DataFrame(status).to_csv(out / "generation_status.csv", index=False)
    caches, audit = {}, []
    for name, values in arrays.items():
        cache = dict(zip(ids, values))
        caches[name] = cache
        np.savez_compressed(
            out / f"{name}_fingerprints.npz", **{str(k): v for k, v in cache.items()}
        )
        for kind, group in identities.groupby("component"):
            v = np.stack([cache[i] for i in group.reagent_id])
            audit.append(
                dict(
                    model=name,
                    component=kind,
                    width=v.shape[1],
                    n_reagents=len(v),
                    nan_cells=int(np.isnan(v).sum()),
                    all_nan_columns=int(np.isnan(v).all(axis=0).sum()),
                    zero_vectors=int((np.abs(v).sum(axis=1) == 0).sum()),
                )
            )
    pd.DataFrame(audit).to_csv(out / "fingerprint_audit.csv", index=False)
    (out / "fingerprint_parameters.json").write_text(
        json.dumps(metadata, indent=2), encoding="utf-8"
    )
    package_root = Path(skfp.__file__).parent
    (out / "skfp_source_hashes.json").write_text(
        json.dumps(
            {
                p.relative_to(package_root).as_posix(): rm.sha256(p)
                for p in sorted(package_root.rglob("*.py"))
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    return caches
