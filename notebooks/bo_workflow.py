"""Stage-specific single-batch Bayesian optimization workflow."""
from pathlib import Path
import json
import pickle
from datetime import datetime
import numpy as np
import pandas as pd
from catboost import CatBoostRegressor, CatBoostClassifier

KEYS = ['B_Index', 'S_Index', 'ini_Index', 'sol_Index', 'eqs', 'Cl_Index', 'Cl_Atomid']


def training_source(root, name):
    """Resolve files for provenance. SI selectors all use the same verified extract."""
    if str(name).startswith("si:"):
        from revision.si_data import INPUT
        return INPUT
    return root / name


def read_attempts(root, name):
    """Keep scheduled conditions for exclusion, including those without a yield."""
    if str(name).startswith("si:"):
        from revision.si_data import FIELDS, prefix
        frame = prefix(int(name.split(":", 1)[1]))
        return frame[FIELDS + ["yield"]].copy()
    path = training_source(root, name)
    return pd.read_excel(path) if path.suffix == ".xlsx" else pd.read_csv(path)


def read_training(root, paths):
    frames = []
    for name in paths:
        raw_frame = read_attempts(root, name)
        required_cols = ['B_Index', 'S_Index', 'ini_Index', 'sol_Index', 'eqs', 'yield']
        if 'Cl_Index' in raw_frame.columns:
            required_cols += ['Cl_Index', 'Cl_Atomid']
        frame = raw_frame.dropna(subset=required_cols).copy()
        if 'Cl_Index' not in frame:
            frame['Cl_Index'], frame['Cl_Atomid'] = 5000, 15
        frame['source_file'] = name
        frames.append(frame)
    if not frames:
        raise ValueError('Configure at least one measured training file.')
    result = pd.concat(frames, ignore_index=True)
    if result.duplicated(KEYS).any():
        raise ValueError('Overlapping training conditions: use one cumulative snapshot, or disjoint source/target batches.')
    include_site = not (result.Cl_Index.eq(5000) & result.Cl_Atomid.eq(15)).all()
    return result, include_site


def load_caches(root, config):
    def read(name):
        with (root / name).open('rb') as handle:
            return pickle.load(handle)
    reagent = read(config['reagent_descriptors'])
    sites = read(config['site_descriptors'])
    if config.get('additional_reagent_descriptors'):
        extra = read(config['additional_reagent_descriptors'])
        if set(extra) & set(reagent):
            raise ValueError('Additional descriptors must use new reagent IDs; do not silently overwrite existing vectors.')
        reagent.update(extra)
    return reagent, sites


def candidates(root, config):
    if config.get('candidate_csv'):
        table = pd.read_csv(root / config['candidate_csv'])
    else:
        reagents = pd.read_csv(root / 'Data/Processed_Reactants.csv')
        blocks = [reagents[reagents.Type == kind].reset_index(drop=True)
                  for kind in ['B', 'S', 'ini', 'sol']]
        eqs = np.array([1.5, 2., 2.5, 3.])
        # Retain the legacy enumeration order, but use stable chemical IDs downstream.
        indices = np.array(np.meshgrid(*[np.arange(len(b)) for b in blocks],
                                      np.arange(len(eqs)))).T.reshape(-1, 5)
        table = pd.DataFrame({key: block['Index'].to_numpy()[indices[:, i]]
                              for i, (key, block) in enumerate(zip(KEYS[:4], blocks))})
        table['eqs'] = eqs[indices[:, 4]]
        for i, block in enumerate(blocks):
            table[['B_Smiles', 'S_Smiles', 'ini_Smiles', 'sol_Smiles'][i]] = block.Smiles.to_numpy()[indices[:, i]]
    table['Cl_Index'], table['Cl_Atomid'] = config['substrate'], config['site']
    table = table.drop_duplicates(KEYS).reset_index(drop=True)
    table.insert(0, 'candidate_id', np.arange(len(table)))
    if config['stage'] == 'transfer' and not config.get('target_borane_ids'):
        raise ValueError('Set target_borane_ids to the borane IDs for the transfer experiment.')
    return table


def features(frame, reagent, sites, include_site=True):
    vectors = []
    for row in frame.itertuples():
        vector = []
        if include_site:
            cl, atom = int(row.Cl_Index), int(row.Cl_Atomid)
            key = f'Cl_{cl:05d}_Claid_{atom:05d}' if cl in [5001, 5002, 5003, 5004] else f'Cl_{cl:05d}'
            vector.extend(sites[key])
        for key in ['B_Index', 'ini_Index', 'sol_Index', 'S_Index']:
            vector.extend(reagent[int(getattr(row, key))])
        vector.append(row.eqs)
        vectors.append(vector)
    result = np.asarray(vectors, dtype=float)
    if not np.isfinite(result).all():
        raise ValueError('Descriptors contain missing/non-finite values.')
    return result


def admissibility(root, table, observed, reagent, sites, config):
    audit = table[['candidate_id'] + KEYS].copy()
    eligible = np.ones(len(table), dtype=bool)
    for key, values in [('B_Index', config['exclude_borane_ids']), ('sol_Index', config['exclude_solvent_ids'])]:
        flag = table[key].isin(values).to_numpy()
        audit['excluded_' + key] = flag
        eligible &= ~flag
    if config.get('target_borane_ids'):
        flag = ~table.B_Index.isin(config['target_borane_ids']).to_numpy()
        audit['outside_transfer_boranes'] = flag
        eligible &= ~flag
    already = pd.MultiIndex.from_frame(table[KEYS]).isin(pd.MultiIndex.from_frame(observed[KEYS]))
    audit['already_measured'] = already
    eligible &= ~already
    for gate in config['prior_stage_gates']:
        training, with_site = read_training(root, [gate['training_file']])
        candidate = table.copy()
        candidate['Cl_Index'], candidate['Cl_Atomid'] = gate['substrate'], gate['site']
        classifier = CatBoostClassifier(**config['model'], verbose=False, allow_writing_files=False)
        classifier.fit(features(training, reagent, sites, with_site),
                       (training['yield'].to_numpy() > config['activity_threshold']).astype(int))
        active = classifier.predict(features(candidate, reagent, sites, with_site)).ravel() == 1
        audit['active_' + gate['name']] = active
        eligible &= ~active
    audit['eligible'] = eligible
    return eligible, audit


def predict(training, table, reagent, sites, with_site, config):
    # The first ortho search scores S2 candidates using the S1-only endpoint.
    with_site = with_site or config.get('stage') == 'ortho'
    model = CatBoostRegressor(**config['model'], loss_function='RMSEWithUncertainty',
                              verbose=False, allow_writing_files=False)
    model.fit(features(training, reagent, sites, with_site), training['yield'].to_numpy())
    prediction = model.predict(features(table, reagent, sites, with_site),
                               prediction_type='RMSEWithUncertainty')
    result = table.copy()
    result['predicted_mean'] = prediction[:, 0]
    result['predicted_variance'] = prediction[:, 1]
    result['predicted_std'] = np.sqrt(np.maximum(prediction[:, 1], 0))
    if config['uncertainty_term'] not in ['std', 'legacy_variance']:
        raise ValueError('uncertainty_term must be std or legacy_variance')
    term = result.predicted_std if config['uncertainty_term'] == 'std' else result.predicted_variance
    result['acquisition'] = result.predicted_mean + config['beta'] * term
    return model, result


def select(predictions, eligible, batch_size):
    available = predictions.loc[eligible]
    if len(available) < batch_size:
        raise ValueError(f'Only {len(available)} eligible candidates for batch size {batch_size}.')
    return available.sort_values(['acquisition', 'candidate_id'], ascending=[False, True]).head(batch_size).copy()


def export(root, config, training, predictions, audit, selected, model):
    out = root / 'outputs' / 'bo' / config['stage'] / datetime.now().strftime('%Y%m%d_%H%M%S_%f')
    out.mkdir(parents=True, exist_ok=False)
    for name, frame in [('training_used', training), ('candidate_predictions', predictions),
                         ('eligibility_audit', audit), ('recommended_batch', selected)]:
        frame.to_csv(out / f'{name}.csv', index=False)
    execution = selected[['candidate_id'] + KEYS].copy()
    execution['yield'] = np.nan
    execution.to_csv(out / 'experimental_results_template.csv', index=False)
    model.save_model(str(out / 'model.cbm'))
    (out / 'config.json').write_text(json.dumps(config, indent=2, ensure_ascii=False), encoding='utf-8')
    return out
