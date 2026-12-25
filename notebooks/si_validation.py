"""Independent classification and exploratory feature analysis for SI validation."""

import numpy as np
import pandas as pd
from catboost import CatBoostClassifier, CatBoostRegressor
from sklearn.metrics import accuracy_score, confusion_matrix, f1_score


def classification(data, splits, config, out):
    """Predict activity once per sample, separately from thresholded yield regression."""
    x = data.features.to_numpy()
    target = (data.y > config["threshold_percent"]).astype(int)
    assigned = np.full(len(target), -1)
    predicted = np.empty_like(target)
    for split in splits:
        if np.any(assigned[split.test] >= 0):
            raise ValueError("Expected one held-out prediction per record")
        model = CatBoostClassifier(
            **config["catboost"], verbose=False, allow_writing_files=False, thread_count=1
        )
        model.fit(x[split.train], target[split.train])
        predicted[split.test] = model.predict(x[split.test]).ravel().astype(int)
        assigned[split.test] = split.fold
    if (assigned < 0).any():
        raise ValueError("Incomplete classification predictions")
    cm = confusion_matrix(target, predicted, labels=[0, 1])
    metrics = pd.DataFrame([dict(
        n_records=len(target), threshold_pct=config["threshold_percent"],
        accuracy=accuracy_score(target, predicted), f1=f1_score(target, predicted, zero_division=0),
        **dict(zip(["tn", "fp", "fn", "tp"], cm.ravel())),
    )])
    predictions = data.records[["record_id", "stage"]].copy()
    predictions["fold"] = assigned
    predictions["observed"] = target
    predictions["predicted"] = predicted
    confusion = pd.DataFrame(
        cm, index=["observed inactive", "observed active"],
        columns=["predicted inactive", "predicted active"],
    )
    predictions.to_csv(out / "classification_oof.csv", index=False)
    confusion.to_csv(out / "classification_confusion.csv")
    metrics.to_csv(out / "classification_summary.csv", index=False)
    return confusion, metrics


def importances(x, y, config):
    model = CatBoostRegressor(
        **config["catboost"], verbose=False, allow_writing_files=False, thread_count=1
    )
    model.fit(x, y)
    return pd.Series(model.feature_importances_, index=x.columns, name="importance")


def feature_analysis(data, config, out, threshold=0.9):
    """Apply the original pairwise filter on all SI records, for interpretation only."""
    x, y = data.features, data.y
    weights = importances(x, y, config)
    corr = x.corr().abs().to_numpy()
    remove = set()
    for i, j in zip(*np.nonzero(np.triu(corr > threshold, 1))):
        remove.add(j if weights.iloc[i] > weights.iloc[j] else i)
    selected = x.iloc[:, [i for i in range(x.shape[1]) if i not in remove]]
    ranked = importances(selected, y, config).sort_values(ascending=False)
    weights.rename_axis("feature").to_csv(out / "full_feature_importance.csv")
    ranked.rename_axis("feature").to_csv(out / "exploratory_feature_importance.csv")
    signed = selected.corr()
    signed.to_csv(out / "selected_feature_correlations.csv")
    # The display matrix uses absolute correlations with yield on its diagonal.
    matrix = signed.abs()
    for k in selected:
        matrix.loc[k, k] = abs(selected[k].corr(pd.Series(y, index=x.index)))
    matrix.rename_axis("Feature").to_csv(out / "Correlation_matrix.csv", float_format="%.9f")
    ranked.sort_values().rename_axis("Feature").rename("Importance").to_csv(out / "Feature_Importance.csv")
    return weights, ranked
