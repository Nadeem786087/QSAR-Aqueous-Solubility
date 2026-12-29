import numpy as np
from sklearn.metrics import mean_absolute_error, r2_score, root_mean_squared_error
from sklearn.model_selection import GroupKFold

from .data import CFG, NAMES
from .explainability import importance
from .models import models


def splits(x, y, g):
    for tr, te in GroupKFold(CFG["folds"]).split(x, y, g):
        if set(g[tr]) & set(g[te]):
            raise ValueError("Scaffold overlap")
        yield tr, te


def interval(errors, g):
    _, idx = np.unique(g, return_inverse=True)
    counts = np.bincount(idx)
    sse = np.bincount(idx, weights=errors**2)
    draws = np.random.default_rng(CFG["seed"]).integers(
        len(counts), size=(CFG["bootstrap"], len(counts))
    )
    rmses = np.sqrt(sse[draws].sum(1) / counts[draws].sum(1))
    return np.quantile(rmses, [0.025, 0.975]).tolist()


def evaluate(x, y, g):
    result = {
        "structures": len(y),
        "scaffolds": len(set(g)),
        "acyclic": int(sum(g == "acyclic")),
        "folds": [],
        "scores": {},
    }
    pred = {name: np.full(len(y), np.nan) for name in models()}
    imp = []
    for tr, te in splits(x, y, g):
        fold = {"test": len(te), "rmse": {}}
        for name, m in models().items():
            m.fit(x[tr], y[tr])
            pred[name][te] = m.predict(x[te])
            fold["rmse"][name] = root_mean_squared_error(y[te], pred[name][te])
            if name == "Random forest":
                imp.append(importance(m, x[te], y[te]))
                fold["selected"] = np.array(NAMES)[m[0].get_support()].tolist()
        result["folds"].append(fold)
    for name, p in pred.items():
        result["scores"][name] = dict(
            rmse=root_mean_squared_error(y, p),
            ci=interval(p - y, g),
            mae=mean_absolute_error(y, p),
            r2=r2_score(y, p),
        )
    result["permutation"] = dict(zip(NAMES, np.mean(imp, axis=0).tolist()))
    return result
