"""Held-out change in RMSE when one input is permuted at a time."""

from sklearn.inspection import permutation_importance

from .data import CFG


def importance(model, x, y):
    return permutation_importance(
        model,
        x,
        y,
        n_repeats=5,
        random_state=CFG["seed"],
        scoring="neg_root_mean_squared_error",
    ).importances_mean
