import numpy as np
import pytest

from src.data import describe
from src.evaluation import interval, splits
from src.models import models


def test_grouping():
    assert describe("CCO")[0] == describe("OCC")[0]
    assert describe("Cc1ccccc1")[1] == describe("Oc1ccccc1")[1]
    assert describe("CCO")[1] == "acyclic"
    with pytest.raises(ValueError):
        describe("")


def test_folds():
    x = np.random.default_rng(0).normal(size=(60, 12))
    y = x[:, 0]
    g = np.arange(60) % 10
    for a, b in splits(x, y, g):
        assert set(g[a]).isdisjoint(g[b])
        for m in models().values():
            assert np.isfinite(m.fit(x[a], y[a]).predict(x[b])).all()
    assert interval(np.ones(60), g) == [1.0, 1.0]


def test_estimates():
    from app import model, predict

    assert predict("CCO")[-1] == predict("OCC")[-1]
    _, _, _, v, score = predict("CCO")
    assert np.isclose(v.sum() + model()["intercept"], score)
