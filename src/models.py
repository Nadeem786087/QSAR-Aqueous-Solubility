from sklearn.dummy import DummyRegressor
from sklearn.ensemble import RandomForestRegressor
from sklearn.feature_selection import SelectKBest, f_regression
from sklearn.linear_model import Ridge
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVR

from .data import CFG


def models():
    def selected(estimator):
        return make_pipeline(
            SelectKBest(f_regression, k=CFG["selected"]), StandardScaler(), estimator
        )

    return {
        "Mean": DummyRegressor(),
        "Ridge full": make_pipeline(StandardScaler(), Ridge()),
        "Ridge selected": selected(Ridge()),
        "RBF SVR": selected(SVR(C=10)),
        "Random forest": selected(
            RandomForestRegressor(
                n_estimators=CFG["trees"], random_state=CFG["seed"], min_samples_leaf=2
            )
        ),
    }
