"""Compute the complete scaffold benchmark."""

import argparse
import json
import time

from src.data import ROOT, data
from src.evaluation import evaluate

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--csv")
    parser.add_argument("--out", type=str, default=str(ROOT / "metrics.json"))
    args = parser.parse_args()
    start = time.perf_counter()
    x, y, g, n = data(args.csv)
    result = evaluate(x, y, g)
    result.update(rows=n, seconds=time.perf_counter() - start)
    with open(args.out, "w") as f:
        json.dump(result, f, indent=2, allow_nan=False)
    print(result["scores"])
    from pathlib import Path

    from src.models import models

    scale, reg = models()["Ridge full"].fit(x, y)
    d = dict(
        mean=scale.mean_.tolist(),
        scale=scale.scale_.tolist(),
        coef=reg.coef_.tolist(),
        intercept=reg.intercept_,
        lo=x.min(0).tolist(),
        hi=x.max(0).tolist(),
    )
    Path(args.out).with_name("ridge.json").write_text(json.dumps(d, indent=2))
