"""Inspect descriptor contributions without downloading or fitting a model."""

import json

import numpy as np
import pandas as pd
import streamlit as st
from rdkit import Chem
from rdkit.Chem import Draw

from src.data import NAMES, ROOT, describe
from ui.style import cards, header


@st.cache_data
def report():
    return json.loads((ROOT / "metrics.json").read_text())


@st.cache_resource
def model():
    return {
        k: np.asarray(v)
        for k, v in json.loads((ROOT / "ridge.json").read_text()).items()
    }


def predict(smiles):
    canonical, group, x = describe(smiles)
    m = model()
    contributions = (np.asarray(x) - m["mean"]) / m["scale"] * m["coef"]
    return (
        canonical,
        group,
        x,
        contributions,
        float(m["intercept"] + sum(contributions)),
    )


def main():
    header(
        "Aqueous solubility",
        "MOLECULAR MODELLING",
        "See how a molecular structure affects an estimated log solubility and compare models across unseen scaffolds.",
    )
    samples = {
        "Ethanol": "CCO",
        "Caffeine": "Cn1c(=O)c2c(ncn2C)n(C)c1=O",
        "Aspirin": "CC(=O)Oc1ccccc1C(=O)O",
        "Custom SMILES": "",
    }
    choice = st.sidebar.selectbox("Molecule", list(samples))
    smiles = samples[choice] or st.sidebar.text_input("SMILES", max_chars=180)
    st.sidebar.caption(
        "Use one public, neutral organic molecule. Avoid confidential structures."
    )
    data = report()
    a, b, c = st.tabs(["Structure & estimate", "Scaffold benchmark", "Model card"])
    with a:
        try:
            if "." in smiles or not smiles:
                raise ValueError()
            canonical, group, x, phi, score = predict(smiles)
        except (ValueError, RuntimeError):
            st.info("Enter a valid single-molecule SMILES or choose a sample.")
        else:
            cards(
                [
                    ("Ridge estimate · log₁₀ mol/L", f"{score:.2f}"),
                    ("Molar mass · g/mol", f"{x[0]:.2f}"),
                    ("Calculated log P", f"{x[1]:.2f}"),
                ]
            )
            if np.any(x < model()["lo"]) or np.any(x > model()["hi"]):
                st.warning(
                    "A descriptor lies outside the training range. Extrapolation is unreliable."
                )
            l, r = st.columns([1, 1.4])
            l.image(
                Draw.MolToImage(Chem.MolFromSmiles(canonical), size=(480, 330)),
                width="stretch",
            )
            l.code(canonical)
            l.caption("Murcko group · " + group)
            r.markdown("**Signed contributions to the estimate**")
            r.bar_chart(
                pd.DataFrame({"Contribution": phi}, index=NAMES),
                horizontal=True,
                height=320,
                color="#087A73",
            )
            r.caption(
                f"Add each contribution to the fitted intercept of {float(model()['intercept']):.2f}. Coefficients depend on correlations between descriptors."
            )
            st.caption(
                "The interactive model is a full-data ridge refit. Examples may be training compounds. Estimates are illustrative."
            )
    with b:
        st.subheader("Held-out structures")
        st.dataframe(
            pd.DataFrame(
                [
                    dict(
                        Model=k,
                        RMSE=v["rmse"],
                        MAE=v["mae"],
                        R2=v["r2"],
                        Interval=" – ".join(f"{x:.3f}" for x in v["ci"]),
                    )
                    for k, v in data["scores"].items()
                ]
            ),
            hide_index=True,
            width="stretch",
        )
        st.markdown("**Random forest · change in held-out RMSE after permutation**")
        st.bar_chart(
            pd.Series(data["permutation"], name="Change"),
            horizontal=True,
            color="#087A73",
        )
        st.caption(
            "Averaged across five folds. Unselected descriptors have zero effect in that fold."
        )
    with c:
        st.write(
            f"{data['rows']} ESOL records collapsed to {data['structures']} canonical structures. Five grouped folds kept all {data['scaffolds']} scaffold groups intact. The {data['acyclic']} acyclic structures share one group."
        )
        st.write(
            "Feature selection and scaling are fitted inside training folds. The 95% intervals resample scaffolds with fixed out-of-fold predictions. They describe the benchmark, not individual compounds."
        )
        st.warning(
            "No explicit control for pH, temperature, salt form or crystal form. These estimates cannot substitute for laboratory measurements."
        )
        st.download_button(
            "Download benchmark JSON", json.dumps(data, indent=2), "metrics.json"
        )


if __name__ == "__main__":
    main()
