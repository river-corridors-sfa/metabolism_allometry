"""Gate 4. Use the B1.3b non-contracted build. Compare OG and A/B/C on Maavara’s original held-out rows."""
import importlib
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import sklearn
from sklearn.ensemble import RandomForestRegressor
from sklearn.model_selection import train_test_split
from sklearn.tree import _criterion

base = importlib.import_module("01a_refit_maavara_with_without_uparea")
assert sys.version_info[:3] == (3, 12, 2)
assert [np.__version__, pd.__version__, sklearn.__version__, base.scipy.__version__, base.joblib.__version__] == [
    "1.26.4", "2.2.1", "1.4.2", "1.13.0", "1.4.2"]
print(_criterion.__file__)
data = pd.read_csv("data/raw/dryad_data/appling_data_06202024.csv")
rows = np.arange(len(data))
# Preserve CSV order. All four models see the same unmodified test observations.
train, test = train_test_split(rows, test_size=0.30, random_state=24)
assert len(train) == 343250 and len(test) == 147108
area = data.uparea.to_numpy()[test]
bands = np.floor(np.log10(area)).astype(int)
sites = data.site_name.to_numpy()[test]
counts = [len(np.unique(sites[bands == k])) for k in range(1, 7)]


def predict(x, target, keep):
    # Draw the original 500 tree seeds in order, in batches to limit memory.
    # OOB scoring is unused and has no effect on fitting or test predictions.
    params = dict(base.RF_PARAMETERS, random_state=np.random.RandomState(24),
                  n_estimators=50, oob_score=False)
    prediction = np.zeros(len(test))
    for _ in range(10):
        forest = RandomForestRegressor(**params).fit(x.iloc[keep], target[keep])
        prediction += forest.predict(x.iloc[test]) / 10
        del forest
    return prediction


# Test-set squared Pearson correlations printed by the final Dryad notebook cells.
published = {"GPP": 0.8278302602939398, "ER": 0.7784947584832023}
records = []
for process, spec in base.PROCESS_SPECS.items():
    x, y = base.training_data(data, spec, "with_uparea")
    # Reverse both sign and endpoint order for respiration.
    if process == "GPP":
        lower, upper = data["GPP.lower"].values, data["GPP.upper"].values
    else:
        lower, upper = -data["ER.upper"].values, -data["ER.lower"].values
    assert np.all((lower <= y) & (y <= upper) & (y != 0))
    overlaps = (lower[train] <= 0) & (upper[train] >= 0)

    for model in ["OG", "A", "B", "C"]:
        features = x if model == "OG" else x.drop(columns="uparea")
        keep = train
        target = y.copy()
        if model == "B":
            keep = train[y[train] > 0]
        if model == "C":
            # Only negative training estimates whose bounds include zero become zero.
            keep = train[(y[train] > 0) | overlaps]
            target[keep] = np.maximum(y[keep], 0)

        predicted = predict(features, target, keep)
        scores = base.calculate_metrics(y[test], predicted)
        if model == "OG":
            np.testing.assert_allclose(scores["pearson_r_squared"], published[process],
                                       rtol=0, atol=1e-12)
        print(process, model, len(keep), scores)
        record = dict(process=process, model=model, predictors=features.shape[1],
                      n_train=len(keep), n_test=len(test), predictive_r2=scores["r2_score"],
                      pearson_r2=scores["pearson_r_squared"], rmse=scores["rmse"],
                      mae=scores["mae"], bias=scores["bias"])
        # Pooled daily bias, grouped by upstream area in km², lower edge inclusive.
        error = predicted - y[test]
        for k in range(1, 7):
            record[f"bias_1e{k}_to_1e{k+1}"] = error[bands == k].mean()
        records.append(record)

table = pd.DataFrame(records)
table.to_csv("figures/01ac_gate4_performance.csv", index=False, float_format="%.8f")

# Compare the two R² definitions on one scale and signed errors by area on another.
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

colors = ["#663C8B", "#214568", "#BA4E0D", "#008574"]
fig, axes = plt.subplots(2, 2, figsize=(13, 7), sharey="col",
                         gridspec_kw={"width_ratios": [1, 1.7]})
for row, process in enumerate(["GPP", "ER"]):
    skill, bias = axes[row]
    panel = table[table.process == process]
    for i, (_, result) in enumerate(panel.iterrows()):
        skill.plot(i, result.predictive_r2, "o", color=colors[i], ms=8)
        skill.plot(i, result.pearson_r2, "_", color="black", ms=17, mew=1.6)
        errors = result.filter(like="bias_1e").to_numpy(dtype=float)
        bias.scatter(np.arange(6) + (i-1.5)*.18, errors, color=colors[i],
                     marker=["o", "s", "^", "D"][i], s=46, label=result.model, zorder=3)
    skill.set_xticks(range(4), panel.model)
    skill.set_xlim(-.5, 3.5)
    skill.set_ylabel(process + "   •   R²")
    bias.axhline(0, lw=1, color="#667785")
    bias.set_xlim(-.5, 5.5)
    bias.axvspan(3.5, 5.5, color="#F5EFE7", zorder=-2)
    bias.set_xticks(range(6), [f"$10^{k}$\n({n})" for k, n in enumerate(counts, 1)])
    bias.set_ylabel(process + "   •   Mean bias")

for ax in axes.flat:
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#DFE6ED")
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0, pad=6)
axes[0, 0].set_title("Predictive R² (dot) and Pearson r² (line)", loc="left", pad=14)
axes[0, 1].set_title("Mean prediction error by upstream area (km²)", loc="left", pad=14)
fig.subplots_adjust(top=.77, bottom=.17, left=.08, right=.98, wspace=.23, hspace=.42)
fig.text(.035, .94, "River metabolism on Maavara’s random test split", weight="bold", size=19)
fig.legend(axes[0, 1].collections, ["OG   Maavara", "A   Original eligibility", "B   Positive only",
           "C   Uncertainty-informed"], loc="upper left", bbox_to_anchor=(.025, .916), ncol=4, frameon=False)
fig.text(.035, .064, "147,108 daily observations per process. Bias = predicted − observed (g O₂ m⁻² d⁻¹). ER is sign-adjusted. All 355 sites also occur in training.")
fig.text(.035, .03, "Area labels give the lower edge of each tenfold band. Parentheses show test site counts. Shaded bands contain 10 or fewer sites.")
fig.savefig("figures/01ac_gate4.png", dpi=160)
