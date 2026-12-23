"""Gate 4. Use the B1.3b non-contracted build. Only predict held-out rows."""
import importlib
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import sklearn
from sklearn.ensemble import RandomForestRegressor
from sklearn.model_selection import GroupKFold, train_test_split
from sklearn.tree import _criterion

base = importlib.import_module("01a_refit_maavara_with_without_uparea")
assert sys.version_info[:3] == (3, 12, 2)
assert [np.__version__, pd.__version__, sklearn.__version__, base.scipy.__version__, base.joblib.__version__] == [
    "1.26.4", "2.2.1", "1.4.2", "1.13.0", "1.4.2"]
print(_criterion.__file__)
data = pd.read_csv("data/raw/dryad_data/appling_data_06202024.csv")
rows = np.arange(len(data))
# Freeze before eligibility. GroupKFold balances row counts without splitting sites.
random_split = train_test_split(rows, test_size=.30, random_state=24)
folds = list(GroupKFold(5).split(rows, groups=data.site_name))
assert np.array_equal(np.sort(np.concatenate([test for _, test in folds])), rows)
for train, test in folds:
    assert set(data.site_name.iloc[train]).isdisjoint(data.site_name.iloc[test])


def predict(x, y, train, test):
    # Continue one seed stream across batches to limit memory. OOB scoring is
    # unused and does not affect the fitted trees. Only evaluate the fixed test set.
    params = dict(base.RF_PARAMETERS, random_state=np.random.RandomState(24),
                  n_estimators=50, n_jobs=9, oob_score=False)
    prediction = np.zeros(len(test))
    for _ in range(10):
        forest = RandomForestRegressor(**params).fit(x.iloc[train], y[train])
        prediction += forest.predict(x.iloc[test]) / 10
        del forest
    return prediction


out = Path("data/processed/01ac_gate4")
out.mkdir(exist_ok=True)
if "--report-only" not in sys.argv:
    # A stock build can have identical package versions but different tree arithmetic.
    for process, expected in [("GPP", .9098517792992108), ("ER", .8823234999042031)]:
        x, y = base.training_data(data, base.PROCESS_SPECS[process], "with_uparea")
        reference = predict(x, y, *random_split)
        r = np.corrcoef(y[random_split[1]], reference)[0, 1]
        print("Reference", process, r)
        np.testing.assert_allclose(r, expected, atol=1e-12, rtol=0)

    # Separate checkpoints for this diagnostic only. Never write to production paths.
    for fold, (train, test) in enumerate([random_split] + folds):
        for process, spec in base.PROCESS_SPECS.items():
            x, y = base.training_data(data, spec, "without_uparea")
            assert x.shape[1] == 6 and "uparea" not in x
            if process == "GPP":
                lower, upper = data["GPP.lower"].values, data["GPP.upper"].values
            else:
                lower, upper = -data["ER.upper"].values, -data["ER.lower"].values
            assert np.all((lower <= y) & (y <= upper) & (y != 0))
            for model in "ABC":
                file = out / f"{process}_{fold}_{model}.npz"
                keep = train
                target = y.copy()
                if model == "B":
                    keep = train[y[train] > 0]
                if model == "C":
                    overlap = (lower[train] <= 0) & (upper[train] >= 0)
                    keep = train[(y[train] > 0) | overlap]
                    target[keep] = np.maximum(y[keep], 0)
                print("Predicting", fold, process, model, len(keep), len(test))
                prediction = predict(x, target, keep, test)
                np.savez(file, row=test, prediction=prediction, n_train=len(keep))

# Reconstruct the evaluation sets from the raw observations, never the fitted labels.
parts = []
for fold, (_, test) in enumerate([random_split] + folds):
    for process in ["GPP", "ER"]:
        observed = data[process] if process == "GPP" else -data[process]
        rows_test = data.iloc[test][["site_name", "uparea"]].copy()
        rows_test["observed"] = observed.iloc[test]
        rows_test["fold"] = fold
        rows_test["process"] = process
        for model in "ABC":
            fit = np.load(out / f"{process}_{fold}_{model}.npz")
            np.testing.assert_array_equal(fit["row"], test)
            assert np.isfinite(fit["prediction"]).all()
            rows_test[model] = fit["prediction"]
        parts.append(rows_test)
scores = pd.concat(parts)
scores["decade"] = np.floor(np.log10(scores.uparea)).astype(int)


def metrics(group, model, balance):
    # Inverse site counts give each site equal total weight within this evaluation set.
    w = np.ones(len(group))
    if balance == "site":
        w = 1 / group.groupby("site_name")["observed"].transform("size").to_numpy()
    w = w / w.sum()
    y = group.observed.to_numpy()
    p = group[model].to_numpy()
    error = p - y
    mse = np.sum(w * error**2)
    yc = y - np.sum(w * y)
    pc = p - np.sum(w * p)
    variance = np.sum(w * yc**2)
    return dict(rmse=np.sqrt(mse), mae=np.sum(w * abs(error)), bias=np.sum(w * error),
                predictive_r2=1 - mse / variance,
                pearson_r2=np.sum(w * yc * pc)**2 / (variance * np.sum(w * pc**2)))


# Pool out-of-fold predictions before scoring. Keep individual folds for paired checks.
records = []
for process, group in scores.groupby("process", sort=False):
    site_cv = group[group.fold > 0]
    assert site_cv.index.is_unique and len(site_cv) == len(data)
    sets = {"random": group[group.fold == 0], "site_cv": site_cv}
    for fold, block in site_cv.groupby("fold"):
        sets[f"fold_{fold}"] = block
    for decade, block in site_cv.groupby("decade"):
        sets[f"area_1e{decade}"] = block
    for split, block in sets.items():
        for balance in ["pooled", "site"]:
            for model in "ABC":
                records.append(dict(process=process, split=split, weight=balance,
                    model=model, n=len(block), sites=block.site_name.nunique(),
                    **metrics(block, model, balance)))

table = pd.DataFrame(records)
keys = ["process", "split", "weight"]
for metric in ["rmse", "mae", "bias", "predictive_r2", "pearson_r2"]:
    baseline = table.groupby(keys)[metric].transform("first")
    table["delta_" + metric] = table[metric] - baseline
summary = table[table.split.isin(["random", "site_cv"])]
print(summary.round(4).to_string(index=False))
print(table[table.split.str.startswith("fold")].round(4).to_string(index=False))
area = table[table.split.str.startswith("area")].copy()
print(area[["process", "split", "weight", "model", "bias"]].round(4).to_string(index=False))
summary.to_csv("figures/01ac_gate4_performance.csv", index=False, float_format="%.6f")

# One figure: compare unseen-site performance across folds and watershed sizes.
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

colors = ["#243957", "#B54916", "#008476"]
labels = ["A   Original", "B   Positive only", "C   Uncertainty-informed"]
fig, axes = plt.subplots(2, 2, figsize=(13, 8), sharey="col")
for row, process in enumerate(["GPP", "ER"]):
    for col, (prefix, metric) in enumerate([("fold", "predictive_r2"), ("area", "bias")]):
        ax = axes[row, col]
        panel = table[(table.process == process) & (table.weight == "site") &
                      table.split.str.startswith(prefix)]
        for i, model in enumerate("ABC"):
            values = panel[panel.model == model]
            pos = np.arange(len(values))
            ax.scatter(pos + (i - 1)*.21, values[metric], color=colors[i],
                       marker=["o", "s", "D"][i], s=45, label=labels[i], zorder=3)
        ax.axhline(0, color="#758597", linewidth=1)
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#E2E8EF")
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0, pad=6)
        ticks = ["1", "2", "3", "4", "5"] if col == 0 else ["10¹", "10²", "10³", "10⁴", "10⁵", "10⁶"]
        ax.set_xticks(pos, [f"{tick}\n({n})" for tick, n in zip(ticks, values.sites)])
        ax.set_ylabel(process + ("   •   Predictive R²" if col == 0 else "   •   Mean bias"))
        if row == 0:
            ax.set_title(["Predictive skill by held-out fold", "Bias by upstream area (km²)"][col],
                         loc="left", weight="bold", pad=12)
        if col == 1:
            ax.axvspan(3.5, 5.5, color="#F6F1E8", zorder=-1)
            ax.set_xlim(-.5, 5.5)

fig.subplots_adjust(top=.77, bottom=.16, left=.09, right=.98, wspace=.26, hspace=.37)
fig.text(.04, .94, "Predicting metabolism at unseen sites", size=20, weight="bold")
fig.legend(*axes[0, 0].get_legend_handles_labels(), loc="upper left",
           bbox_to_anchor=(.03, .916), ncol=3, frameon=False)
fig.text(.04, .063, "Each site has equal weight. Parentheses show site counts. Area labels give the lower edge of each tenfold band. Shading marks bands with ≤10 sites.")
fig.text(.04, .031, "Bias = predicted − observed (g O₂ m⁻² d⁻¹). ER is sign-adjusted. Negative predictive R² means higher squared error than the evaluation mean.")
fig.savefig("figures/01ac_gate4.png", dpi=160)
