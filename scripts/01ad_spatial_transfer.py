"""B1.4a | Use the Gate 4 non-contracted build and saved site folds."""
import importlib
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import sklearn
from sklearn.ensemble import RandomForestRegressor
from sklearn.model_selection import GroupKFold
from sklearn.tree import _criterion

base = importlib.import_module("01a_refit_maavara_with_without_uparea")
assert sys.version_info[:3] == (3, 12, 2)
assert [np.__version__, pd.__version__, sklearn.__version__, base.scipy.__version__, base.joblib.__version__] == [
    "1.26.4", "2.2.1", "1.4.2", "1.13.0", "1.4.2"]
print(_criterion.__file__)
data = pd.read_csv("data/raw/dryad_data/appling_data_06202024.csv")
rows = np.arange(len(data))
# Freeze before eligibility. GroupKFold balances row counts without splitting sites.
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


gate4 = Path("data/processed/01ac_gate4")
out = Path("data/processed/01ad_spatial_transfer")
out.mkdir(exist_ok=True)
models = ["Seven", "A", "B", "C"]

# Confirm all old checkpoints use exactly these test rows, in this order.
for fold, (train, test) in enumerate(folds, 1):
    for process in ["GPP", "ER"]:
        for model in "ABC":
            with np.load(gate4 / f"{process}_{fold}_{model}.npz") as fit:
                np.testing.assert_array_equal(fit["row"], test)
                if model == "A":
                    assert fit["n_train"] == len(train)

# Reuse Model A eligibility and forest settings. Restore only upstream area.
for process, spec in base.PROCESS_SPECS.items():
    x, y = base.training_data(data, spec, "with_uparea")
    assert x.drop(columns="uparea").equals(base.training_data(data, spec, "without_uparea")[0])
    for fold, (train, test) in enumerate(folds, 1):
        file = out / f"{process}_{fold}_Seven.npz"
        if "--report-only" not in sys.argv:
            print("Seven predictors", process, fold, len(train), len(test))
            prediction = predict(x, y, train, test)
            np.savez(file, row=test, prediction=prediction)

# Calendar months stay separate across years. Keep partial months and pair days
# before averaging so all models are evaluated on the same observations.
dates = pd.to_datetime(data.date, format="%m/%d/%y")
assert dates.dt.month.equals(data.month.astype(dates.dt.month.dtype))
assert not data.duplicated(["site_name", "date"]).any()
assert data.groupby("site_name").uparea.nunique().max() == 1
values = ["observed"] + models
keys = ["site_name", "fold", "band", "month"]
records = []
for process in ["GPP", "ER"]:
    daily = pd.DataFrame(dict(site_name=data.site_name, month=dates.dt.to_period("M"),
        band=np.floor(np.log10(data.uparea)).astype(int),
        observed=data.GPP if process == "GPP" else -data.ER))
    for fold, (_, test) in enumerate(folds, 1):
        daily.loc[test, "fold"] = fold
        for model in models:
            folder = out if model == "Seven" else gate4
            with np.load(folder / f"{process}_{fold}_{model}.npz") as fit:
                np.testing.assert_array_equal(fit["row"], test)
                daily.loc[test, model] = fit["prediction"]
    assert np.isfinite(daily[values]).all().all()
    monthly = daily.groupby(keys, as_index=False)[values].mean()
    assert len(monthly) == 20578

    # Pool out-of-fold predictions, then repeat giving each site equal total weight.
    for scale, frame in [("daily", daily), ("monthly", monthly)]:
        for weight in ["site", "pooled"]:
            w = np.ones(len(frame))
            if weight == "site":
                w = 1 / frame.groupby("site_name")["observed"].transform("size")
            observed = frame.observed
            variance = np.average((observed - np.average(observed, weights=w))**2, weights=w)
            for model in models:
                error = frame[model] - observed
                mse = np.average(error**2, weights=w)
                result = dict(process=process, scale=scale, weight=weight, model=model,
                              n=len(frame), sites=frame.site_name.nunique(),
                              rmse=np.sqrt(mse), mae=np.average(abs(error), weights=w),
                              bias=np.average(error, weights=w), predictive_r2=1 - mse / variance)
                # Each site belongs to one area decade. Re-normalize within each band.
                for band in range(1, 7):
                    mask = frame.band == band
                    result[f"bias_1e{band}_to_1e{band+1}"] = np.average(error[mask], weights=w[mask])
                records.append(result)
        # Paired fold differences check whether the aggregate result is consistent.
        for fold, block in frame.groupby("fold"):
            weights = 1 / block.groupby("site_name")["observed"].transform("size")
            rmse = np.sqrt(np.average((block[["A", "Seven"]].sub(block.observed, axis=0))**2,
                                      weights=weights, axis=0))
            print(process, scale, int(fold), "RMSE A minus Seven", round(rmse[0]-rmse[1], 4))

table = pd.DataFrame(records)
# Independently reconcile the six-predictor daily results to Gate 4.
old = pd.read_csv("figures/01ac_gate4_performance.csv").query("split == 'site_cv'")
index = ["process", "model", "weight"]
metrics = ["rmse", "mae", "bias", "predictive_r2"]
reused = table.query("scale == 'daily' and model != 'Seven'")
np.testing.assert_allclose(reused.set_index(index).sort_index()[metrics],
                           old.set_index(index).sort_index()[metrics], atol=5.1e-7, rtol=0)
table.to_csv("figures/01ad_spatial_transfer.csv", index=False, float_format="%.6f")
print(table.iloc[:, :10].round(4).to_string(index=False))

# Show equal-site results. Use identical bias scales for daily and monthly rates.
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

site = table.query("weight == 'site'")
counts = daily.groupby("band").site_name.nunique()
colors = ["#774798", "#214568", "#C45115", "#008574"]
fig, axes = plt.subplots(2, 3, figsize=(14, 7), sharey="col",
                         gridspec_kw={"width_ratios": [1, 1.55, 1.55]})
for row, process in enumerate(["GPP", "ER"]):
    panel = site[site.process == process]
    for i, model in enumerate(models):
        pair = panel[panel.model == model].set_index("scale")
        axes[row, 0].plot([0, 1], pair.loc[["daily", "monthly"], "predictive_r2"],
                          color=colors[i], marker=["o", "s", "^", "D"][i], label=model)
        for col, scale in enumerate(["daily", "monthly"], 1):
            bias = pair.loc[scale].filter(like="bias_1e").to_numpy(dtype=float)
            axes[row, col].scatter(np.arange(6) + (i-1.5)*.18, bias, color=colors[i],
                                   marker=["o", "s", "^", "D"][i], s=40, zorder=3)
    axes[row, 0].set(xlim=(-.12, 1.12), xticks=[0, 1], xticklabels=["Daily", "Monthly"],
                     ylabel=process + "   •   Predictive R²")
    axes[row, 1].set_ylabel(process + "   •   Mean bias")
    for ax in axes[row, 1:]:
        ax.set_xlim(-.5, 5.5)
        ax.set_xticks(range(6), [f"$10^{b}$\n({n})" for b, n in counts.items()])
        ax.axvspan(3.5, 5.5, color="#F6F1E8", zorder=-2)
        ax.set_ylim(-4.5, 4.5)

for ax in axes.flat:
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#DFE6ED")
    ax.axhline(0, color="#748497", lw=1, zorder=1)
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0, pad=5)
for ax, title in zip(axes[0], ["Skill at unseen sites", "Daily bias by area (km²)", "Monthly bias by area (km²)"]):
    ax.set_title(title, loc="left", weight="bold", pad=12)
fig.subplots_adjust(top=.77, bottom=.17, left=.075, right=.98, wspace=.27, hspace=.4)
fig.text(.035, .94, "Does monthly averaging improve transfer to new sites?", size=19, weight="bold")
fig.legend(axes[0, 0].lines[:4], ["Seven predictors", "A   Original eligibility", "B   Positive only",
           "C   Uncertainty-informed"], loc="upper left", bbox_to_anchor=(.025, .914), ncol=4, frameon=False)
fig.text(.035, .066, "Each site has equal weight. Monthly means use paired days within each site, year and month. Bias = predicted − observed (g O₂ m⁻² d⁻¹).")
fig.text(.035, .03, "Area labels show the lower edge of each tenfold band. Parentheses give site counts. Shaded bands have 10 or fewer sites.")
fig.savefig("figures/01ad_spatial_transfer.png", dpi=160)
