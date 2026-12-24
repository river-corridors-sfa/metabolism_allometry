"""Gate 4. Use the B1.3b non-contracted build. Compare OG and A/C/D on Maavara’s original held-out rows."""
import importlib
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

    # Fit three forests. C recodes only uncertain negative training responses.
    six = x.drop(columns="uparea")
    keep = train[(y[train] > 0) | overlaps]
    target_c = y.copy()
    target_c[keep] = np.maximum(y[keep], 0)
    predictions = {}
    predictions["OG"] = predict(x, y, train)
    observed = y[test]
    r = np.corrcoef(observed, predictions["OG"])[0, 1]
    np.testing.assert_allclose(r**2, published[process], rtol=0, atol=1e-12)
    print(process, "OG verified", r**2)

    predictions["A"] = predict(six, y, train)
    predictions["C"] = predict(six, target_c, keep)
    # D constrains the final ensemble mean. A floor of zero does not imply inactivity.
    predictions["D"] = np.maximum(0, predictions["A"])
    correction = predictions["D"] - predictions["A"]

    # Pool daily rows nationally and within each upstream-area decade.
    for band in range(7):
        mask = np.ones(len(test), dtype=bool) if band == 0 else bands == band
        for model, values in predictions.items():
            obs, pred = observed[mask], values[mask]
            error = pred - obs
            record = dict(process=process, model=model,
                          area_km2="All" if band == 0 else f"[1e{band},1e{band+1})",
                          predictors=7 if model == "OG" else 6,
                          n_train=len(keep) if model == "C" else len(train),
                          n_test=len(obs), sites=len(np.unique(sites[mask])),
                          predictive_r2=base.r2_score(obs, pred),
                          pearson_r2=np.corrcoef(obs, pred)[0, 1]**2,
                          rmse=np.sqrt(np.mean(error**2)), mae=np.mean(abs(error)),
                          bias=np.mean(error))
            if model == "D":
                # Frequency uses all rows in this band. Magnitudes use changed rows only.
                changes = correction[mask & (correction > 0)]
                record.update(n_changed=len(changes), pct_changed=100 * len(changes) / len(obs),
                              mean_increase_all=correction[mask].mean())
                if len(changes):
                    record.update(mean_changed=changes.mean(), median_changed=np.median(changes),
                                  p95_changed=np.percentile(changes, 95), max_changed=changes.max())
            records.append(record)
    print(process, "comparison complete")

table = pd.DataFrame(records)
table["n_changed"] = table.n_changed.astype("Int64")
overall = table[table.area_km2 == "All"]
by_area = table[table.area_km2 != "All"]
pd.concat([overall, by_area]).to_csv("figures/B1_metabolism_prediction_and_validation/01ac_gate4_performance.csv",
                                    index=False, float_format="%.8f")

# Show fit, signed errors and the fraction of A predictions changed by D.
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

colors = ["#663C8B", "#214568", "#008574", "#BC4A10"]
fig, axes = plt.subplots(2, 3, figsize=(15, 7), sharey="col",
                         gridspec_kw={"width_ratios": [1, 1.45, 1.2]})
ticks = [f"$10^{k}$\n({n})" for k, n in enumerate(counts, 1)]
for row, process in enumerate(["GPP", "ER"]):
    skill, bias, changed = axes[row]
    panel = overall[overall.process == process]
    areas = by_area[by_area.process == process]
    for i, result in enumerate(panel.itertuples()):
        skill.plot(i, result.predictive_r2, "o", color=colors[i], ms=8)
        skill.plot(i, result.pearson_r2, "_", color="black", ms=16, mew=1.5)
        errors = areas.loc[areas.model == result.model, "bias"]
        bias.scatter(np.arange(6) + (i-1.5)*.19, errors, color=colors[i],
                     marker=["o", "s", "D", "^"][i], s=42, zorder=3)
    skill.set_xticks(range(4), panel.model)
    skill.set_xlim(-.5, 3.5)
    skill.set_ylabel(process + "   •   R²")
    bias.axhline(0, lw=1, color="#667785")
    bars = changed.bar(range(6), areas.loc[areas.model == "D", "pct_changed"],
                       width=.65, color=colors[-1])
    changed.bar_label(bars, fmt="%.1f%%", padding=3, fontsize=9)
    changed.set_ylim(0, 9.5)
    changed.set_yticks([])
    for ax in [bias, changed]:
        ax.set_xlim(-.5, 5.5)
        ax.axvspan(3.5, 5.5, color="#F5EFE7", zorder=-2)
        ax.set_xticks(range(6), ticks)

for ax in axes.flat:
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#DFE6ED")
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0, pad=6)
for ax, title in zip(axes[0], ["Predictive R² (dot) and Pearson r² (line)",
                               "Mean bias by upstream area (km²)", "A predictions set to zero by D"]):
    ax.set_title(title, loc="left", pad=14, fontsize=12)
fig.subplots_adjust(top=.77, bottom=.17, left=.065, right=.98, wspace=.23, hspace=.42)
fig.text(.035, .94, "River metabolism on Maavara’s random test split", weight="bold", size=19)
fig.legend(axes[0, 1].collections, ["OG   Maavara", "A   Original eligibility",
           "C   Uncertainty-informed", "D   A with negative predictions set to zero"],
           loc="upper left", bbox_to_anchor=(.025, .916), ncol=4, frameon=False)
fig.text(.035, .064, "147,108 daily observations per process. Bias = predicted − observed (g O₂ m⁻² d⁻¹). ER is sign-adjusted. All 355 sites also occur in training.")
fig.text(.035, .03, "Area labels give the lower edge of each tenfold band. Parentheses show test site counts. Shaded bands contain 10 or fewer sites.")
fig.savefig("figures/B1_metabolism_prediction_and_validation/01ac_gate4.png", dpi=160)
