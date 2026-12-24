"""B1.3b: isolated seven-feature replay. Print diagnostics only, never save fits."""
import importlib
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from sklearn.tree import _criterion
from sklearn.model_selection import train_test_split
from sklearn.ensemble import RandomForestRegressor

base = importlib.import_module("01a_refit_maavara_with_without_uparea")
raw = Path("data/raw/dryad_data")
saved = Path("data/processed/17_maavara_refits/with_uparea")
process = sys.argv[1]
spec = base.PROCESS_SPECS[process]
print(process, _criterion.__file__)
training = pd.read_csv(raw / "appling_data_06202024.csv")
x, y = base.training_data(training, spec, "with_uparea")
train, test, target, observed = train_test_split(x, y, test_size=.3, random_state=24)
print("Sites at or above 1 million km²", training.loc[training.uparea >= 1e6, "site_name"].nunique())
del training

# Evaluate all reaches, including missing inputs via native forest routing.
sample = pd.read_csv(raw / "scaling_dataset_Qmonth_06082024.csv").set_index("COMID", drop=False)
# Use the smaller panel for the compiler control.
control = "--panel" in sys.argv
if control:
    sample = sample.loc[(sample.uparea >= 1e6) | sample.isna().any(axis=1) |
                        (np.arange(len(sample)) % 100 == 0)]
inputs, reference = [], []
for month in base.MONTHS:
    inputs.append(base.scaling_data(sample, spec, "with_uparea", month))
    name = f"scaling_{process}_pred_{month}.csv"
    old = pd.read_csv(saved / process / name, index_col="COMID").iloc[:, 0]
    published = pd.read_csv(raw / f"scaling_{process}_pred" / name, index_col="COMID").iloc[:, 0]
    reference.append(pd.DataFrame(dict(area=sample.uparea, month=month,
        old=old.loc[sample.index], published=published.loc[sample.index])))
# February alone differed in the pilot. Test adjacent dates with all other inputs fixed.
feb = inputs[1]
monthly = pd.concat(inputs + [feb.assign(doy=45), feb.assign(doy=47)])
del inputs
results = pd.concat(reference, ignore_index=True)

# Stream the same 500 tree seeds in batches to bound memory. OOB scoring
# does not change the trees and is unnecessary for held-out predictions.
settings = dict(base.RF_PARAMETERS, random_state=np.random.RandomState(24),
                n_estimators=50, n_jobs=7, oob_score=False)
pred = np.zeros(len(test))
rates = np.zeros(len(monthly))
for i in range(10):
    forest = RandomForestRegressor(**settings).fit(train, target)
    pred += forest.predict(test) / 10
    rates += forest.predict(monthly) / 10
    print((i+1)*50, np.corrcoef(pred, observed)[0, 1])
    del forest

results["replay"] = rates[:len(results)]
february = results.month == "Feb"
day45, day47 = np.split(rates[len(results):], 2)
for day, values in [(45, day45), (46, results.loc[february, "replay"].to_numpy()), (47, day47)]:
    delta = values - results.loc[february, "published"].to_numpy()
    print("February", day, "RMSE", np.sqrt(np.mean(delta**2)), "max", abs(delta).max())
# Keep 01a's date for the control. Day 45 was independently identified in ER.
if not control:
    results.loc[february, "replay"] = day45
print("Max absolute difference by month")
print((results.replay - results.published).abs().groupby(results.month).max())


# Report relative sum bias and paired RMSE on identical rows.
def compare(rows):
    out = {}
    for name in ["old", "replay"]:
        error = rows[name] - rows.published
        out[name + "_pct"] = 100 * error.sum() / rows.published.sum()
        out[name + "_rmse"] = np.sqrt((error ** 2).mean())
    out["replay_vs_old"] = np.sqrt(((rows.replay - rows.old) ** 2).mean())
    return pd.Series(out)


complete = results.dropna()
# Locate the summer deficit within the largest basin class using the saved refits.
if process == "GPP":
    summer = complete.loc[(complete.area >= 1e6) & complete.month.isin(["Jul", "Aug"])]
    gap = summer.old - summer.published
    print("Signed summer gap by month and area below 1.5 million km²")
    print(gap.groupby([summer.month, summer.area < 1.5e6]).agg(["size", "sum"]))

print("All complete", compare(complete))
print("By log10 area", complete.groupby(np.floor(np.log10(complete.area))).apply(
    compare, include_groups=False))
print("Largest", complete.loc[complete.area >= 1e6].groupby("month").apply(
    compare, include_groups=False))
missing = results.loc[results.old.isna()]
print("Native missing-value RMSE", np.sqrt(((missing.replay - missing.published)**2).mean()))

if control:
    np.testing.assert_allclose(complete.replay, complete.old, atol=1e-9, rtol=0)
else:
    assert len(results) == 175116 * 12 and np.isfinite(results.published).all()
    np.testing.assert_allclose(results.replay, results.published, atol=1e-9, rtol=0)
