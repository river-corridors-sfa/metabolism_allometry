"""Gate 5. Run with the off build from 01ab_replay_macos.sh --build-only."""
import importlib
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestRegressor
from sklearn.model_selection import train_test_split
from sklearn.tree import _criterion

base = importlib.import_module("01a_refit_maavara_with_without_uparea")
versions = base.check_versions(False)
assert versions["python"] == "3.12.2" and versions["joblib"] == "1.4.2"
assert Path(_criterion.__file__).parents[2].name == "off"
print(versions, _criterion.__file__)

raw = Path("data/raw/dryad_data")
out = Path("data/processed/01ad_gate5")
out.mkdir(exist_ok=True)
data = pd.read_csv(raw / "appling_data_06202024.csv")
scale = pd.read_csv(raw / "scaling_dataset_Qmonth_06082024.csv")
assert len(scale) == scale.COMID.nunique() == 175116
train, test = train_test_split(np.arange(len(data)), test_size=.3, random_state=24)
assert (len(train), len(test)) == (343250, 147108)
scores = pd.read_csv("figures/B1_metabolism_prediction_and_validation/01ac_gate4_performance.csv").query(
    "model == 'A' and area_km2 == 'All'").set_index("process")
base.MONTHS["Feb"]["doy"] = 45

for process, spec in base.PROCESS_SPECS.items():
    path = out / f"{process}.csv"
    if path.exists():
        print("Reusing", path)
        continue
    x, y = base.training_data(data, spec, "without_uparea")
    assert x.shape[1] == 6 and "uparea" not in x
    np.testing.assert_array_equal(y, data.GPP if process == "GPP" else -data.ER)
    monthly = pd.concat([base.scaling_data(scale, spec, "without_uparea", m)
                         for m in base.MONTHS], ignore_index=True)
    assert monthly.columns.equals(x.columns)
    # Gate 4 batches share one seed stream. Route NaN inputs through the trees.
    params = dict(base.RF_PARAMETERS, random_state=np.random.RandomState(24),
                  n_estimators=50, oob_score=False)
    check = np.zeros(len(test))
    a = np.zeros(len(monthly))
    for batch in range(10):
        forest = RandomForestRegressor(**params).fit(x.iloc[train], y[train])
        check += forest.predict(x.iloc[test]) / 10
        a += forest.predict(monthly) / 10
        del forest
        print(process, (batch + 1) * 50)
    np.testing.assert_allclose(np.corrcoef(check, y[test])[0, 1] ** 2,
                               scores.loc[process, "pearson_r2"], atol=5e-9, rtol=0)

    # Both are daily areal rates in g O2 m^-2 d^-1. NaN stays missing.
    result = pd.DataFrame(dict(COMID=np.tile(scale.COMID, 12),
                               month=np.repeat(np.arange(1, 13), len(scale)),
                               missing_input=monthly.isna().any(axis=1),
                               A=a, D=np.maximum(0, a)))
    assert not result.duplicated(["COMID", "month"]).any()
    assert not np.isinf(a).any() and result.D.dropna().ge(0).all()
    assert result.D.isna().equals(result.A.isna())
    base.atomic_csv(result, path)
