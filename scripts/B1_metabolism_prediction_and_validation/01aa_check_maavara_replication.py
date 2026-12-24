"""B1.3a: compare saved seven-predictor rates from the repository root, without fitting."""
from pathlib import Path

import numpy as np
import pandas as pd

raw = Path("data/raw/dryad_data")
saved = Path("data/processed/17_maavara_refits")
audit = pd.read_csv(saved / "replication_against_downloaded.csv")
area = pd.read_csv(raw / "scaling_dataset_Qmonth_06082024.csv",
                   usecols=["COMID", "uparea"]).set_index("COMID").uparea
assert area.index.is_unique and (area > 0).all()


def summary(rows):
    # Equal weight per matched reach-month. Sums of rates are not network fluxes.
    diff = rows.refit - rows.original
    return pd.Series(dict(n=len(rows), r=rows.original.corr(rows.refit),
                          rmse=np.sqrt((diff ** 2).mean()), bias=diff.mean(),
                          relative_pct=100 * diff.sum() / rows.original.sum(),
                          area_r=diff.corr(rows.log_area)))


for process in ["GPP", "ER"]:
    months = []
    for row in audit.query("process == @process").itertuples():
        original = pd.read_csv(row.downloaded_file, index_col="COMID").squeeze("columns")
        refit = pd.read_csv(saved / "with_uparea" / process / Path(row.downloaded_file).name,
                            index_col="COMID").squeeze("columns")
        for series in [original, refit]:
            assert series.index.is_unique and set(series.index) == set(area.index)
        matched = pd.DataFrame(dict(original=original, refit=refit, log_area=np.log10(area))).dropna()
        check = summary(matched)
        np.testing.assert_allclose([check.n, check.r, check.rmse, check.bias],
                                   [row.n_matched, row.pearson_r, row.rmse, row.bias])
        months.append(matched.assign(month=row.month))

    data = pd.concat(months, ignore_index=True)
    assert data.month.nunique() == 12
    print(process, summary(data))
    print(data.groupby("month").apply(summary, include_groups=False).round(5))
    # Decades preserve the largest basins, which equal-count groups can obscure.
    print(data.groupby(np.floor(data.log_area)).apply(summary, include_groups=False).round(5))
    largest = data.loc[data.log_area >= 6]
    print("Largest basins by month")
    print(largest.groupby("month").apply(summary, include_groups=False).round(5))
