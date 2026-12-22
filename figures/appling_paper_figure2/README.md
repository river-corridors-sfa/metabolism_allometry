# Appling et al. (2018), Figure 2 remake

Run from the repository root:

```bash
Rscript scripts/261130_remake_appling_figure2.R
```

The R script writes two CONUS-only PNG/PDF maps: the site-only remake and a
version with MERIT flowlines beneath the same sites. It exports the 355
modeled CONUS sites, all 598 CONUS candidate sites, and a count by legend bin. It also
retains exports of the complete 356-site modeled and 602-site candidate source
tables. Site coordinates come from the
[USGS site data release](https://www.sciencebase.gov/catalog/item/59bff64be4b091459a5e098b).
Counts of daily metabolism estimates come from the [USGS daily predictions
release](https://www.sciencebase.gov/catalog/item/59eb9c0ae4b0026a55ffe389),
not the local Maavara derivative. If the cached raw source files are absent,
the script downloads the official USGS files and regenerates the count cache.

The source data contain 602 candidate locations. Of these, 356 have at least
one daily metabolism estimate and 246 have none; the 356 sites contribute
490,907 site-days. The figure shows only CONUS: 355 modeled sites and 243
unmodeled candidates. The local Maavara derivative omits Alaska site
`nwis_15298040` and its 549 days; the complete source exports include it.

The point positions, zero/positive classification, and five color bins follow
the [published Figure 2](https://www.nature.com/articles/sdata2018292) and
the [authors' plotting code](https://github.com/aappling-usgs/stream_metab_usa/blob/master/4_manuscript/code/fig_site_description.R).
The original code refers to an undefined `year_breaks` variable and places
the minimum modeled count (61 days) at a cut boundary. This script corrects
both issues. The CONUS state fill is light gray, and modeled circles are 25%
larger than the unmodeled triangles. It uses a modern Natural Earth state
basemap, so the outline is not pixel identical to the published figure.

## MERIT flowline underlay

`figure_2_with_merit_flowlines` uses the repository's stage 03 filtered MERIT
flowline shapefile. It contains 163,956 distinct CONUS COMIDs. All 163,956
are present in the raw Maavara prediction input. Stage 03 has applied the
catchment identity and HUC spatial screens; it precedes any GPP or ER rate
filter. The plot draws every one of these flowlines in blue below the Appling
site points. Its vector PDF is 36 MB because it retains the line geometry.

The Appling monitoring sites are plotted at their reported coordinates. The
map juxtaposes those sites with the Maavara-matched MERIT network; it does not
assign each monitoring site to a particular MERIT COMID or estimate the exact
fraction of reaches monitored.
