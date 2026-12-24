# metabolism_allometry
Explore allometric scaling of annual CONUS metabolism.

## Current analysis

Use the [approved B1 annual input](docs/PAPERBOT.md#b19--final-methodology-and-b1-closure) from the repository root. After the verified upstream products are available, run `Rscript scripts/B1_metabolism_prediction_and_validation/01an_finalize_b1.R`. Processed data are local.

```r
source("scripts/B1_metabolism_prediction_and_validation/read_b1_metabolism.R")
observations <- read_b1_metabolism()
```

The reader applies the approved reach and process screen. For routing checks use `read_b1_metabolism(all_nodes = TRUE)`. Keep all nodes when tracing connections. Scripts using monthly step 07 data reproduce historical analyses only.

Data sources (note: large sources not synced, but can either be downloaded via links below or reproduced via code):
 - data/raw/dryad_data: https://datadryad.org/dataset/doi:10.5061/dryad.c2fqz61kx
 - data/raw/merit_data: https://drive.google.com/drive/folders/1qYRqhnBVk7n4UTeJBOGwebso8iu_KOLr