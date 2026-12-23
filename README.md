# Single-cell PBPK–TMDD

Estimate where an IV antibody binds in normal tissue. Each point on the map represents one cell type in one organ. Its horizontal position gives cumulative binding across that cell population. Its vertical position gives peak binding per cell.

## Run the study

Use Python 3.11 or 3.12. From the folder containing `run.py`, run

```bash
python -m pip install -r requirements.txt
python run.py
```

A clean checkout runs offline with the included EGFR and ERBB2 inputs. To reuse your original folders, see [Use the original data folder](#use-the-original-data-folder) below.

The default run simulates cetuximab–EGFR and trastuzumab–ERBB2 (HER2) for 60 days. Each of the seven doses per antibody starts a separate simulation at day zero. Only the two reference doses appear on the map.

| Antibody | Dose grid | Reference dose | Initial infusion |
|---|---|---|---|
| Cetuximab | 25, 50, 100, 150, 250, 400, 500 mg/m² | 400 mg/m² | 2 h |
| Trastuzumab | 0.1, 0.3, 1, 2, 4, 6, 8 mg/kg | 8 mg/kg | 1.5 h |

Open `results/cetuximab_trastuzumab_primary_single/`. Each run writes four files.

| File | Contents |
|---|---|
| `burden_hit.png` | 300 dpi map for quick inspection |
| `burden_hit.pdf` | The same map with vector graphics |
| `key_numbers.md` | Reference cells, Q75 cutoffs, dose summaries and clinical PK errors when available |
| `key_numbers.csv` | Values, ranks and quadrants for every simulated cell type and dose, including points outside the displayed range |

The bundled study run gives 1,008 CSV rows (72 cell types × 14 conditions). These two rows are useful checks after installation.

| Reference condition | Cell type | Peak hit per cell | Burden (nmol·day) | Hit rank | Burden rank |
|---|---|---:|---:|---:|---:|
| Cetuximab 400 mg/m² | Skin, suprabasal keratinocytes | 110,801.6 | 81.646 | 6 | 6 |
| Trastuzumab 8 mg/kg | Heart, cardiomyocytes | 217,201.3 | 98.252 | 1 | 3 |

## Use the original data folder

The four original folders stay together. You can point to the existing directory on your computer without copying, renaming or uploading it. Replace the example path below with your path to **data**, one level above **raw**.

```bash
python run.py --data-dir "/path/to/old-project/data" --inputs raw
```

Alternatively, put your existing `data/` folder next to `run.py`. The ZIP contains empty placeholders for the original folders. All required model constants and the small offline example live separately in `inputs/`, so you can replace the entire placeholder `data/` directory. From the new project root, run

```bash
python run.py --inputs raw
```

The program reads the originals without modifying the data directory. It prepares only the selected targets in memory and saves the same four result files. Large HPA files are streamed in blocks. Each raw run reads the files again. Use `--inputs processed` for a faster run if you already have the original allocation CSVs.

| Original location under `data/` | What belongs here |
|---|---|
| `raw/hpa/` | HPA v26 `rna_single_cell_cluster.tsv` (expression) and `rna_single_cell_clusters.tsv` (metadata). The final **s** distinguishes them. Plain TSV, single-TSV ZIP and GZIP are supported. |
| `raw/paxdb_v6/` | Extracted human PaxDb v6.1 integrated tables and their source datasets. Keep the original names. Subfolders are searched recursively. |
| `raw/paxdb_v5/` | Optional older release for a separate exploratory run with `--inputs raw-v5`. This also needs v6 integrated files to match STRING IDs. |
| `raw/dvp/` | The previous DVP files can stay here. DVP and IHC do not enter the binding simulation. |
| `external/` | Optional `<GENE>_allocation.csv` for a custom target, e.g. `EGFR_allocation.csv`. Other old files can stay here. |
| `processed/` | Old `Final_EGFR_Data.csv` and `Final_ERBB2_Data.csv` or the equivalents for another gene. Old Parquet files are not required or overwritten. |
| `study/` | Original `hpa_cells.csv` and `paxdb_bulk_anchor_datasets.csv` for the study-table route. |

### Raw input requirements

Use the [HPA download page](https://www.proteinatlas.org/about/download) and [PaxDb v6.1 datasets](https://pax-db.org/downloads/6.1/datasets/) if rebuilding the folders. Use the study releases for comparisons. Keep one copy per file in each release folder.

PaxDb expects `9606-HEART-integrated.txt`, `9606-KIDNEY-integrated.txt`, `9606-LIVER-integrated.txt`, `9606-LUNG-integrated.txt` and `9606-SKIN-integrated.txt`. Keep the human source dataset files named in each `#weights:` line. The five integrated files alone cannot reproduce the weighted median. A missing eligible dataset stops the run and reports its name. Check that the archive has been extracted and includes the individual studies.

[prepare.py](prepare.py) joins expression to cluster counts by tissue and cluster, keeps aggregation-eligible clusters and computes a cell-count-weighted mean nCPM. It removes groups with fewer than 10 cells or less than 0.1% of the tissue count. Raw zero RNA values use the original 10⁻⁶ placeholder. The study name filters exclude fetal, organoid, cell-line, culture, tumour and specified sub-tissue datasets. Primary and upper anchors use positive detections in retained datasets. When none detect the target, the integrated tissue abundance is used if available.

### Select a source

| Command | Input selected |
|---|---|
| `python run.py` | Automatic selection, described below |
| `python run.py --inputs raw` | HPA and PaxDb v6.1 only, including when external CSVs exist |
| `python run.py --inputs processed` | Original primary `Final_<GENE>_Data.csv` files |
| `python run.py --inputs processed --scenario lower` | Original `Final_<GENE>_Data_bulk-lower.csv` files. Use `upper` for the corresponding upper tables. |
| `python run.py --inputs study` | Recompute anchors from `data/study/` when present, otherwise use the bundled tables |
| `python run.py --inputs bundled` | Always use the included EGFR and ERBB2 example tables |
| `python run.py --inputs raw --drugs patritumab emibetuzumab` | Read ERBB3 and MET directly from the raw releases, provided both targets are available |

In automatic mode, `--expression` takes priority for a single drug. Otherwise the program checks `data/external/<GENE>_allocation.csv` and `data/<GENE>.csv` for each target. Remaining targets use raw inputs when HPA cluster files or a PaxDb v6 integrated file is detected. Incomplete raw inputs produce an error. If no raw inputs are detected, the program checks the study tables and then the bundled example. Existing processed CSVs require explicit selection to avoid reusing stale results.

The console and `key_numbers.md` identify the source used for each target. An explicit `--inputs` choice adds a suffix to the output folder, e.g. `results/cetuximab_trastuzumab_primary_single_raw/`. Use `--out` to distinguish runs on multiple datasets. The optional v5 run keeps the v6.1 drug parameters and is exploratory. The study PK error summary uses the small clinical table in `inputs/` and runs for full v6.1, study and bundled single-dose grids only.

Git ignores local files under `data/`, `local/` and `results*/`. The empty folder markers are tracked. Keep private inputs outside `inputs/` and check `git status` before publishing. Previously tracked files remain tracked even after adding ignore rules.

## Choose a run

| Goal | Command |
|---|---|
| One antibody, full dose grid | `python run.py --drugs cetuximab` |
| One dose, one panel | `python run.py --drugs trastuzumab --dose 4` |
| Different simulation window | `python run.py --drugs cetuximab --dose 250 --days 28` |
| Repeat dosing for both study antibodies | `python run.py --repeat` |
| One repeat regimen | `python run.py --drugs trastuzumab --repeat --days 84` |
| Alternative tissue protein inputs | `python run.py --scenario lower` or `python run.py --scenario upper` |
| Compare two antibodies on EGFR | `python run.py --drugs cetuximab second_mab` |
| Save a named run | `python run.py --drugs cetuximab --dose 400 --out results/pilot` |

Select one or two names from [drugs.toml](drugs.toml). Use a single name with `--dose` or `--expression`. A dose uses the unit in the corresponding drug block. The program prints its output folder. Rerunning in the same folder replaces the four outputs. Use `--out` to keep experiments separate, especially after editing parameters or inputs.

`--repeat` uses one loading dose followed by maintenance doses strictly before the end of the simulation. In this mode `--dose` changes only the loading dose. The study schedules are 400 then 250 mg/m² every 7 days and 8 then 6 mg/kg every 21 days. The repeat run uses the same finite observation window and makes no steady-state assumption.

## Use your own expression data

Start with **one gene per CSV** and one row per tissue and cell type. Use `heart`, `kidney`, `liver`, `lung` or `skin`. Use either RNA with a tissue protein measurement or direct copies per cell. The examples below are synthetic.

### A. Cell-type RNA and tissue protein abundance

Copy [examples/TEST1.csv](examples/TEST1.csv) or prepare a CSV like this one.

```csv
tissue,cell_type,cells,nCPM,bulk_ppm
heart,cardiomyocytes,100,32,2
heart,fibroblasts,200,4,2
heart,vascular endothelial cells,130,11,2
skin,basal keratinocytes,75,23,6
skin,suprabasal keratinocytes,120,36,6
skin,fibroblasts,200,3,6
```

| Field | How to prepare it |
|---|---|
| `cells` | Positive cell count or a positive relative abundance on the same scale within a tissue. For a cell-level matrix, count cells by tissue and type. |
| `nCPM` | Mean normalized RNA expression for the target across all cells of that type, including zeros. Use a linear scale. For multiple clusters use a cell-count-weighted mean. |
| `bulk_ppm` | Tissue-level protein abundance in ppm. Repeat the same value for every row of that tissue. RNA determines the relative distribution. The protein measurement sets the absolute scale. |
| `volume_um3` | Optional geometric cell volume in µm³. Without this column, the code looks up each tissue and cell type in [inputs/volumes.csv](inputs/volumes.csv). The wildcard `*` is a fallback. If supplying this column, fill every row. |
| `target` or `gene_name` | Optional gene symbol. When present, all rows must match the selected drug target. |

To test the format immediately, run

```bash
python run.py --drugs test_mab --expression examples/TEST1.csv
```

The folders `local/` and `results*/` are ignored by Git. Keep unpublished inputs there and check `git status` before sharing.

For your own EGFR data, copy [inputs/EGFR.csv](inputs/EGFR.csv) to `local/my_egfr.csv` (create `local/` first). Replace the cell counts and RNA values. Keep the original ppm columns if the aim is to change only RNA or composition. To use a single new tissue measurement, replace all three ppm columns with `bulk_ppm`. Then run

```bash
python run.py --drugs cetuximab --expression local/my_egfr.csv --dose 400 --out results/my_egfr
```

For three alternative inputs use `ppm_primary`, `ppm_lower` and `ppm_upper` as in the example. Select the corresponding column with `--scenario`. The bundled study uses the weighted median of detecting datasets, integrated abundance and weighted mean of detecting datasets, respectively. These method names do not imply an ordering. Cetuximab uses the corresponding stored accessibility for each scenario. Review these values when switching datasets.

### B. Measured copies per cell

Use [examples/copies.csv](examples/copies.csv) if you already have absolute receptor counts. The required fields are `tissue,cell_type,cells,copies_per_cell`. Cell volumes follow the same rule as above. Omit RNA and ppm columns.

```bash
python run.py --drugs test_mab --expression examples/copies.csv --dose 3
```

`copies_per_cell` gives total baseline receptor molecules per cell. The model derives concentration from cell volume and tissue fractions and then applies `F_ACCESS`. If the measurement already represents antibody-accessible copies, set `F_ACCESS = 1.0` in a separate drug block to avoid scaling twice. Use the default primary setting. Fluorescence intensity and log-transformed expression require conversion before they can be used as absolute counts.

**Coverage matters.** Cell volume shares are normalized over the rows supplied for each tissue. Leaving out a cell type reallocates its share. Organs with no input still exchange drug but have no target binding. This can change plasma PK, ranks and the Q75 thresholds. Use a partial panel for exploration and match tissue coverage for comparisons.

### Input checks

- Aggregate duplicate tissue–cell pairs. Use finite nonnegative expression and positive counts and volumes. Fill missing values explicitly. Zero expression is allowed.
- For unfamiliar cell labels, supply `volume_um3` or add a row to `inputs/volumes.csv`. The model multiplies geometric adipocyte volume by 4/177 for protein allocation. Supply geometric volumes before this correction.
- The study CSVs already contain the filtered cell groups. Custom CSVs are used as submitted. Tissues with protein ≤ 0.001 ppm, summed nCPM ≤ 0.0001, or no positive copies are excluded from binding. Include at least one target-positive tissue.
- An old `Final_<GENE>_Data.csv` can supply `tissue,cell_type,cells,nCPM,bulk_ppm`. Keep only one target and one scenario. The model recomputes the allocation from those inputs.

## Add an antibody or target

### Another antibody on an existing target

Copy the `[second_mab]` block in [drugs.toml](drugs.toml), give it a unique name such as `[my_antibody]` and keep `target = "EGFR"`. Replace the synthetic parameters and doses. Run `python run.py --drugs my_antibody`. Both antibodies can read the same expression file. Each block is independent, so check the receptor kinetics and accessibility for both.

### A new target and its antibody

1. Create `data/MYGENE.csv` in format A or B. Match the file name and the target symbol exactly. To try the workflow, copy `examples/TEST1.csv` to `data/MYGENE.csv`.
2. Append the following example to `drugs.toml`. Replace the example values before interpreting results.
3. Run `python run.py --drugs my_mab` for the dose grid, or `python run.py --drugs my_mab --dose 3 --repeat` for the repeat regimen.

```toml
[my_mab]
target = "MYGENE"
unit = "mg/kg"
doses = [0.1, 1, 3]
K_DEG = 0.6
K_INT = 0.9
F_ACCESS = 0.5
Kd = 2.5
K_ON = 20
CL_0 = 0.2
MW = 150000
LOADING_DOSE = 3
LOADING_INFUSION_H = 1.5
DOSE = 2
INFUSION_H = 0.5
INTERVAL_DAYS = 14
```

| Parameter | Meaning and unit |
|---|---|
| `unit`, `doses` | Use `mg`, `mg/kg` or `mg/m2` throughout a block. The reference human weighs 71 kg and is 170 cm tall. Body surface area is √(71 × 170 / 3600) m². |
| `K_DEG`, `K_INT` | Free receptor degradation and bound complex internalization, day⁻¹ |
| `F_ACCESS` | Fraction of total receptor accessible to the antibody, greater than zero and at most one. Optional `F_ACCESS_lower` and `F_ACCESS_upper` override this for those inputs. |
| `Kd`, `K_ON` | Dissociation constant in nM and association rate in nM⁻¹ day⁻¹. Multiply a rate in M⁻¹ s⁻¹ by 0.0000864 to convert. |
| `CL_0`, `MW` | Linear clearance in L/day and antibody molecular weight in g/mol |
| `LOADING_DOSE`, `LOADING_INFUSION_H` | Reference dose and infusion duration in hours. The dose is included in the grid even if omitted from `doses`. Zero hours gives a bolus. |
| `DOSE`, `INFUSION_H`, `INTERVAL_DAYS` | Maintenance dose, infusion hours and interval between dose starts in days. Infusions must not overlap. |

Patritumab–ERBB3 and emibetuzumab–MET parameters are included. Their expression tables are not bundled. Use the raw route above or supply `data/ERBB3.csv` and `data/MET.csv`, then run `python run.py --drugs patritumab emibetuzumab`. The generic map uses the same layout as the main study. The `test_mab` and `second_mab` blocks are synthetic demonstrations.

## Read the results

[model.py](model.py) allocates receptor and integrates the PBPK–TMDD equations. [plot.py](plot.py) draws the split-axis map adapted from the revised Figure 4 notebook cell. [run.py](run.py) selects the experiment and writes the results.

For RNA input, each volume share is proportional to cell count × effective cell volume. Local target abundance equals the tissue concentration times the cell-type RNA value divided by the volume-weighted mean RNA. The volume-weighted local concentrations recover the tissue total. The conversion from ppm uses a mean protein mass of 50,000 g/mol. The antibody mass comes from `MW`.

- `baseline_copies` and `R0_ISF_nM` are accessible receptor per cell and its ISF-equivalent concentration after applying `F_ACCESS`.
- `peak_bound_pct` uses the initial accessible tissue receptor pool as the denominator. `hit_peak` multiplies the peak bound fraction by accessible copies per cell.
- `burden_nmol_day` integrates the bound fraction over time and multiplies by `R0_ISF_nM`, the cellular volume share and tissue ISF volume in litres. The static comparator uses full binding to the initial accessible pool throughout the window.
- Ranks start at 1, with ties sharing the best rank. Each condition uses its own inclusive 75th percentiles across all eligible compartments. Q1 is high on both axes, Q2 high hit only, Q3 low on both, and Q4 high burden only. Static agreement is the fraction assigned to the same quadrant by both methods.
- The study plot displays burden ≥ 0.001 nmol·day and hit ≥ 20 receptors per cell. For low-signal runs, display minima can decrease to keep the split visible. Log axes omit zero values. Plot filtering never changes the ranks or cutoffs. Check the CSV for every cell, including any label omitted in crowded areas.
- Plasma Cmax and AUC₀–T use the simulated window. For the built-in study pairs, full single-dose runs also report clinical AAFE using [inputs/clinical.csv](inputs/clinical.csv), the study-specific sampling cutoff and terminal extrapolation from a separate 30-day simulation. AAFE is the exponential of the mean absolute log prediction-to-observation ratio. The code uses stored parameters without refitting. Clinical comparisons are skipped for custom inputs, processed tables, v5, single-condition overrides and repeat dosing.

## Data and scope

The two study input CSVs retain the filtered HPA v26 counts and RNA values and three PaxDb v6.1 tissue anchors from archived study allocation tables. Clinical summaries come from the saved Tan 2006, Fracasso 2007 and Tokuda 1999 study inputs. Cell volumes and tissue transport values are condensed from the original model. Flow, lymph and PS in `inputs/tissues.csv` are in L/day. Source data retain their original terms. See the manuscript for parameter sources and assumptions.

This repository covers raw HPA and PaxDb preparation, allocation, IV simulation, the burden–hit map and selected numerical results. Parameter fitting, IHC, DVP, Monte Carlo analyses and other manuscript figures are outside this compact workflow. The code is released under the [MIT license](LICENSE).
