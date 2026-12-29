# Molecular heterogeneity in ME/CFS

Python and R code for studying how molecular profiles vary **between people** and **across visits within a person**. The analyses treat plasma metabolites, plasma cell-free RNA and immune-cell transcriptomes as distinct measurement spaces. The two RNA resources have overlapping donors. They are analysed separately. No individual crosswalk to the metabolomics cohort is assumed.

| What you want to do | Start here | Inputs |
| --- | --- | --- |
| Test the calculations on simulated values | [Geometry example](examples/synthetic.py) and [weight checks](examples/weight_checks.py) | Python packages only |
| Analyse your own feature matrix | [CSV interface](scripts/apply_csv.py) | Baseline features, groups, block definitions and optional follow-up |
| Rebuild the 18 current graphics | [Current renderer](render_current.py) | D138_Figure_Code.zip |
| Inspect the paired and longitudinal analyses | [Repeated measurements](longitudinal) | D139 and D140 prerequisites below |
| Regenerate the earlier figures and numerical tables | [Reproduction script](reproduce.py) | Two separate aggregate archives |
| Verify results from processed cohort inputs | [Staging](scripts/stage_inputs.py) and [verification](scripts/verify_cohort.py) | Local input map, original companion and authorised inputs |
| Inspect the analyses and sensitivity checks | [Applications](applications) and [robustness](robustness) | Cohort-specific prerequisites below |

## Download tables and analysis files

[Release v1.0.0](https://github.com/mlacasa/mecfs-molecular-heterogeneity/releases/tag/v1.0.0) provides the two workbooks, six archives and SHA-256 checksums. The source tree contains only code and this README. Download the files below separately from the source tree.

| File | Contents |
| --- | --- |
| [Supplementary_Tables.xlsx](https://github.com/mlacasa/mecfs-molecular-heterogeneity/releases/download/v1.0.0/Supplementary_Tables.xlsx) | Tables S1–S28 and supporting worksheets. The Supplement map identifies the sheets for S23–S28. |
| [Longitudinal_Tables.xlsx](https://github.com/mlacasa/mecfs-molecular-heterogeneity/releases/download/v1.0.0/Longitudinal_Tables.xlsx) | Tables S30–S54. Use S44 for the current results. S44old preserves the earlier estimates. |
| [D138_Figure_Code.zip](https://github.com/mlacasa/mecfs-molecular-heterogeneity/releases/download/v1.0.0/D138_Figure_Code.zip) | Start here for all 18 graphics. Includes aggregate inputs and Python scripts. |
| [D138_Analysis_Companion.zip](https://github.com/mlacasa/mecfs-molecular-heterogeneity/releases/download/v1.0.0/D138_Analysis_Companion.zip) | Core analysis workflows, numerical checks and workbook assembly. |
| [D138_Robustness_Reproducibility.zip](https://github.com/mlacasa/mecfs-molecular-heterogeneity/releases/download/v1.0.0/D138_Robustness_Reproducibility.zip) | Sensitivity analyses A1–A5, settings, aggregate results and resampling summaries. |
| [Supplementary_Data_and_Provenance.zip](https://github.com/mlacasa/mecfs-molecular-heterogeneity/releases/download/v1.0.0/Supplementary_Data_and_Provenance.zip) | Source definitions, feature dictionaries and aggregate results. |
| [D139_Analysis.zip](https://github.com/mlacasa/mecfs-molecular-heterogeneity/releases/download/v1.0.0/D139_Analysis.zip) | Repeated profiles, paired exercise tests and cross-modal comparisons. |
| [D140_Analysis.zip](https://github.com/mlacasa/mecfs-molecular-heterogeneity/releases/download/v1.0.0/D140_Analysis.zip) | Updated S44 and paired analyses in S50–S54. |

Table S29 is presented in the separate supplementary methods document. The current figure archive takes precedence over historical numbering in the two earlier D138 workflows. The public versions of these two historical archives exclude rendered figures and execution logs. The scripts and numerical inputs are unchanged.

The first example runs without any study files, network access or credentials once the dependencies are installed. Never post personal data, clinical records, access credentials or private paths in an issue.

## Quick start

Use a fresh Python 3.12 virtual environment. From the repository root, install the packages and run the checks below. Keep Python assertions enabled. Use a new output directory for each run.

~~~sh
python -m pip install numpy==2.5.4 pandas==3.1.1 scipy==1.18.1 scikit-learn==1.9.1 matplotlib==3.11.2 pillow==13.0.0 threadpoolctl==3.8.0 openpyxl==3.1.5
python -B -m examples.synthetic
python -B -m examples.weight_checks
~~~

The synthetic example checks the RMS identity, chemical attribution, radial and angular decomposition, visit pairing, tied neighbours and partial ranks. The weight checks include correlated blocks and zero dispersion. Expected synthetic RMS ratios rounded to three decimals are 1.057 and 1.050. These examples test the implementation and make no clinical claims.

## Reproduce the current 18 graphics

The [Python drawing sources](figure_code) cover five main figures, twelve supplementary figures and the graphical abstract. The quantitative panels use archived aggregates. Diagram layouts are specified in code. Download the aggregate inputs from the release above.

Use the Python 3.12 environment above and put the unmodified supplementary archive `D138_Figure_Code.zip` outside the checkout. Run this command from the repository root with a new output directory.

~~~sh
python -B render_current.py /path/to/D138_Figure_Code.zip /path/to/new-figures
~~~

The launcher verifies the archive checksum, stages the plotting scripts from this checkout alongside their inputs, checks the script versions and renders the PDFs offline. Append `--check-only` for an integrity check. Rendering uses the archived results and does not start statistical analyses.

* [Main layouts](figure_code/extension/plates.py) draw Figures 1, 4 and 5 and the graphical abstract. Figure 4B uses both pre-exercise samples. Panels C and D require both acute response vectors. C shows the median within-person cosine. D compares mean cosines within and between participants using `ger_identity.csv` (S50).
* [System contrasts](figure_code/scripts/render_systems_v014.py) and [chemical attribution](figure_code/scripts/chemical_figure.py) supply Figures 2 and 3. [Output mapping](figure_code/make_figures.py) identifies the final filenames for all panels, including supplementary Figures S1 to S12.

## Longitudinal analyses

* [D139](longitudinal/D139) supplies the initial analyses of repeated profiles, exercise responses and matched assays in BioMapAI and [Germain et al.](https://insight.jci.org/articles/view/157621). The corresponding inputs and protocols are documented in `D139_Analysis.zip`.
* [D140](longitudinal/D140) supplies the revised neighbour comparisons (S44) and paired checks (S50 to S54). The initial neighbour estimates are retained as S44old. See `D140_Analysis.zip` for dependencies and checksums.

These source files are provided for inspection. Each longitudinal runner also needs its own archive manifests and authorised input workspace. Follow the README in each matching archive, with D139 preceding D140. No individual data are needed to draw the figures.

## Apply the geometry to a new dataset

~~~sh
python -B scripts/apply_csv.py baseline.csv blocks.csv groups.csv ../new-results --followup visit2.csv
~~~

* The first column of baseline and follow-up is a unique donor identifier. Use the same feature names, finite numeric values and consistent measurement units. The follow-up can be a subset of baseline donors. Omit the option for a single visit.
* The block map contains columns `feature` and `block` with exactly one assignment per feature. The group file contains donor identifiers in column one and a `group` column coded `P` or `C`. Include at least two people per group.
* The [geometry module](geometry/__init__.py) standardises eligible features at pooled baseline, fits PCA separately within blocks and retains at least 80% of the total variance in each block. Follow-up uses the baseline projection. Inspect feature eligibility before interpretation.
* `systems.csv` contains within-group root-mean-square pairwise distances, ratios and, where possible, the fraction of same-group comparisons in which the person's own follow-up is closer than another person's. Ties count one half. Comparisons sharing a donor are dependent.
* `attribution.csv` partitions the patient-minus-control difference in squared RMS by reconstructed feature. A contribution measures dispersion. It does not measure a concentration change or metabolic flux. The [weight calculation](geometry/block_weights.py) gives the share of total squared dispersion in controls.

## Earlier figure set and numerical tables

Place the unmodified release files `D138_Analysis_Companion.zip` and `D138_Robustness_Reproducibility.zip` side by side in an external directory. Replace the paths below with local paths. The script checks both SHA-256 digests before staging the aggregate inputs in a temporary directory. It executes code from this checkout. It does not run code from the ZIPs or start a new bootstrap.

~~~sh
python -B reproduce.py /path/to/archives /path/to/new-results
~~~

Use `--tables-only` to skip plotting. Use `--excel-python /path/to/python` to select a separate interpreter with openpyxl. The tested run used Python 3.12 for analysis and plotting and Python 3.14 with openpyxl 3.1.5 for workbook assembly. Fonts and PDF metadata can vary by platform.

The script checks 244 aggregate values and compares six regenerated CSVs to archived references. It assembles the 88-sheet workbook from earlier workbooks, numerical summaries and saved draws. The four formatted tables have additional layout and annotations outside this repository. Historical CSV names T1, T2 and T3 correspond to study design, dispersion sensitivity and functional analyses. S20 supplies the dimensionality table.

| Output | Source |
| --- | --- |
| Figures 1 and 2, design and system contrasts | [Framework](scripts/figure1_methodological_framework.py), [system panels](scripts/render_systems_v014.py) |
| Figures 3 and 4, attribution and persistence | [Chemistry](scripts/chemical_figure.py), [follow-up](scripts/persistence_figure.py) |
| Figures 5 to 7, cross-modal correspondence, aerobic capacity and biochemical context | [Modalities](scripts/figuras.py), [direction](scripts/results_figure_6.py), [schematics](scripts/schematics.py) |
| S1 and S2, radius and direction screen | [Radius](scripts/figuras.py), [screen](scripts/screen.py) |
| S3 and S4, chemical representations and donor resampling | [BioMapAI](robustness/A1_A2_BioMapAI/bio_combined.py), [cfRNA](robustness/A2_Gardella/code/figure.py) |
| S5, covariate adjustment | [Adjusted contrasts](robustness/A3_BioMapAI/scripts/figure.py) |
| S6 and S7, selection and prediction | [Calibration](robustness/A4_A5_Gardella/scripts/combined_A4.py), [prediction](robustness/A4_A5_Gardella/scripts/gardella_figures.py) |
| Graphical abstract | [Summary renderer](scripts/render_graphical_abstract.py) |
| Numerical tables and checks | [Base tables](scripts/tables.py), [weights and dimensions](scripts/derive_block_tables.py), [checks](scripts/check_article.py), [workbooks](workbooks) |

The seven main PDF filenames in display order start with `FigM`, then `Fig1` through `Fig6` for compatibility with the archived figure scripts. The remaining plots start with `SFig1` through `SFig7` and `Graphical_Abstract`. Schematic annotations are specified in source. Regeneration of the displays verifies the aggregate-to-output path only.

## Sources and cohort verification

| Resource | Required source material |
| --- | --- |
| [BioMapAI](https://github.com/ohlab/BioMapAI/tree/dd6ac30f3cb08b4d85eace7be0b28a37febb7c1b) | Processed plasma QC panel, Omics_Dataset.zip, metadata and the [clinical supplement](https://pmc.ncbi.nlm.nih.gov/articles/PMC12416096/). The [input audit](applications/upstream/xiong) constructs the visit-linked inputs. |
| [GSE293840](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE293840) | Plasma cfRNA counts, TMM-derived Hallmark scores and cohort annotations. The [historical exercise metadata](https://github.com/aegardella/cfRNA_MECFS/tree/cc2f624e49e2968b6e5d9bba3f7278ed71afa7c9) and the [ordinal version](https://github.com/aegardella/cfRNA_MECFS/tree/31796312ca6fcd7422c8c4894346d3caa741c2fb) are different releases. Follow provider permissions for each version. |
| [GSE214283](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE214283) | Donor-linked PBMC data, cell masks, pseudobulk scores, the tie-averaged ssGSEA branch and matching [Hallmark annotations](https://www.gsea-msigdb.org/gsea/msigdb/). |

For the processed-input checks, extract the Analysis Companion outside the checkout. Read `baseline/config/input_contract.json`. For one cohort, create a private JSON object mapping each exact `file` name to its authorised local path. Set `D138_BASELINE_AGGREGATES` to the absolute path of the companion's `baseline/aggregates` directory. Its sibling `applications` folder provides the Hallmark mapping. For example, in a POSIX shell:

~~~sh
export D138_BASELINE_AGGREGATES=/path/to/companion/baseline/aggregates
python -B scripts/stage_inputs.py gardella /path/to/local-map.json /path/to/new-stage --baseline /path/to/companion/baseline
python -B scripts/verify_cohort.py gardella /path/to/new-stage
~~~

For PowerShell set `$env:D138_BASELINE_AGGREGATES` to the corresponding absolute path. Repeat with `vu` and `xiong`, each with its own map and fresh private directory. The staging helper verifies the input digests. The checks cover 9 dispersion ratios in cfRNA, 45 ratios and 10 follow-up fractions in PBMCs, and 11 ratios, 22 follow-up fractions and 41 reconstructed contributions in plasma.

## Full analysis paths

These are research workflows with additional input contracts. The processed-input checks above start from existing scores and processed chemistry. A fresh end-to-end reconstruction from the original deposits has not been independently established.

* [Upstream](applications/upstream) contains the Python and R preparation code and shared provenance helpers. For historical project runs, preserve the `04_scripts` layout by combining the shared helpers and the appropriate cohort tree in the private project workspace. These scripts require the original run manifests, environment records and branch approval files. Additional dependencies include h5py, psutil, statsmodels, edgeR, DESeq2, rhdf5, GSVA, BiocParallel, matrixStats and jsonlite.
* Each of [gardella](applications/gardella), [vu](applications/vu) and [xiong](applications/xiong) contains the cohort-specific loader, models and sensitivity checks. Under a staged root, a fresh `runs/RUN/results` directory and `runs/RUN/run.json` with the corresponding `dataset` value (`GSE293840`, `GSE214283` or `BioMapAI`) define the run layout. Run `run.py`, `diagnostics.py`, `followup.py` and `influence.py` in order, giving each the run directory as its argument. Full clinical analyses require the original supplement and visit keys. Historical verification scripts additionally read run records.
* [Chemical attribution](applications/chemical_attribution) uses the parent geometry results. The [direction screen](applications/peak_direction), [metabolic PC1](applications/metabolic_pc1), [radius](applications/peak_radius) and [release comparisons](applications/peak_versions) use separately authorised physiology inputs and fixed axes. See `baseline/config/physiology_sources.json` for the expected revisions. [Aggregate export](scripts/export_aggregates.py) accepts a JSON map of the eight run keys in `baseline/docs/source_runs.csv` to their results directories.
* For full sensitivity reruns, use a fresh working copy of the external robustness archive with the corresponding sources from [robustness](robustness) and the original settings and seed records. Retain the original archive for reference. A1/A2 require `D138_BIO_INPUTS`, `D138_D137_RUN`, `D138_ROOT` and the baseline aggregates. The sequence is `bio_recover300.py`, `bio_resample.py` with phases `a1`, `pilot`, `main`, then `bio_report.py` and `bio_supplement.py`. The cfRNA A2 bootstrap has its own source register. A3 uses `analysis.py`, `intervals.py` and `validation.py` with the private scratch root and `config/a3.json`. A4/A5 require the registered upstream files and the two direction tables. Run `run_gardella.py` with phases `perm`, `models`, `cv` and `figures`, followed by `wild_sensitivity.py` and `finish_gardella.py`. The archive documents the arguments, checkpoint rules and dependencies. These refits are separate from `reproduce.py`.

## Attribution and reuse

Cite the original data providers and software dependencies for their contributions. Record the commit identifier, input revisions and environment when describing a run. External datasets, annotations and third-party software retain their own terms. No participant-level records or permission to redistribute them are provided.
