# Code supporting "Human-caused sea level rise drives 21st-century worldwide water level extremes" by Gilford et al. (2026, Science Advances)

<p align="center">
<img src="figures/Fig_1A_eg.png" alt="" width="720" height="480">
</p>

This repository is the Python code base for "Human-caused sea level rise drives 21st-century worldwide water level extremes" by Gilford et al. (2026), published in *[Science Advances](https://www.science.org/doi/10.1126/sciadv.adz3595)*.

Project abstract:

> The rate and impacts of sea level rise vary considerably around the world, but the contribution of human-caused climate change to increases in local and regional flood risks has not yet been systematically explored. Because such information is critical to local decision making, legal proceedings, and loss and damage determinations, we quantify human-caused climate change’s contributions to sea level rise at worldwide locations using budget-based and semiempirical model methods. Results show that human-caused sea level rise is quantifiable at 97% of 519 tide gauge sites and is responsible for 58% (44 to 65%) of the observed daily extreme water level exceedances over 2000–2018. On average, human-caused sea level rise has caused a near-tripling in the number of days with attributable exceedances since the 1970s.


If you have any questions, comments, or feedback on this work or code, please [contact Daniel Gilford](mailto:dgilford@climatecentral.org) or open an [Issue](https://github.com/climatecentral/aslr/issues) in the repository.

## Citation

If you use any part of this work, please cite this repository, Gilford et al. (2026), and include a link.

> Gilford, D. M., Lin, Y., Dahl, K., Pershing, A., Kopp, R. E., & Strauss, B. (2026). Human-caused sea level rise drives 21st-century worldwide water level extremes. _Science Advances_, _12_, eadz3595. https://doi.org/10.1126/sciadv.adz3595

The latest software release is available at:
[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.18010948-blue)](https://doi.org/10.5281/zenodo.18010948)

## Data Availability

* Observed Modern Global Mean Temperatures---[HadCRUT5](https://www.metoffice.gov.uk/hadobs/hadcrut5/) (version _HadCRUT5.5.0.2.0_)
* Observed Common Era Global Mean Temperatures---[PAGES2k](https://www.nature.com/articles/sdata201788) (available [here](https://springernature.figshare.com/collections/A_global_multiproxy_database_for_temperature_reconstructions_of_the_Common_Era/3285353))
* Simulated Global Mean Temperatures---[Google Cloud CMIP6 data](https://gallery.pangeo.io/repos/pangeo-gallery/cmip6/intake_ESM_example.html) (38 paired+unpaired model simulations)
* Gridded Sea Level Budget---[Frederikse et al. (2020; F20)](https://www.nature.com/articles/s41586-020-2591-3)
* Literature-derived Attributable Fractions based in part on:
  * Antarctic Ice Sheet (AIS)---[SROCC Report, sections 3.3.1.6 and 4.2.2.5](https://www.ipcc.ch/srocc/)
  * Greenland Ice Sheet (GrIS)---[Trusel et al. (2018)](https://www.nature.com/articles/s41586-018-0752-4)
  * Mountain Glaciers---[Roe et al. (2021)](https://tc.copernicus.org/articles/15/1889/2021/)
  * Global Mean Thermosteric/Thermal Expansion---[Marcos et al. (2014)](https://agupubs.onlinelibrary.wiley.com/doi/full/10.1002/2014GL059766), [Slangen et al. (2014)](https://agupubs.onlinelibrary.wiley.com/doi/full/10.1002/2014gl061356), and [Tokarska et al. (2019)](https://iopscience.iop.org/article/10.1088/1748-9326/ab23c1)
* Tide Gauge Water Levels---[Global Extreme Sea Level Analysis (GESLA; version 3)](https://gesla787883612.wordpress.com/)
* Vertical Land Motion---[Hammond et al. (2021)](https://agupubs.onlinelibrary.wiley.com/doi/10.1029/2021JB022355)

Analysis output data files are available at [![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.15446540-blue)](https://doi.org/10.5281/zenodo.15446540), and from [the author](mailto:dgilford@climatecentral.org) upon reasonable request.

## Getting Started

### Key Analysis Code Dependencies

* [cartopy](https://scitools.org.uk/cartopy/docs/latest/)
* [haversine](https://pypi.org/project/haversine/)
* [intake](https://intake.readthedocs.io/en/latest/)
* [joblib](https://joblib.readthedocs.io/en/stable/)
* [matplotlib](https://matplotlib.org/stable/)
* [netCDF4](https://unidata.github.io/netcdf4-python/)
* [numba](https://numba.pydata.org/)
* [numpy](https://numpy.org/doc/stable/index.html)
* [pandas](https://pandas.pydata.org/)
* [PyEMD](https://pypi.org/project/PyEMD/)
* [scipy](https://scipy.org/)
* [seaborn](https://seaborn.pydata.org/)
* [shapely](https://shapely.readthedocs.io/en/stable/)
* [tqdm](https://tqdm.github.io/)
* [xarray](https://docs.xarray.dev/en/stable/)

The notebooks also import the `gesla` reader module (`GeslaDataset/gesla.py`), which ships with the GESLA version 3 download (see [Data Availability](#data-availability)) rather than as an installable package.

## File Descriptions

### Notebooks

* **[00_cmip6_gmat.ipynb](./00_cmip6_gmat.ipynb)** — Loads and analyzes CMIP6 global mean temperature (GMT) time series used as forcing and context for the study
* **[01_SEmodel_create_temperature_forcing.ipynb](./01_SEmodel_create_temperature_forcing.ipynb)** — Generates GMT-forcing time series and related inputs required by the semi-empirical model
* **[02_SEmodel_run_analysis.ipynb](./02_SEmodel_run_analysis.ipynb)** — Runs the SE model across scenarios/ensembles and performs core analysis on outputs
* **[03_reorganize_F20_data.ipynb](./03_reorganize_F20_data.ipynb)** — Reorganizes and standardizes the F20 dataset into the repository’s expected format for downstream processing
* **[04_GESLAstations_qc_and_matchvlm.ipynb](./04_GESLAstations_qc_and_matchvlm.ipynb)** — Performs quality control on GESLA station records and matches station records with vertical land motion (VLM) data
* **[05_literature_attributable_fractions.ipynb](./05_literature_attributable_fractions.ipynb)** — Gathers, computes, and outputs literature-based attributable fractions for sea-level changes and compares them to model results
* **[06a_regrid_ASLR_to_GESLAstations.ipynb](./06a_regrid_ASLR_to_GESLAstations.ipynb)** — Regrids ASLR model outputs onto GESLA tide gauge station locations for direct comparison
* **[06b_regrid_F20_to_GESLAstations.ipynb](./06b_regrid_F20_to_GESLAstations.ipynb)** — Regrids the F20 dataset onto GESLA tide gauge station locations for direct comparison
* **[07a_regional_steric_analysis.ipynb](./07a_regional_steric_analysis.ipynb)** — Analyzes regional steric sea-level changes and their spatial patterns
* **[07b_regional_steric_attribution.ipynb](./07b_regional_steric_attribution.ipynb)** — Attributes regional steric changes and outputs results
* **[08_GESLA_trends_and_budget_closure.ipynb](./08_GESLA_trends_and_budget_closure.ipynb)** — Computes trends from GESLA data and assesses sea-level budget closure across tide gauge stations
* **[09_SEmodel_apply_spatial_fingerprint.ipynb](./09_SEmodel_apply_spatial_fingerprint.ipynb)** — Applies spatial fingerprints from the SE model to station data to attribute the pattern of local changes
* **[10_define_ewl_thresholds.ipynb](./10_define_ewl_thresholds.ipynb)** — Defines extreme water level (EWL) thresholds used to identify extreme events in the study
* **[11_calculate_ewl_exceedances.ipynb](./11_calculate_ewl_exceedances.ipynb)** — Calculates exceedances of EWL thresholds at stations
* **[12_aggregate_exceedances.ipynb](./12_aggregate_exceedances.ipynb)** — Computes attributable differences between exceedance counts with and without ASLR at budget-closed stations, and aggregates them into decadal bins
* **[13_plot_study_results.ipynb](./13_plot_study_results.ipynb)** — Produces the study’s figures and summary visualizations for results and publication

### Function Modules

* **[SE_model](./SE_model.py)** - Core Python implementation of the sea-level semi-empirical (SE) model used by the notebooks to simulate sea-level responses to GMT 
* **[utilities](./utilities.py)** - Collection of helper functions for data I/O, processing, regridding, and plotting used across the notebooks

### Figures:

#### Main Text Figures:
- **Fig. 1[A](figures/Fig_1A.pdf)+[B](figures/Fig_1B.pdf).** Worldwide maps showing (A) central-scenario budget-based attributable sea level rise since 1900 and (B) the fraction of total budgeted rise that is attributable at each gridded/tide-gauge location.
- **Fig. 2[A](figures/Fig_2A.pdf)+[B](figures/Fig_2B.pdf)+[C](figures/Fig_2C.pdf)+[D](figures/Fig_2D.pdf)+[E](figures/Fig_2E.pdf).** Global maps showing the percentage contribution of each component (thermosteric, mountain glaciers, Greenland, Antarctic ice sheets, and regional steric residual) to total budget-based attributable sea level rise since 1900.
- **Fig. 3[A](figures/Fig_3A.pdf)+[B](figures/Fig_3B.pdf)+[C](figures/Fig_3C.pdf)+[D](figures/Fig_3D.pdf).** Bar charts aggregating extreme water-level exceedances across tide gauges by year/decade, splitting counts and percentages into attributable versus non-attributable exceedances under budget-based and semi-empirical counterfactuals.
- **Fig. 4[A](figures/Fig_4A.pdf)+[B](figures/Fig_4B.pdf)+[C](figures/Fig_4C.pdf).** Maps summarizing where human-caused sea level rise added EWL exceedance days in 2000–2018, what share of observed exceedances was attributable, and how attributable exceedances increased relative to 1970–1989.

#### Supplementary Figures:
- **Fig. [S1](figures/Fig_S1.pdf).** Time series of global mean temperature anomalies showing the observed/reconstructed forcings and the Stable and CMIP6 natural-forcing counterfactuals used to drive semi-empirical sea-level simulations.
- **Fig. [S2](figures/Fig_S2.pdf).** Semi-empirical model outputs of historical and counterfactual global mean sea level rise and their differences, quantifying attributable sea level rise distributions for Stable and CMIP6 scenarios.
- **Fig. S3[A](figures/Fig_S3A.pdf)+[B](figures/Fig_S3B.pdf).** Global time series comparing budget-based and semi-empirical global mean sea level and ASLR across scenarios and show the component breakdown for the high budget-based ASLR case.
- **Fig. S4[A](figures/Fig_S4A.pdf)+[B](figures/Fig_S4B.pdf)+[C](figures/Fig_S4C.pdf)+[D](figures/Fig_S4D.pdf)+[E](figures/Fig_S4E.pdf)+[F](figures/Fig_S4F.pdf).** At Charleston, SC, panels combine local ASLR components and totals with observed and attributable EWL exceedances (annual and decadal) under budget-based and semi-empirical counterfactuals.
- **Fig. S5[A](figures/Fig_S5A.pdf)+[B](figures/Fig_S5B.pdf)+[C](figures/Fig_S5C.pdf)+[D](figures/Fig_S5D.pdf)+[E](figures/Fig_S5E.pdf)+[F](figures/Fig_S5F.pdf).** As in Fig. S4, but for Cape Town
- **Fig. S6[A](figures/Fig_S6A.pdf)+[B](figures/Fig_S6B.pdf)+[C](figures/Fig_S6C.pdf)+[D](figures/Fig_S6D.pdf)+[E](figures/Fig_S6E.pdf)+[F](figures/Fig_S6F.pdf).** As in Fig. S4, but for Taranaki, New Zealand
- **Fig. S7[A](figures/Fig_S7A.pdf)+[B](figures/Fig_S7B.pdf)+[C](figures/Fig_S7C.pdf)+[D](figures/Fig_S7D.pdf)+[E](figures/Fig_S7E.pdf)+[F](figures/Fig_S7F.pdf).** As in Fig. S4, but for Hong Kong
- **Fig. S8[A](figures/Fig_S8A.pdf)+[B](figures/Fig_S8B.pdf)+[C](figures/Fig_S8C.pdf)+[D](figures/Fig_S8D.pdf)+[E](figures/Fig_S8E.pdf)+[F](figures/Fig_S8F.pdf).** As in Fig. S4, but for Sitka, Alaska
- **Fig. [S9](figures/Fig_S9.pdf).** Probability density functions across GESLA stations comparing observed sea-level trends with budget trends and budget trends corrected for vertical land motion, over the satellite era.
- **Fig. [S10](figures/Fig_S10.pdf).** Thermosteric attributable sea level rise since 1900 from low/central/high budget counterfactuals compared against the Liu et al. 2024 thermosteric attribution estimate.
- **Fig. [S11](figures/Fig_S11.pdf).** A global map showing the total change in the regional steric (ocean residual) sea-level term over 1957–2018.

## Authors

### Code Development and Lead Author
* **Daniel M. Gilford, PhD** - [GitHub](https://github.com/dgilford), [Linktree](https://linktr.ee/dgilford)

### Study CRediT (Contributor Roles Taxonomy)
_Daniel M. Gilford (DMG), Yucheng Lin (YL), Kristina Dahl (KD), Andrew Pershing (AP), Robert E. Kopp (REK), Benjamin Strauss (BS)_
* Conceptualization: BS, DMG, KD, REK, YL
* Methodology: AP, BS, DMG, KD, REK, YL
* Software: DMG, YL
* Validation: DMG, YL
* Formal analysis: DMG, YL
* Investigation: DMG, YL
* Data curation: DMG, YL
* Writing – original draft: DMG
* Writing – review and editing: AP, BS, DMG, KD, REK, YL
* Visualization: DMG, YL
* Supervision: AP, BS, KD
* Project administration: BS, KD
* Funding acquisition: AP, BS, REK

## License

This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.

## Acknowledgments

Funding from the Bezos Earth Fund, NSF Grant ICER-1663807, and NASA Grant 80NSSC17K0698.

## AI Transparency

Code and documentation updates made after release v1.0.1 (2025-12-22) were developed with assistance from [Claude Code](https://claude.com/claude-code). The analysis supporting the published article corresponds to v1.0.1 and earlier, and was written without AI coding assistance. All AI-assisted changes were reviewed by the authors, who remain responsible for the contents of this repository.









