Title: Data and code for 'Committed and irreversible humid heat stress risk in China despite carbon dioxide removal'

Authors: Jiayi Mu
Update: Apr 24, 2026

Description:
This package contains the code used to generate the main results presented in the following paper:

Committed and irreversible humid heat stress risk in China despite carbon dioxide removal
Submitted to the Communications Earth & Environment

The code is provided to support reproducibility and further research. It includes all necessary scripts to reproduce the figures, tables, and/or main numerical results reported in the paper.

Contents:
- cal_heat_metric.py : [Calculate heat metrics used in this article, including simplified wet bulb globe temperature (WBGT), wet bulb temperature (Tw), and the heat index (HI).]
- [metrics_in_framework.py] : [Calculate relevant metrics for the improved methodology of hysteresis and reversibility assessment.]
- [MSE_diagnose.py] : [Calculate terms in the moist static energy equation.]
- [CDRMIP dataset] : [Contains essential variables from the four models (CNRM-ESM2-1, GFDL-ESM4, MIROC-ES2L, NorESM2-LM).]
- [Supplementary dataset] : [Contains supplemented data from the four models in the Supporting Information.]

Requirements:
- [Python 3.9+]
- [numpy 1.24.3, xarray 2024.7.0, pandas 2.3.3, matplotlib 3.5.2, geopandas 0.14.4, scipy 1.10.1, regionmask 0.12.1, ...]

Instructions:
Please note that this code package contains the raw CMIP6 data and methodological implementations only. To reproduce the calculations, users need to download the requisite data from the specified sources. The gridded annual population projection for China under shared socioeconomic pathways is obtained from https://springernature.figshare.com/collections/_/4605713.
