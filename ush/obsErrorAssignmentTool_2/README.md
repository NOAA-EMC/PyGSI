### November 2026
### Tomoya Urata
# Python Tool for Observation Error Estimation: updated version for all-sky over land

## Overview
This tool automates the estimation and validation of observation error parameters directly from NetCDF diagnostic files.
It consists of a shell script run_error_model_estimate.sh, which invokes three Python scripts:

- scripts/plot_2dhist.py
- scripts/estimate_err_model.py
- scripts/plot_norm_hist.py

to perform the following tasks:

1. Compute cloud proxy values:
   - CE (Cloud Effect, e.g., CE03 using reference channel i = 3):

         CE03 = 0.5 * ( | tb_obs(i) - tsim_clr(i) | + | tsim_all(i) - tsim_clr(i) | )

   - SI (Scattering Index, e.g., SI0115 using reference channels i = 1 and j = 15):

         SI0115 = 0.5 * ( | (tb_obs(i) - tb_obs(j)) - (tsim_clr(i) - tsim_clr(j)) | + | (tsim_all(i) - tsim_all(j)) - (tsim_clr(i) - tsim_clr(j)) | )

   - clw (Mean Cloud Liquid Water):

         clw = 0.5 * (clw_obs + clw_guess)

   and binned standard deviations of first guess departures (O-B).

2. Generate three types of diagnostic and validation plots:
   - 2D frequency histograms of raw O-B as a function of cloud proxy (plot_2dhist.py)
   - O-B std and observation counts with the fitted observation error model (estimate_err_model.py)
   - Probability density histograms of normalized O-B comparing the original (constant) and the new (dynamic) error model (plot_norm_hist.py)

3. Output error parameters (cclr, ccld, tnoise, and tnoise_cld) in ASCII files for the designated surface type.

## Error Model Estimation Methodology
In scripts/estimate_err_model.py, the dynamic observation error e(x) as a function of cloud proxy x is modeled as a three-segment linear ramp:
- e(x) = tnoise (for x <= cclr)
- e(x) = tnoise + (tnoise_cld - tnoise) * (x - cclr) / (ccld - cclr) (for cclr < x < ccld)
- e(x) = tnoise_cld (for x >= ccld)

The four model parameters (cclr, ccld, tnoise, and tnoise_cld) are estimated through the following steps:

1. Data Filtering and Binning:
   - Filters observations by surface fraction and removes invalid values (proxy >= 1000 or |O-B| > 200 K).
   - Unadjusted O-B is used by default (use -b or --bc for bias-corrected O-B).
   - Divides the proxy range into 100 bins, computing the sample count N_j and O-B std sigma_j in each bin.
   - Only bins with N_j >= 10 are used for model fitting.
   - Applies a 3-point moving average and excludes unstable high-proxy tails.

2. Clear-Sky Error (tnoise) and Breakpoint (cclr) Determination:
   - Sets tnoise = max(y1, sigma_0), where y1 is the initial clear-sky error (fix/errinfo.txt) and sigma_0 is the O-B std in the lowest bin.
   - Defines the clear-sky breakpoint cclr where tnoise and the smoothed standard deviation meet.

3. Cloudy Breakpoint (ccld) and Gradient (tnoise_cld) Estimation:
   - Iterates over candidate cclds, optimizing the gradient (which determines tnoise_cld) using the Nelder-Mead algorithm by minimizing the sample-weighted cost function:

         J = sum_j [ sqrt(N_j) * w_j * (sigma_j - e(x_j))^2 ]

     - Applies an asymmetric penalty w_j (= 1000 when sigma_j > e(x_j), and = 1 otherwise) to estimate the fitted model conservatively.
     - The top 5% largest positive residuals are excluded from this penalty to maintain robustness against isolated noisy bins.
   - The parameter set yielding the minimum cost J is selected.

## Usage
Before running the script, parameters need to be set in run_error_model_estimate.sh (and define cloud proxy in fix/errinfo.txt):

- config_path: Directory for input config .nc4 files
- errinfo_path: Path to errinfo.txt defining sensor-specific proxies and initial parameters
- sensor: Sensor name (e.g., amsua_metop-c, atms_n20)
- Channels: Channel numbers (e.g., "1 2 3 4 5")
- surf_type_num: Surface type flag for filtering (0: all, 1: ocean, 2: land, 3: snow, 4: ice)
- out_csv_dir: Path to output parameter files
- out_png_dir: Path to output plot files
- PyGSI: Path to the PyGSI branch on Hera or Orion to load the proper environment
