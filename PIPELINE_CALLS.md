# CRD_DAP pipeline calls

Quick reference for the pipeline calls for **DAP Scripts 1–7**. The specific calcualtions / descriptions are located in [METHODS.md](/Users/maxpiper/CRD_DAP/METHODS.md).



## Quick Paths

Set these once per terminal session. The reduction manifest below is my existing Mac
`_red_zap` handoff; substitute a newly generated manifest when appropriate.
The target config must point to the matching science/noise products.

```bash
export DAP=/Users/maxpiper/CRD_DAP
export DAP_PY=/Users/maxpiper/miniforge3-arm64/envs/crd_dap/bin/python
export CONFIG="$DAP/config/8143-1902.py"
export REDUCTION_MANIFEST=/Users/maxpiper/CRD_DRP/validation_products/03_reduction_package_red_zap/CRD_DRP_reduction_manifest.json

cd "$DAP"
```

It is also a useful idea to pre-name all of the stage runs here so that they are easily callable for the subsequent script calls. An example of this is:
```bash
export GALAXY="8143-1902"
export SCRIPT1_RUN="$DAP/runs/$GALAXY"_1
export SCRIPT2_RUN="$DAP/runs/$GALAXY"_2
export SCRIPT3_RUN="$DAP/runs/$GALAXY"_3
export SCRIPT04_DIR="$DAP/runs/$GALAXY"_4
export SCRIPT05_DIR="$DAP/runs/$GALAXY"_5
export SCRIPT06_DIR="$DAP/runs/$GALAXY"_6
export SCRIPT07_DIR="$DAP/runs/$GALAXY"_7
```

### 01 — Prepare and register cubes

Take the CRD_DRP products, prepare them, and register the location / metedata of the science subces. Note `.../runs/$SCRIPT1_RUN/figures` contains lots of useful data QA figures from the `kcwidrp`, `CRD_DRP`, and the `CRD_DAP` scripts. Also, use the completed DRP reduction-package manifest:

```bash
"$DAP_PY" "$DAP/scripts/01_prepare_and_register_cubes.py" \
  --config "$CONFIG" --reduction-manifest "$REDUCTION_MANIFEST" --run-name "$SCRIPT1_RUN"
```

### 02 — Master BL bins and spatial noise scalars

Take the script1 products and Powerbin the spectra. Note `.../runs/$SCRIPT2_RUN/figures` is useful for visual inspection of the created bins, their size and extent, and their S/N totals.

```bash
"$DAP_PY" "$DAP/scripts/02_make_master_BL_bins.py" \
  --config "$CONFIG" --script1-run "$SCRIPT1_RUN" --run-name "$SCRIPT2_RUN"
```

### 03 — RH3 likelihood cubes and residual noise scalars

Take the script2 binned spectra and run the 17 x 17 x 9 pPXF brute-force fitting technique. Note this stage is the most computationally intensive (besides script7), so be patient. The more workers you can allot, the faster it will go.

```bash
"$DAP_PY" "$DAP/scripts/03_build_RH3_likelihood_cubes.py" \
  --config "$CONFIG" --script1-run "$SCRIPT1_RUN" --script2-run "$SCRIPT2_RUN" --run-name "$SCRIPT3_RUN" \
  --workers 10
```

To resume the same interrupted Script-03 run, simply rerun the prior command with the `--resume` argument tacked to the end.

### 04 — Coherent two-disk models

Take the script3 likelihood cubes and require a global coherent disk model between bins following a XookSuut-style disk. This stage is split into 5 different calls that pause after each part so you can check the outputs and confirm you want to proceed.

Make sure to fill the MaNGA inputs in the config file and select the PyMorph HDU (or explicit inclination inputs), and check the standard-star paths in the config. With manual inclination fields set to `None`, the code calculates inclination/bounds from the selected table. 

**A. Measure both PSF candidates.**

```bash
"$DAP_PY" "$DAP/scripts/04_fit_global_two_disk_model.py" \
  --config "$CONFIG" --output-dir "$SCRIPT04_DIR" --phase psf
```

Open `$SCRIPT04_DIR/figures/stellar_PSF_QA.pdf`. This 4x4 panel plots the normalized stellar light of the actual exposure, the `gaussian` fit, the `moffat` fit, and then those residuals against their radius. We are most interested in the residual plots and look for four things: 
- Is there unrecognizable structure in the residuals? If so, this indicates the model has the wrong shape, width, or centering. 
- Does the model reduce the residuals both in the center and the surrounding light?
- Are the results consistent across exposures?
- Are the fitted parameters being sensible and converging?
Which ever model answers 'yes' to the above questions is the one you should choose. Note, it has been shown that the `moffat` model slightly out-performs the `gaussian` model for KCWI. Below is an example of choosing `moffat`.

```bash
export PSF_PROFILE=moffat
```

**B. Run the twelve-fit smoothing calibration.**

With the PSF fit method selected, this stage smooths the bins with varying smoothing coefficients. You can resume this fitting with the `--resume` argument tacked to the end. If you pause this stage and would like to start it anew, you must delete all entries in `$SCRIPT04_DIR/runs/fits/`, then rerun the above command.

```bash
"$DAP_PY" "$DAP/scripts/04_fit_global_two_disk_model.py" \
  --config "$CONFIG" --output-dir "$SCRIPT04_DIR" --script1-run "$SCRIPT1_RUN" \
  --script2-run "$SCRIPT2_RUN" --script3-run "$SCRIPT3_RUN" --psf-profile "$PSF_PROFILE" \
  --phase calibrate --workers 13
```

**C. Inspect `figures/smoothing_calibration_2x6.pdf`, then review/select strength.**

This step will give you three options to choose a smoothing model coefficient:
- 1 - this will redo the 12 fits with a range of `weaker` coefficients
- 2 - this will redo the 12 fits with a range of `stronger` coefficients
- 3 - this will allow you to choose which of the tested coefficients to use for this stage of the pipeline.

Note that you can select `0` to use the control fit that does not have any smoothing coefficient, if desired. This stage will allow you to leave a comment as to why the specific smoothing coefficient was chosen; this can be blank, if desired. 

```bash
"$DAP_PY" "$DAP/scripts/04_fit_global_two_disk_model.py" \
  --config "$CONFIG" --output-dir "$SCRIPT04_DIR" --script1-run "$SCRIPT1_RUN" \
  --script2-run "$SCRIPT2_RUN" --script3-run "$SCRIPT3_RUN" --psf-profile "$PSF_PROFILE" \
  --phase review --interactive --workers 13 --resume
```

**D. After selecting strength, run the eight-model comparison.**

This step runs the eight different models given the smoothing coefficient chosen earlier. Those eight models are: smoothing on OR smoothing off: fit on full aperture / restricted up to 2-sigma region, PSF off/on. This creates `$SCRIPT04_DIR/figures/radial_extent_rotationcurve_comparison.pdf`, where you can compare all eight models to choose for the next step.

```bash
"$DAP_PY" "$DAP/scripts/04_fit_global_two_disk_model.py" \
  --config "$CONFIG" --output-dir "$SCRIPT04_DIR" --script1-run "$SCRIPT1_RUN" \
  --script2-run "$SCRIPT2_RUN" --script3-run "$SCRIPT3_RUN" --psf-profile "$PSF_PROFILE" \
  --phase compare --workers 13 --resume
```

**E. Inspect the comparisons and choose a model.** 
The name below is an example. The choices are: `{two_sigma,full}_psf{0,1}_smooth{0,1}`. Selection writes `products/selected_global_model.json`. The PSF, strength and model examples here are not automatic scientific choices.

```bash
"$DAP_PY" "$DAP/scripts/04_fit_global_two_disk_model.py" \
  --config "$CONFIG" --output-dir "$SCRIPT04_DIR" --script1-run "$SCRIPT1_RUN" \
  --script2-run "$SCRIPT2_RUN" --script3-run "$SCRIPT3_RUN" --psf-profile "$PSF_PROFILE" \
  --phase choose-model --model-name full_psf1_smooth1 \
  --note "Replace with your reason for choosing this model, if desired."
```

### 05 — Exact RH3 refits and kinematic maps

Use the selected model saved by Script 04 and refit the RH3 spectra to get exact RH3 stellar kinematic measuremetns. With each bin havings its specified $V_A$ and $V_B$ velocity, this stage steps through different light-fraction values (0.01 -> 0.99) and allows $\sigma_A$ and $\sigma_B$ to vary; the best-fit pPXF product is that with the lowest $\chi^2$.

```bash
"$DAP_PY" "$DAP/scripts/05_extract_global_RH3_solution.py" \
  --config "$CONFIG" --script4-run "$SCRIPT04_DIR" --output-dir "$SCRIPT05_DIR" \
  --script1-run "$SCRIPT1_RUN" --script2-run "$SCRIPT2_RUN" --script3-run "$SCRIPT3_RUN" \
  --workers 13
```

Append `--resume` to this call after interruption. Use `--non-interactive` for unattended initial scans. When a run exits with status 2, remove `--non-interactive` and resume in a terminal to review the saved decisions.

### 06 — BL line review and stellar populations

Use the completed RH3 exact stellar kinematic measurements to fix each bin's BL kinematics in the pPXF fit. This stage is split into two parts: one, select which gas lines to include in the gas template fit; two, again, steps through different light-fraction values (0.01 -> 0.99) and allows the stellar template weights to vary. The best-fit pPXF product is that with the lowest $\chi^2$, as with script5. 

Note: make sure to set `MANGA_DAPALL` or both manual gas seeds in the target config. 

```bash
"$DAP_PY" "$DAP/scripts/06_fit_BL_two_component_populations.py" \
  --config "$CONFIG" --script5-run "$SCRIPT05_DIR" --output-dir "$SCRIPT06_DIR" \
  --script1-run "$SCRIPT1_RUN" --script2-run "$SCRIPT2_RUN" --phase review
```

Open `figures/BL_line_review.pdf` when prompted. Approve the proposed gas lines, or edit `metadata/BL_line_review.json` and select reload to see the revised preview. You can also inlcude a mask; its entry contains `frame` (`observed` or `rest`), `interval` (two wavelengths in Å), `bins` (`null` for all bins or a list of bin IDs), and `reason`. Remove a name from `lines` to remove its gas template. Use a mask entry to exclude the actual pixels. Continue to the following line once happy.

```bash
"$DAP_PY" "$DAP/scripts/06_fit_BL_two_component_populations.py" \
  --config "$CONFIG" --script5-run "$SCRIPT05_DIR" --output-dir "$SCRIPT06_DIR" \
  --script1-run "$SCRIPT1_RUN" --script2-run "$SCRIPT2_RUN" --phase fit --workers 13
```

Append `--resume` after interruption. Use `--non-interactive` during fitting to save grouped retries for a later terminal session. For review on a headless host, run `--phase review --non-interactive`, open the preview, then run the review call again with `--approve-review`. To measure the optional BL standard-star PSF, run the same command with `--phase psf` after setting `BL_PSF_STANDARD_CUBES`.

### 07 — Monte Carlo uncertainties and final figures

Take the best-fit RH3 spectrum from script5, inject random gaussian noise, and rerun the pipeline stages 3-6. This stage will reuse the script 4 and 6 variables set prior in the original run.

Note: this stage is the most computationally intensive stage of the pipeline, as it is essentially running it 100+ times. Be patient here. The `--resume` argument is your friend, as this can take, at minimum, about a week to complete, depending on your machine and how many noise draw realizations you choose. I recommend using the `--non-interactive` argument as well to move on from failed fractions without prompting.

```bash
export SCRIPT07_DIR="$DAP/runs/8143-1902_uncertainties07"

"$DAP_PY" "$DAP/scripts/07_uncertainties_and_final_maps.py" \
  --config "$CONFIG" --output-dir "$SCRIPT07_DIR" \
  --script1-run "$SCRIPT1_RUN" --script2-run "$SCRIPT2_RUN" --script3-run "$SCRIPT3_RUN" \
  --script4-run "$SCRIPT04_DIR" --script5-run "$SCRIPT05_DIR" --script6-run "$SCRIPT06_DIR" \
  --workers 13
```

Add `--validate-inputs` to verify the handoffs without starting draws. To test the workflow with fewer accepted draws, use `--draws N` and a separate output directory. An optional `--kroupa-library PATH` adds a separate nominal BL sensitivity refit, if desired.

## Available arguments

| Script | Arguments |
|---|---|
| <p align="center"> 1 </p> | Required: `--config`, `--reduction-manifest`. <br>Optional: `--run-name`, `--skip-reduction-hash-check`. |
| <p align="center"> 2 </p>  | Required: `--config`. <br> Optional: `--script1-run`, `--run-name`.|
| <p align="center"> 3 </p>  | Required: `--config`. <br> Optional: `--script1-run`, `--script2-run`, `--run-name`, `--workers`, `--resume`. |
| <p align="center"> 4 </p>  | Required: `--config`, `--output-dir`, `--phase`, `--script1-run`, `--script2-run`, `--script3-run`, `--psf-profile`. <br> Optional: `--workers`, `--resume`, `--baseline-coefficient`, `--coefficient`, `--interactive`, `--model-name`, `--note`. |
| <p align="center"> 5 </p>  | Required `--config`, `--script4-run`, `--output-dir`. <br> Optional `--script1-run`, `--script2-run`, `--script3-run`, `--workers`, `--resume`, `--non-interactive`.|
| <p align="center"> 6 </p>  | Required: `--phase` (`review`, `fit`, or `psf`), `--config`, `--script5-run`, `--output-dir`. <br> Optional: `--script1-run`, `--script2-run`, `--workers`, `--resume`, `--non-interactive`, `--approve-review`. |
| <p align="center"> 7 </p>  | Required: `--config`, `--script4-run`, `--script5-run`, `--script6-run`, `--output-dir`. <br> Optional: `--script1-run`, `--script2-run`, `--script3-run`, `--workers`, `--draws`, `--resume`, `--non-interactive`, `--validate-inputs`, `--kroupa-library`. |

- **Script 04 phases:** `psf`, `calibrate`, `review`, `compare`, `choose-model`.
  Except for `psf`, all three upstream-run paths and `--psf-profile` are currently
  required by the workflow. `review` needs `--interactive` or `--coefficient`;
  `compare` needs a saved strength selection; `choose-model` needs `--model-name`.
- **Change the calibration range:** use the calibration call with
  `--baseline-coefficient VALUE --resume`.
- **Noninteractive selection:** use the review call with
  `--coefficient VALUE --note "reason"` instead of `--interactive`.
  The selected effective coefficient `C=lambda*A` must already have a matching
  reviewed calibration fit. Zero selects the unpenalized control.
- **Resume:** use the original inputs and run name/output directory. Script 03
  checkpoints completed bins; Script 04 checkpoints completed whole fits.
  Scripts 01/02 have no `--resume` or `--workers` switch.
- **Fresh run after changes:** use new output/run names for changed inputs or
  science settings. Changing stage-04 bounds, PSF or search settings requires
  a new stage-04 directory.
- **Integrity option:** `--skip-reduction-hash-check` is available only in
  Script 01. It does not bypass Script 02's noise-manifest checks and is omitted
  from the default calls.
- **Config settings:** the intrinsic speed ceiling (400 km/s), MaNGA inputs,
  inclination inputs, standard-star paths and optimizer budgets are in the
  target config, not additional command-line flags.
- **Full help:** append `--help` to the relevant script call.

