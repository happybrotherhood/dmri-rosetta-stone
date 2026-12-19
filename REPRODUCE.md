# Reproducing the tables and figures of the article

All commands run inside the container from the repository root. First retrieve the datasets:

```bash
python scripts/fetch_sample_data.py --subject stanford
python scripts/fetch_sample_data.py --subject sherbrooke
python scripts/fetch_masivar.py              # 38 MASiVar scans, unprocessed
python scripts/fetch_masivar.py --prequal    # the same scans after PreQual
```

The fits behind the first submission are still produced by `generate_fa_maps.py`; the revised tables read the fits of `fit_all_arms.py`, which keeps the eigenvalues and tensor components of every arm. For Sherbrooke, add `--shell 1000` to every `generate_fa_maps.py` call.

```bash
# Shared masks, denoised series and the fits of the first submission
python scripts/generate_fa_maps.py --subject stanford
python scripts/generate_fa_maps.py --subject stanford --mrtrix-iter 0
python scripts/generate_fa_maps.py --subject stanford --denoise

# All seven arms with eigenvalues and tensors, the two-channel FAST segmentation,
# the denoised arms, and (Sherbrooke only) the other shell selections
python scripts/fit_all_arms.py --subject stanford
python scripts/fit_all_arms.py --subject stanford --denoised
python scripts/fit_all_arms.py --subject sherbrooke --shells 2000
python scripts/fit_all_arms.py --subject sherbrooke --shells 1000,2000
```

The remaining commands read both datasets, so they run once, after both blocks.

```bash
# Tables 2, 3, 4, 5, 8 and 9                         -> revision_tables.txt
python scripts/revision_tables.py
# Tables S10, S11 and S12: admissibility, independent voxel set, implementation agreement
#                                                     -> admissibility_analysis.txt
python scripts/admissibility_analysis.py
# Figure 2, Supplementary Figures S4 and S5           -> figures/revision/
python scripts/revision_figures.py
# Table 6, Table S2: one phantom per SNR, three fits each -> phantom_accuracy.txt
for snr in 30 20 10; do
  python scripts/make_test_data.py   --subject phantom_rician_snr$snr --snr $snr --outdir data/hcp
  python scripts/generate_fa_maps.py --subject phantom_rician_snr$snr --shell 1000
  python scripts/generate_fa_maps.py --subject phantom_rician_snr$snr --shell 1000 --mrtrix-iter 0
  python scripts/generate_fa_maps.py --subject phantom_rician_snr$snr --shell 1000 --mrtrix-iter 0 --fsl-ols
done
python scripts/phantom_accuracy.py
# Reimplemented estimators against the toolkits' maps (Methods) -> tensor_estimators_check.txt
python scripts/tensor_estimators.py
# Tables S3 and S4                                    -> weighting_simulation.txt
python scripts/weighting_simulation.py
# Table 7, observed values of Table S4, Tables S5 to S7 -> sherbrooke_fa_diagnosis.txt
python scripts/sherbrooke_fa_diagnosis.py
# Noise level, its uncertainty and the background distribution (Table S9)
#                                                     -> noise_level_uncertainty.txt
python scripts/noise_level_uncertainty.py
# Tables S13 and S14                                  -> revision_simulations.txt
python scripts/revision_simulations.py
# Table S15                                           -> bmatrix_simulations.txt
python scripts/bmatrix_simulations.py
python scripts/bmatrix_tables.py
# Table S16                                           -> shell_comparison.txt
python scripts/shell_comparison.py
# Table 10: fits of the MASiVar scans, their FAST segmentation, then the analysis
python scripts/fit_test_retest.py
python scripts/fit_test_retest.py --source prequal
python scripts/fast_test_retest.py
python scripts/fast_test_retest.py --source prequal
python scripts/test_retest_analysis.py               -> test_retest_b1000.txt
python scripts/test_retest_analysis.py --source prequal -> test_retest_b1000_prequal.txt
# Tables S17 and S18: the same analysis on the other voxel sets
for wm in fast90 fast-keep fa; do
  python scripts/test_retest_analysis.py --wm $wm
  python scripts/test_retest_analysis.py --wm $wm --source prequal
done
python scripts/test_retest_tables.py                 -> test_retest_supplementary_tables.md
```
