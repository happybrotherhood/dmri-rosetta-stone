# Highlights

- With the estimator matched, FSL and MRtrix3 agree numerically in white matter
- Toolkits differ mainly in the estimator they apply by default
- FSL's --wls weights by the measured signal, a scheme known to bias MD
- Its MD offset varies with SNR and raises between-scanner variability
- The estimator and the source of its weights identify a fit; the toolkit does not
