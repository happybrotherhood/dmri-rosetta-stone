# Response to Reviewers

Manuscript JNEUMETH-D-26-00997R1, "Diffusion tensor fitting across FSL, MRtrix3 and DIPY: the impact of estimator choice on reproducibility"

I thank Reviewer 2 for the careful second reading of the manuscript. Reviewer 1 raised no further comments. Each of the four points is answered below, with the page and line of the revised manuscript where the change begins. Line numbers refer to the clean revised manuscript and run continuously. All changes are highlighted in the marked-up manuscript.

Points 1 and 3 led to new analyses. In both, the reviewer's concern proved justified, and the affected values and statements have been corrected. Points 2 and 4 led to changes in the text. The main contribution of the study is unchanged.

---

## Reviewer 2

**1. Test-retest analysis and voxel selection. Section 2.11 and Table 10 use FA > 0.2 and admissibility in all five arms, unlike the estimator-independent FAST segmentation used for the main datasets. Specify how the threshold is applied, report voxel counts and exclusions per scan, and verify the main offset and between-scanner CoV results using independently defined white matter, with an exclusion sensitivity analysis. Clarify mask comparability before and after preprocessing, CoV aggregation and how SNR was estimated for Figure 3B. The six participants and four scanners support descriptive conclusions.**

*Independently defined white matter.* The test-retest analysis now uses the definition of the two main datasets. Each of the 38 scans was segmented with FSL FAST from its b = 0 volume and its mean diffusion-weighted volume, and voxels with a white matter partial-volume estimate of at least 0.5 were retained. No tensor fit takes part. This is now the main analysis, not an additional check ([[REF:2.11. Test-retest analysis]]). Table 10 and Figure 3 were regenerated on this voxel set.

*Effect on the results.* The concern was justified: the FA-based rule inflated the offset. The table below gives the earlier and the present values. The conclusions hold with smaller values ([[REF:On the 38 MASiVar scans fitted without]]).

| Quantity | First revision (FA > 0.2) | Now (FAST white matter) |
|---|---|---|
| MD offset of measured-signal weighting, unprocessed | 9% (3 to 15%) | 5.5% (1.3 to 10.4%) |
| MD offset, preprocessed | 2.9% | 1.9% (below 0.1 to 5.2%) |
| Increase in between-scanner CoV of MD, unprocessed | factor 1.9 | factor 1.8 |
| Increase in between-scanner CoV of MD, preprocessed | factor 1.6 | factor 1.4 |
| Spearman ρ, offset against SNR, unprocessed / preprocessed | 0.95 / 0.65 | 0.81 / 0.65 |
| Largest MD difference between defaults | below 0.5% | below 0.1% |

*Application of the threshold, voxel counts and exclusions.* Section 2.11 now states the rule step by step. After the segmentation, only voxels with an inadmissible tensor in any of the five arms are removed, which is 0.23% of the white matter voxels on average (at most 1.0% in a scan) on unprocessed data and 0.12% (at most 0.5%) after preprocessing. New Supplementary Table S18 lists, for each of the 38 scans, the brain mask, the white matter voxels, the voxels removed and the voxels analysed, before and after preprocessing.

*Exclusion sensitivity analysis.* New Supplementary Table S17 repeats the main results on four voxel sets: the main rule, a stricter partial-volume threshold of 0.9, the same white matter with no voxel removed, and the earlier FA-based rule. The three FAST-based sets agree (MD offset 5.4 to 5.6% unprocessed and 1.9% preprocessed; factors 1.7 to 1.8 and 1.4). Only the FA-based rule gives larger values ([[REF:These results did not depend on how the voxels]]).

*Masks before and after preprocessing.* The preprocessed scans were segmented separately, on the preprocessed images, because distortion correction changes the image grid. The two masks of a scan follow the same rule but do not contain the same voxels, and the text says so ([[REF:The preprocessed scans were segmented separately]]).

*CoV aggregation.* Each CoV is now defined individually, with the formula of the pooled CoV, and the text states that these are descriptive CoVs of nested groupings and not variance components ([[REF:For a fixed estimator, variability was measured]]).

*SNR in Figure 3B.* The SNR is the mean b = 0 signal over the white matter mask divided by the median MP-PCA σ over the same mask, both from the unprocessed scan. The same value is used for the preprocessed version of the scan, because a noise map estimated after denoising no longer describes the noise of the acquisition. The Methods and the caption of Figure 3 now state this ([[REF:The SNR of each scan was]]).

*Descriptive conclusions.* The Methods state that the analysis is descriptive ([[REF:With six participants and four scanners]]), and the Limitations describe the results as effects observed in this sample. One earlier statement did not survive the new analysis and was corrected: the association between the offset and SNR is present within scanner 1B but not within scanner 1A, and after preprocessing it mostly reflects differences between scanners ([[REF:Within a scanner, the association]]).

**2. Noise-induced bias and physical interpretation. Predicted-signal weighting reduces the bias associated with measured-signal weights but does not guarantee unbiased estimates. Correct the abstract and distinguish the magnitude noise floor from the weighting-related bias. In Sections 4.3 and 4.9, identify 1.27σ as a Stanford-derived scenario, not an independently measured Sherbrooke noise level. The simulations using fitted DIPY tensors are self-consistency checks, not independent ground truth or a quantitative decomposition of error sources. Residuals may include model mismatch, Gibbs ringing and other acquisition effects.**

*Abstract.* The first sentence now reads: "Weighting a linear tensor fit by the measured signal adds a noise-dependent bias, which weights from a predicted signal reduce" ([[REF:Weighting a linear tensor fit]]). The Results and the Discussion state that predicted-signal weighting reduced the bias without giving unbiased estimates ([[REF:Predicted-signal weighting therefore reduced]]).

*Noise floor and weighting bias.* Section 3.8 now separates the two. The floor bias belongs to the magnitude signal and is shared by every estimator fitted to it. The weighting bias comes from the correlation between the weights and the noise of the measurements, and it is what separates the two schemes. Predicted-signal weighting reduces the second and leaves the first unchanged ([[REF:The two biases are therefore distinct]]). Section 4.4 adds that following the recommendation does not guarantee an unbiased estimate ([[REF:Following it reduces the weighting-related bias]]).

*The 1.27σ level.* The factor is now identified wherever it is used as measured on the Stanford b = 0 volumes and, for Sherbrooke, as a scenario derived from Stanford and not an independently measured noise level: in the Methods ([[REF:The factor 1.27 is the ratio]]), in Sections 3.7 and 4.3, in the Limitations ([[REF:For Sherbrooke, 1.27σ is a scenario]]), and in the captions of Table 7 and Figure 4.

*Self-consistency checks.* A new paragraph of Section 3.7 states that the tensor defining the noise-free signal is a fit to the noisy data and not an independent ground truth, that each percentage is the ratio of a simulated to an observed offset and not a decomposition into error sources, and that the simulations show noise to be sufficient for offsets of the observed size, not to be their only cause ([[REF:These simulations are self-consistency checks]]). Sections 2.8, 4.3 and 4.9 use the same terms, and "real tensors" was replaced by "fitted tensors" in the text, Table 7 and Figure 4.

*Residuals.* The text now states that the residuals of the real data may include model mismatch, Gibbs ringing and other acquisition effects, and that these were not separated ([[REF:Part of the real-data offsets is not reproduced]]).

**3. Physical relevance of the b-matrix simulations and SSE. Define the simulated b-matrices: were the perturbations spatially fixed, shared across diffusion-encoding directions, or independently generated for individual measurements? Random voxelwise perturbations are not necessarily representative of actual spatial error distributions, and a common scalar b-value error cannot alter FA or tensor orientation. A negligible mean bias may reflect the cancellation of errors of opposite signs. Assess the magnitude and dispersion of local errors (MAE, RMSE) and clarify whether the simulations represent physically realistic SSE or sensitivity tests. Restrict the conclusions of Sections 3.9, 4.3 and 4.9 to the tested conditions. Identical input data do not guarantee identical sensitivity of different estimators to SSE.**

*Definition of the perturbations.* In the first revision, every perturbation was drawn once per voxel, held fixed, and shared by all diffusion-encoding directions of that voxel: either one scalar scale error on the b-value or one rotation of all gradient directions. Draws were independent between voxels and carried no spatial structure. The Methods now state this exactly ([[REF:Perturbations of the b-matrix. Under fixed]]). They also state the point made by the reviewer: in the noise-free tensor model a common scalar cannot change FA or orientation, and a common rotation cannot change FA or MD. The earlier finding that these perturbations left the mean bias unchanged was therefore largely a property of the models.

*Two further models and local errors.* Two models that change the shape of the b-matrix were added: a linear map of the gradient, g → (I + L)g, with one random 3 × 3 matrix per voxel, which is the form of a gradient-coil non-linearity, and independent scale and direction errors for each measurement. For every model and estimator, the mean bias, the MAE and the RMSE of FA and MD and the angular error of the principal eigenvector are now reported. Supplementary Table S15 was regenerated with these quantities.

*Results.* The reviewer's expectation was confirmed ([[REF:A small mean bias did not mean]]). Without noise, a random scale error within ±5% left the mean MD unchanged but gave an MAE of 0.018 µm²/ms, 2.5% of MD. Under the linear map with SD 5%, the mean bias was at most 0.011 in FA and 0.006 µm²/ms in MD, whereas the MAE was 0.030 to 0.050 in FA and 0.035 to 0.040 µm²/ms in MD, and the principal eigenvector was off by 4.9° to 7.4° on average. These local errors are as large as those caused by noise at SNR 20, or larger.

*Sensitivity of the estimators.* The estimators were equally sensitive when the perturbation was common to all measurements of a voxel, and not equally sensitive when it differed between measurements: measured-signal weighting then acquired an MD bias of −0.001 to −0.006 µm²/ms without any noise, whereas the other estimators stayed within 0.0001 µm²/ms ([[REF:The estimators were not equally sensitive]]). The Limitations now state that identical input does not guarantee that different estimators are equally sensitive to such errors.

*A statement withdrawn.* The first revision stated that the ranking of the estimators was unchanged. This was too strong. In every tested case measured-signal weighting gave the lower MD, so the sign of the difference did not change, but with a scale error of +5% in every voxel the two errors partly cancelled and the measured-signal arm was closer to the truth. The text now says so ([[REF:Which scheme was closer to the truth]]).

*Sensitivity tests and restricted conclusions.* The simulations are now described as sensitivity tests under selected perturbation models, not as a model of the spatial systematic errors of a real scanner. Section 3.9 has a new heading and ends with the restriction to the models and magnitudes tested ([[REF:3.9. Perturbations of the b-matrix]]). The corresponding item of Section 4.3 and the paragraph of Section 4.9 were rewritten in the same way ([[REF:Spatial systematic errors in the b-matrix were not]]).

*BSD-DTI, local effects and orientation.* Section 4.9 now states that studies calibrating the spatial distribution of the b-matrix with phantoms report substantial systematic errors, that an average over a region can hide local effects, and that small changes in FA or MD do not exclude systematic errors in the orientation of the principal eigenvector, which matter for voxelwise analyses and tractography. Two references were added: Krzyżak and Olejniczak (2015) and Borkowski and Krzyżak (2018).

**4. Numerical consistency and scope of conclusions. Replace categorical statements of identical tensors and implementation independence with numerical agreement under the tested conditions, acknowledging flooring and clipping. Reconcile 47 out-of-axis voxels in the response with 67 in Figure 2. The abstract's MD offset of 0.09 µm²/ms applies to the main single-shell comparisons. Table 10 supports smaller default MD offsets than within-session CoV, but not uniformly for FA. Restrict the six- to fifteen-fold comparison to the appropriate raw-data results. Distinguish CoV from variance components and use "mean absolute difference" for comparisons without ground truth.**

*Categorical statements.* Statements that the toolkits return the same tensor were replaced throughout by numerical agreement in white matter under the tested conditions, with the largest FA difference of 1.1 × 10⁻⁴ given: in the abstract, the Introduction, the heading and text of Section 3.2 ([[REF:3.2. Given the same estimator]]), Section 4.1, the Conclusion ([[REF:Given identical input and the same estimator]]) and the first highlight. Section 4.1 states that the agreement is numerical and not an identity, and names the two implementation differences, signal flooring and the clipping of negative eigenvalues ([[REF:The agreement is numerical, not an identity]]). The caption of Table 3 now notes that entries of 0.0000 and 1.0000 are rounded.

*47 and 67 voxels.* The correct number is 67. Figure 2 was correct, and the value of 47 with an axis of ±7.5 × 10⁻⁶ in my previous response was an error, for which I apologise. In the FSL and MRtrix3 panel, 67 of the 96,773 white matter voxels lie outside the plotted range of ±9.3 × 10⁻⁶, and the largest difference is 1.1 × 10⁻⁴. The text and the caption of Figure 2 now give these numbers ([[REF:67 of the 96,773]]), and the panels of Figures 2 and S4 print small values in scientific notation.

*Scope of the 0.09 µm²/ms offset.* The abstract now reads "In the main single-shell comparisons". Section 4.1 adds that at lower SNR and with two shells the offset is larger, 0.12 to 0.14 µm²/ms ([[REF:These values apply to Stanford]]).

*Defaults in FA.* The Results now state that the defaults differed in FA by 0.2 to 1.0%, which is not clearly below the within-session CoV ([[REF:which is not clearly below]]). The corresponding sentence of the abstract is restricted to MD.

*The six- to fifteen-fold comparison.* This comparison was removed. With the independent white matter, the offset on unprocessed data is about 2.6 to 7.5 times the within-session and between-session CoV. After preprocessing it is comparable to the between-session CoV and is no longer described as exceeding it. The heading of Section 3.10, Section 4.5 and the Conclusion were changed accordingly.

*CoV and variance components.* "Between-scanner variance" in the abstract is now "between-scanner variability", and Section 2.11 and the caption of Table 10 state that the CoVs are not variance components.

*Mean absolute difference.* Comparisons between arms, where no ground truth exists, now use "mean absolute difference (MAD)" in the text ([[REF:the mean absolute difference (MAD)]]), in Tables 2 to 5, in Supplementary Tables S10 and S16 and in Figures 2 and S4. "Error" (MAE, RMSE) is reserved for the phantom and the simulations.

---

## Further corrections made during this revision

Four inconsistencies were found while the analyses were repeated, and were corrected.

- Section 2.2 stated that the Cohort II scans on scanner 1A have a voxel size of 1.9 × 1.9 × 2.2 mm. This holds for eight of the nine scans ([[REF:except for eight of the nine]]).
- Section 3.6 stated that measured-signal weighting had the largest FA bias in every crossing-fibre and partial-volume scenario. This holds on the Stanford gradient table and in about half of the scenarios on the Sherbrooke table. The ranking in MD is unchanged in every scenario ([[REF:In FA, measured-signal weighting had the largest bias in every scenario on the Stanford]]).
- Some FA values of the predicted-signal arm in the earlier Supplementary Table S15 did not match the output of the script. The table is now generated directly from that output.
- The sentence describing Supplementary Figure S4 carried values from an earlier voxel set and now agrees with Table 3.

The new scripts and their outputs have been added to the repository, which is archived on Zenodo as release v1.3.0 under the existing concept DOI, and the commands that regenerate every table are listed in Supplementary Section S9.
