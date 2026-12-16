Busra Mutlu Ipek
Neuroimaging and Biophysics Lab (NBL), Department of Neuroimaging, King's College London
De Crespigny Park, London SE5 8AF, United Kingdom
busra.mutlu_ipek@kcl.ac.uk

Dear Editor,

Thank you for the decision of minor revision on manuscript JNEUMETH-D-26-00997R1, **"Diffusion tensor fitting across FSL, MRtrix3 and DIPY: the impact of estimator choice on reproducibility"**. I am submitting the second revised version with a point-by-point response to Reviewer 2. Reviewer 1 raised no further comments.

All four points of Reviewer 2 have been addressed. Two required new analyses and two required changes to the text.

## What has changed

- **Test-retest analysis on independently defined white matter (point 1).** The 38 MASiVar scans were segmented with FSL FAST, as the two main datasets already were, so that the voxel set no longer depends on any tensor fit. The reviewer's concern was justified: the earlier FA-based rule inflated the offset. With the independent white matter, the MD offset of measured-signal weighting is 5.5% on unprocessed data and 1.9% after preprocessing, and it raises the between-scanner CoV of MD by factors of 1.8 and 1.4. The conclusions hold with smaller values. Voxel counts for every scan and a sensitivity analysis over four voxel sets are new Supplementary Tables S17 and S18, and Table 10 and Figure 3 were regenerated.
- **Noise-induced bias (point 2).** The abstract and text now state that predicted-signal weighting reduces the weighting bias but does not guarantee unbiased estimates, separate that bias from the magnitude noise floor, identify 1.27σ as a scenario derived from Stanford where it is applied to Sherbrooke, and describe the simulations on fitted tensors as self-consistency checks.
- **Perturbations of the b-matrix (point 3).** The perturbation models are now defined exactly, two models that change the shape of the b-matrix were added, and the mean absolute error, the RMSE and the angular error of the principal eigenvector are reported. As the reviewer anticipated, a negligible mean bias coexisted with substantial local errors. The simulations are presented as sensitivity tests, and the conclusions of Sections 3.9, 4.3 and 4.9 are restricted to the conditions tested.
- **Numerical agreement and scope (point 4).** Statements that the toolkits return the same tensor were replaced by numerical agreement in white matter under the tested conditions, with the differences in signal flooring and eigenvalue clipping acknowledged. The count of voxels outside the axis of Figure 2 is 67; the figure was correct and the value of 47 in my previous response was an error, for which I apologise. Comparisons without ground truth now use the term mean absolute difference.

The title, the structure of the manuscript and the main-text tables and figures are unchanged in number. All changes are marked in the marked-up manuscript.

## Reproducibility

The code, container definition and analysis scripts are available on GitHub under the MIT licence and archived on Zenodo (concept DOI 10.5281/zenodo.22106454). All three datasets are open and need no credentials. The Supplementary Material lists the commands that regenerate every table.

## Declarations

- This manuscript is original. It has not been published and is not under consideration elsewhere.
- I am the sole author and have approved the submitted version.
- I have no competing interests to declare.
- The work was carried out during a doctoral scholarship from the Republic of Türkiye Ministry of National Education (YLSY programme).
- The use of generative AI is declared in the manuscript, as required by Elsevier.

Thank you for considering the revised manuscript.

Yours sincerely,

Busra Mutlu Ipek
