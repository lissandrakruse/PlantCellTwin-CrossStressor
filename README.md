# PlantCellTwin — cross-stressor pilot: orbital flight and lunar regolith
Exploratory AI-assisted analysis of public Arabidopsis data, 24 Dec 2026. Prepared for Lissandra Kruse Fuganti for scientific discussion. Not a published paper or validated biosensor.

## Question
Can the fixed 12-gene PlantCellTwin root defense panel be used as a cross-stressor indicator? Compare flight vs ground in separate OSD-7 organs and Apollo regolith vs JSC-1A in OSD-476. No cross-study pooling, no gravity-specific or adaptation claim.

## Data and methods
- OSD-7: NASA RMA-normalized ATH1 probe-set expression (already log2 scale). Select uniquely mapped TAIR loci, average multiple probe sets per locus before computing differences; one separate flight-ground contrast per organ (5+5 pooled tissue samples each; mixed WS/Col-0). Welch gene tests adjusted BH across all eligible loci separately per tissue; not confirmation of the original panel-selected root associations.
- OSD-476: NASA DESeq2 table (all 20 libraries, four per Apollo and eight JSC-1A); direction verified against normalized sample means. Compare the three NASA log2 fold changes and adjusted values; matched by TAIR locus (18,140 loci common with OSD-7).
- Sensitivity: raw study publication used four JSC controls and only three A11 samples; first four JSC libraries verified from GEO annotation for extra control GSM5691027. Since the excluded Apollo 11 accession was not confirmed, examine all four possible omissions. For this sensitivity use group mean difference of log2(normalized counts+1), not a refit of DESeq2. Also show provisional replicate-index paired sign flips for four complete groups; physical plate assignments still need verification.
- Module tests average study/contrast-wise gene-standardized sample values. Exact two-sided permutation of group labels (exploratory exchangeability, not accounting for possible blocks); BH over eight non-root comparisons. Candidate selection from observed cross-study direction is post hoc, not independent validation. No p-values treating genes as independent trials. Root is discovery only; shoot/hypocotyl are not independent missions. All Apollo contrasts share controls.

## Results
12/12 panel genes increased across OSD-7 roots, shoot and hypocotyl; shoot module p=0.1032, hypocotyl p=0.0556 (both BH q=0.413). Under all eight JSC controls, 8/12, 7/12, 10/12 genes increase in the A11/A12/A17 normalized-count comparisons; under four controls, 5/12, 4/12, 7/12. No module passes correction. The provisional four-pair sign-flip p-values are 0.875, 0.375 and 0.875.
Three genes remain directionally positive under all three NASA contrasts, all three four-control normalized-count contrasts and all possible A11 exclusions: PUB23 (AT2G35930), ERF017 (AT1G19210), JAZ1 (AT1G19180). ZAT12 fails one exclusion. None of the three is significantly changed across all environments, and JAZ1 transcript abundance does not imply JAZ1 protein abundance. Genome-wide rank correlations are weak (shoot vs Apollo 0.048-0.128; hypocotyl 0.101-0.156; root negative). 
Hypothesis: a small stress-regulatory signature could be shared across distinct stressors but should be assessed with independent, matched tissue/age/genotype conditions. It cannot yet distinguish successful adaptation from damage and cannot identify a tipping point. 
OSD-16 protein measurements were not reanalyzed: the published TAGES proteomic study already compared transcript and protein layers, with 34 overlapping differentially expressed genes/proteins; it is complementary rather than an independent replication. Next obtain processed protein abundance and verify candidate detection, pair with growth and recovery endpoints, and use independent fixed panels in OSD-314/EMCS or other matched studies.

## Reproduce
Install Python dependencies listed in requirements.txt. Run python download.py then python compare.py. Inputs and hashes in results/input_manifest.csv. Results are derived from public NASA tables; no private discussion records or source participant files included. Rows with missing adjusted values are retained as missing. 
## Primary sources
- https://osdr.nasa.gov/bio/repo/data/studies/OSD-7
- https://osdr.nasa.gov/bio/repo/data/studies/OSD-476
- https://doi.org/10.1038/s42003-022-03334-8 (Paul et al., 2022)
- https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE188852 and https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5691027
- https://doi.org/10.5281/zenodo.22862715 (PlantCellTwin; frozen panel)
- https://doi.org/10.1089/ast.2014.1210 (Ferl et al., 2015; OSD-16)
- https://doi.org/10.1038/s41526-023-00247-6 (cross-study confounding)
- https://doi.org/10.1016/j.cub.2008.07.085 (PUB23 immune feedback); https://pubmed.ncbi.nlm.nih.gov/18664614/ (PUB23 water stress)
- https://www.ncbi.nlm.nih.gov/gene/838504 (ERF017 locus annotation; no direct gravity mechanism established)
- https://doi.org/10.1038/nature05960 (JAZ1 repressor and protein degradation)
