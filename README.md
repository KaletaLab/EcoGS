# EcoGS

**Version 2.0.0**

**By Samer Kadib Alban, Georgios Marinos and Christoph Kaleta**

EcoGS is an R package for predicting ecological relationships between microorganisms using genome-scale metabolic models. Ecological interactions are inferred by comparing microbial growth rates when models are simulated individually and in pairwise communities.

EcoGS 2.0.0 uses [cobrar](https://github.com/Waschina/cobrar) for constraint-based metabolic modelling and replaces the previous sybil and MicrobiomeGS2 backend.

EcoGS operates on existing metabolic models in SBML format, particularly models reconstructed using [gapseq](https://github.com/jotech/gapseq). Further model reconstruction is not required.

---

## Ecological interaction classification

Ecological relationships are inferred from changes in growth rates when two models are simulated together compared with their individual growth rates.

| Species 1 | Species 2 | Relation |
|---|---|---|
| 0 | 0 | Neutralism |
| 0 | +1 | Commensalism |
| 0 | -1 | Amensalism |
| +1 | +1 | Mutualism |
| +1 | -1 | Antagonism |
| -1 | -1 | Competition |

- 0: No significant change in growth rate.
- +1: Increase in growth rate.
- -1: Decrease in growth rate.

By default, relative growth changes of at least 5% are considered ecologically relevant (`alpha = 0.05`). The growth threshold is `1e-6`.

Two additional categories are considered:

- **Obligatory symbiosis:** At least one model cannot grow independently, but both models grow when simulated together.
- **Uncertain:** An ecological relationship cannot be reliably classified, for example because of unsuccessful optimisation or insufficient growth.

---

## Workflow overview

EcoGS provides five main functions:

| Function | Description |
|---|---|
| `metabolic_interactions_with_cobrar()` | Simulates individual models and all pairwise combinations, including potential metabolic cross-feeding. |
| `make_eco_list()` | Classifies ecological relationships and calculates absolute and relative growth changes. |
| `plot_relations()` | Visualises the frequency of predicted ecological relationships. |
| `relation_per_sample()` | Calculates ecological relationship frequencies and abundance-weighted interactions per sample. |
| `relation_ratios()` | Calculates pairwise log10 ratios between ecological relationship categories. |

---

## Installation

### Installation in a Conda environment

Clone the EcoGS repository and create the Conda environment.

```bash
git clone --branch EcoGS2 https://github.com/KaletaLab/EcoGS.git
cd EcoGS
conda env create -f requirements.yml
conda activate EcoGS
```

Install the tested version of cobrar:

```bash
Rscript -e "remotes::install_github('Waschina/cobrar@v0.2.5', upgrade = 'never')"
```

Install EcoGS:

```bash
Rscript -e "remotes::install_github('KaletaLab/EcoGS@EcoGS2', upgrade = 'never')"
```

Alternatively, install EcoGS directly from the cloned repository:

```bash
R CMD INSTALL .
```

### Requirements

- R (>= 4.0.0)
- cobrar (>= 0.2.5)
- libSBML (>= 5.16)
- GLPK (>= 4.65)
- doParallel
- foreach

EcoGS additionally uses the standard R packages `utils`, `tools`, `parallel` and `graphics`.

### Tested software versions

| Software | Version |
|---|---|
| R | 4.5.3 |
| cobrar | 0.2.5 |
| GLPK | 5.0 |
| libSBML | 5.21.1 |
| Matrix | 1.7-5 |
| Rcpp | 1.1.2 |

Compatibility with other software versions has not been systematically evaluated.

---

## Quick start

EcoGS requires a directory containing at least two genome-scale metabolic models in SBML (`.xml`) format.

The following example demonstrates the complete workflow using user-provided metabolic models and a simulated relative abundance table.

```r
library(EcoGS)

# Step 1: Simulate individual and pairwise growth
step1 <- metabolic_interactions_with_cobrar(path_to_models = "/path/to/SBML_models", cores = 2, save_pair = FALSE)

# Step 2: Classify ecological relationships
step2 <- make_eco_list(step1, alpha = 0.05, growth_threshold = 1e-6)

# Step 3: Visualise predicted ecological relationships
step3 <- plot_relations(step2)

# Generate an example relative abundance table
set.seed(42)
model_names <- step1$single_growth$Model.name
abundance <- matrix(sample(1:100, length(model_names) * 10, replace = TRUE), nrow = length(model_names), dimnames = list(model_names, paste0("Sample_", 1:10)))
abundance <- as.data.frame(sweep(abundance, 2, colSums(abundance), "/"))

# Step 4: Calculate ecological relationships per sample
step4_min <- relation_per_sample(OTU_table = abundance, Eco_list = step2, weighing_method = "min")
step4_multi <- relation_per_sample(OTU_table = abundance, Eco_list = step2, weighing_method = "multi")

# Step 5: Calculate ecological relationship ratios
step5_min <- relation_ratios(step4_min$weighed_relations)
step5_multi <- relation_ratios(step4_multi$weighed_relations)
```

For real datasets, replace the simulated abundance table with a user-provided abundance table containing microorganisms as rows and samples as columns. Row names must correspond to the SBML model filenames without the `.xml` extension.

### Abundance weighting

Two abundance-weighting methods are available:

- `min`: Uses the minimum abundance of the two interacting microorganisms.
- `multi`: Uses the product of their abundances.

Each unordered model pair is counted once per sample. Microorganisms without corresponding metabolic models are excluded without renormalising the remaining abundances.

### Ecological relationship ratios

EcoGS calculates log10 ratios between ecological relationship categories using an adjustable pseudocount (default: `1e-6`).

Ratios are returned as `NA` when both categories have zero frequency or weight. The Uncertain category is excluded from ratio calculations.

---

## Technical details

Individual metabolic models are simulated using flux balance analysis (FBA).

For each pair of microorganisms, EcoGS constructs a community model using cobrar. Flux coupling constraints are applied to associate metabolic activity with biomass production, using coupling parameters `cpl_c = 400` and `cpl_u = 1e-6`.

Pairwise community models are simulated using cobrar's parsimonious FBA heuristic.

No predefined microbial abundances are imposed during metabolic simulations. Abundance information is incorporated separately during sample-level ecological analysis.

Potential cross-feeding is identified from metabolites secreted by one microorganism and consumed by the other. The current cross-feeding implementation follows the ModelSEED exchange reaction naming convention used by gapseq.

Community optimisation may admit alternative optimal solutions. Predicted ecological relationships therefore represent model-based metabolic predictions rather than direct experimental evidence of ecological interactions.

---

## Documentation and example data

Function documentation is available directly within R:

```r
library(EcoGS)

?metabolic_interactions_with_cobrar
?make_eco_list
?plot_relations
?relation_per_sample
?relation_ratios
```

The original SIHUMIx metabolic models are retained in the repository as a legacy dataset. Their migration to the EcoGS 2.0.0 workflow is pending.

Users should currently provide their own SBML metabolic models.

---

## References and acknowledgements

We thank the iTREAT consortium and the German Research Foundation (DFG) under Germany's Excellence Strategy for their support within the Collaborative Research Centre “Origin and Function of Metaorganisms” (CRC 1182), the Research Group miTarget (RU 5042), the Excellence Cluster for Precision Medicine in Chronic Inflammation (PMI – EXC 2167/2 – 390884018), and the Project ExoMod (518920252).

This research was supported in part through high-performance computing resources available at the Kiel University Computing Centre (DFG Project Number 40395346). We thank Dr Jan Taubenheim, Dr Johannes Zimmermann and Dr Robin Koch for helpful discussions and support.

1. Zimmermann J, Kaleta C, Waschina S. gapseq: informed prediction of bacterial metabolic pathways and reconstruction of accurate metabolic models. Genome Biol. 2021;22:81.
2. Waschina S. cobrar: https://github.com/Waschina/cobrar
3. R Core Team. R: A Language and Environment for Statistical Computing. Vienna, Austria: R Foundation for Statistical Computing.
4. Becker N, Kunath J, Loh G, Blaut M. Human intestinal microbiota: characterisation of a simplified and stable gnotobiotic rat model. Gut Microbes. 2011;2:25–33.

---

## Citation

Georgios Marinos, Karlis Arturs Moors, Kristina Schlicht, Malte Rühlemann, Silvio Waschina, Wolfgang Lieb, Andre Franke, Matthias Laudes, Mathieu Groussin, Mathilde Poyet, Christoph Kaleta\*, and A. Samer Kadibalban\*, Genome-scale metabolic models predict diet- and lifestyle-driven shifts of ecological interactions in the gut microbiome. Gut Microbes. 2026 Dec 31;18(1):2694811. doi: [10.1080/19490976.2026.2694811](https://doi.org/10.1080/19490976.2026.2694811)

*Shared corresponding authors; enquiries to c.kaleta@iem.uni-kiel.de and/or s.kadibalban@iem.uni-kiel.de*

---

## Licence

GNU General Public License version 3.0 (GPLv3) is applied to all copyrightable parts of this software.

Contact details:

https://www.iem.uni-kiel.de/de/medizinische-systembiologie/medizinische-systembiologie