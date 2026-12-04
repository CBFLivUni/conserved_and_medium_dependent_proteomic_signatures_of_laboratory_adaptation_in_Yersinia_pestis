Known failures:
- `04_differential_abundance.R` (line 423-439): `<Error in `combine_vars()`:! Faceting variables must have at least one value.>`. Cause: `no proteins were sig DA in both zero and RF in the simulated data`.
- `04_differential_abundance.R` (line 449-456): `<Error in `combine_vars()`:! Faceting variables must have at least one value.>`, Cause: `no proteins flipped between zero and minprob in the simulated data` 
- `07b_supplementary_manuscript_figures.R` (line 330-356): `<Error in `combine_vars()`:! Faceting variables must have at least one value.>` Cause: `no sign-flipped rf proteins remained significant in simulated data`
- `07b_supplementary_manuscript_figures.R` (line 367-393): `<Error in `combine_vars()`:! Faceting variables must have at least one value.>` Cause: `no sign-flipped mp proteins remained significant in simulated data`
- `07b_supplementary_manuscript_figures.R` (line 396-5499): `<Error in `combine_vars()`:! Faceting variables must have at least one value.>` Cause: `Unsure, likely due to differing numbers of proteins in the list. Leave it and I will debug with my real data later`
