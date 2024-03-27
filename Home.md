Welcome to the grn-benchmark wiki! This wiki contains all information on the tools!

# Tools:

## Z-score:

### Methodology:
1. Computes Pearson's or Spearman's correlation coefficients $\rho_{X, Y}$ for each pair of genes X and Y: $\rho_{X, Y} = \frac{cov(X, Y)}{\sigma_X \sigma_Y}$
2. Apply Fisher z-transformation afterwards: $\rho_g\prime = artanh(\rho_g)$ where $g \in \lbrace X, Y \rbrace $
3. Model the resulting z-scores as two normal distributions with means $\rho_g\prime$ and standard deviation $\frac{1}{\sqrt{N_g - 3}}$ where $N_g$ is the sample size of the respective genes
4. Apply the z-test: $Z = \frac{\rho_X - \rho_Y}{\sqrt{\frac{1}{N_X - 3} + \frac{1}{N_Y - 3}}}$ 
5. Keep significant edges.

### Rationale:
Usage of an established statistical test. Interactions are easily explainable afterwards.

### Parameters:
None.

## Add your tools here!
