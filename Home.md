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

---
## MODA-Wrapper:

### Methodology:

1. Takes input $X \in \mathbb{R}^{p\times n}$,  where $p$ is the genes and $n$ is the experimental samples, and transforms it to $X \in \mathbb{R}^{n\times p}$ which then get passed to MODA.

2. Fixes MODA's Hierarchical clustering which produces dense modules and their corresponding gene IDs but however does not generate the corresponding gene names.

3. Determines the optimal cutting height for a any given module $A$, by using average density of the module, defined as: $$A_{Density} =\dfrac{ \sum_{i \in A} \sum_{j \in A, j\neq i} a_{ij}}{n_A(n_a-1)}$$ where $a_{ij}$ is the similarity between gene $i$ and gene $j$, and $n_A$ is the number of genes in $A$.

4. Performs:
 - [Hierarchical clustering](https://github.com/bionetslab/grn-benchmark/tree/main/src/moda-wrapper#s-1)
 - [Community detection](https://github.com/bionetslab/grn-benchmark/tree/main/src/moda-wrapper#s-2)
 - [Spectral clustering](https://github.com/bionetslab/grn-benchmark/tree/main/src/moda-wrapper#s-3)
 - [Network comparison (Recommended)](https://github.com/bionetslab/grn-benchmark/tree/main/src/moda-wrapper#s-4)

5. Generates differentially expressed and conserved gene list.
### Rationale:
A consistent and user-friendly way to get MODA up and running quickly without dependency issues and additionally adds new capabilities to MODA.


---
## MATLAB Tool for Modulated Gene/Gene Set Interaction (MAGIC) Analysis:

### Methodology:
---
## SCANet:

### Methodology:

1. Creates representative cells to reduce the computational complexity by grouping neighboring cells in the preprocessed scRNA-seq data, which is an expression matrix with rows representing individual cells and columns representing genes.
2. Utilizes modified Weighted Gene Co-expression Network Analysis (WGCNA) to infer modules of strongly co-expressed genes.
3. Allows users to explore and visualize the inferred gene modules, helping them identify specific modules of interest for further investigation.
4. Infers gene regulatory networks (GRN) of the modules of interest using GRNBoost2 algorithm. RcisTarget is then used to ensure accuracy through cis-regulatory TF-binding motif enrichment analysis.
5. Suggests existing drugs that could potentially influence these gene networks by comparing them with drug databases.

### Rationale:

SCANet offers an integrated approach that combines individual techniques to improve the understanding of gene networks and potential drug targets.

### Parameters:
- Number of representative cells per cluster.
- Correlation cutoff, which Specifies the minimum threshold for co-expression strength that defines whether an edge should be included in the network. Edges with co-expression values below this threshold will be excluded from the network.
---
## Discordant:

### Methodology:
1. Computes the correlation coefficients for each feature pair in two conditions. Available correlation metrics are Spearman's, Pearson's, BWMC, and SparCC.
2. Utilize the Expectation maximization(EM) algorithm to fit a mixture model (3 or 5 compnents) to the correlation coefficients for each condition.
3. Estimate posterior probability (pp) of each feature pair belonging to each component for each condition.
4. Compute differential correlation posterior probability by summing pp where a feature pair belong to two different components between conditions.
5. Features pairs with differential correlation posterior probability above a threshold are considered as differentially co-expressed.
6. Build a network where nodes are differentially co-expressed gene pairs and edges are changes in correlation across conditions.

**Note** : EM with subsampling option available to reduce computational cost for large datasets.
### Rationale:

Discordant, a powerful tool to identify differential co-expression, provides novel flexibility allowing the user to choose the correlation metric, number of components, and subsampling option.


### Parameters:
- `cor.method`: Method to compute the correlation coefficient .
- `components`: Number of components for the mixture model.
- `subsampling`: whether to subsample the correlation coefficients during fitting.
---
## Add your tools here!
