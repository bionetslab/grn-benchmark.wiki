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
**Note:** C (condition) is used instead of M (modulator) to denote conditions, to reflect the generalized utility of the tool.

 1. To quantify the interaction between genes:   
  Pearson correlation coefficients $I_{C}$ between gene pairs $i$ and $j$, for each condition $C\epsilon{[0,1]}$ separately  
 $I_{C}(i,j) = corr(E_{C}(i,:), E_{C}(j,:))$
 where $E_{C}(i,:)$ and $E_{C}(j,:)$ are the expression levels of genes $i$ and $j$ in vector format
 2. To identify gene pairs that exhibit a significant difference in their interaction across the two conditions:  
  rely on conjugate Fisher-inverse Fisher transformation and two criteria(Modulation Test and Modulation Score)
3. Criterion 1: Using Modulation Test 
-  _Assumption: correlation is independent of the condition_  
  - To handle bias from sample sizes $G_{0}$ and $G_{1}$:  
  Project the correlation coefficients to a normally distributed, sample-size-free domain through Fisher transformation:  
  $I_{C}^{F} = F(I_{C},\eta_{C})) = \frac{\sqrt{\eta_{C}-3}}{2}ln\frac{1+I_{C}}{1-I_{C}}$  
  where $\eta_{C}$ is the sample size under condition C.  
  * To estimate the statistical significance of difference in correlation:    
  - Null hypothesis: $H_{0}: \Delta I^{F} = |I_{C=1}^{F}| - |I_{C=0}^{F}| = 0$
  - Hypothesis: $H_{0}: \Delta I^{F} = |I_{C=1}^{F}| - |I_{C=0}^{F}|\ne 0$
  * Using normal distribution of Fisher transformation, the probability density function (PDF) and the cumulative distribution function (CDF) of $\Delta I^{F}$ are used to determine the modulation test p-value directly:  
   - PDF: $\mathcal{f}(\Delta I^{F}) = \frac{1}{\sqrt{\Pi}}\mathcal{e}^{-\frac{1}{4}\Delta I^{F2}}\cdot [1 - erf\ \left(  \frac{\left| \Delta I^{F} \right|}{2}\right)]$
   - CDF: $\mathcal{F}(\Delta I^{F}) = \frac{1}{2} + erf\left( \frac{\Delta I^{F}}{2}\right) - \frac{1}{2}sgn(\Delta I^{F})\cdot \left[ erf\left( \frac{\Delta I^{F}}{2} \right) \right]$
     - where $erf()$ is the Gauss error function and $sgn()$ is the sign function
  * The statistical significance threshold is user-defined and applied directly on the computed raw p-values if `bonf` is set to 0.
  * If `bonf` is set to 1, the threshold is adjusted for multiple hypothesis testing using Bonferroni correction to account for the multiple gene interactions.
  * If p-value is $`\le`$ the significance threshold, the null hypothesis that the condition has no effect on that gene pair is rejected and the interaction is considered significant. 
 4. Criterion 2: Using Modulation Score
 - To return to assigned sample size $\eta_{C}$:  
  inverse Fisher transformation  
$`I_{C}^{adj}=\mathcal{F}^{-1}(I_{C}^{F},\eta_{C})=\frac{1}{\sqrt{\eta_{C}-3}}\frac{e^{2I^{F}_{C}}-1}{e^{2I^{F}_{C}}+1}`$
 where $\eta_{C}$ is the user-defined sample size. 
 - Following this transformation, the correlation coefficients sampled from the two populations can used to determine the modulation score: 
$`\Delta I^{adj}=\left|I^{adj}_{C=1}\right|-\left|I^{adj}_{C=0}\right|`$
  - To determine the biological significance of the interaction, a user-defined threshold $\Delta I_{th}$ is used:  
 - Interactions specific to Condition 2:  
 $\Delta I^{adj}\gt \Delta I_{th}$  
 - Interaction specific to Condition 1:  
$\Delta I^{adj}\lt  - \Delta I_{th}$

**Gene Set Application:**
To apply gene set interaction analysis, instead of gene expression $E_{C}$, _gene set enrichment scores_ $ES_{C}$ are used. These scores are obtained as follows:
1. Z-transformation of gene expression data:
$`z_{kn} = \frac{(x_{kn}-\mu_{k}))}{\sigma_{k}}`$ where
- $x_{kn}$ : gene expression data of k-th gene in n-th sample
- $\mu_{k}$ : mean of gene expression in k-th gene
- $\sigma_{k}$ : standard deviation of gene expression in k-th gene
In matrix format: $`Z_{C} = \left\{ z_{kn} \right\}_{C}`$
2. _Gene Set Content Matrix_ $G$:
- create matrix with dimensions S by K, where S is the number of gene sets and K is the number of genes, respectively. 
- if gene set $s\epsilon S$ contains gene $k\epsilon K$:
$`G(s,k)=\frac{1}{n_{s}}`$ where $n_{s}$ is the number of genes in s
- if gene set $s\epsilon S$ does not contain gene $k\epsilon K$:
$`G(s,k)=0`$
3. _Gene Set Enrichment Score_ representing degree of activation for gene set $s\epsilon S$ in a sample $n\epsilon N$ under a given condition $C\epsilon [0,1]$:
- calculated by taking the inner average of all z-scores of the genes in a gene set for one sample:
$`a_{sn}=\frac{1}{n_{s}}\sum_{k\epsilon s}z_{kn}`$ for n-th sample in s-th gene set
In matrix format: $`ES_{C}=G\cdot Z_{C}`$
4. Filtering non-informative gene sets using $L_{0.05}$ criterion:
- _Assumption: standard normal distribution of gene set enrichment scores, by law of large numbers_
- $L_{0.05}$ criterion: $\mp 1.96$ times the standard deviation of enrichment scores used as an informativeness measure for the gene sets
- filter out gene sets whose enrichment scores fall within $L_{0.05}$ boundary for more than %80 of samples, as they are considered non-informative
5. The rest of the steps are the same as above, with $ES_{C}$ replacing $E_{C}$


### Rationale:  


Identifying gene pairs with differential interactions under two conditions, based on the assumption that a condition which is relevant to a biological system significantly impact a network of genes when it is present, but will have a minimal effect when it is absent. 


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

## DGCA-CLI-TOOL

### Rationale: 

This tool is a command-line utility designed as a wrapper around the DGCA package, facilitating Differential Gene Correlation Analysis between two conditions. It aids in identifying significant changes in gene correlation across different biological conditions, supporting advanced biological insights into gene regulatory mechanisms

### Methodology

This section describes the methodology implemented by the CLI tool to perform Differential Gene Correlation Analysis using the DGCA package. The process is structured into several steps, starting from the initial data input to the final output generation, as detailed in below. 

### Workflow of the DGCA Command-Line Tool

#### Requirements:
- Two gene expression files of distinct conditions

#### Output:
- `network.tsv` file containing the differential gene correlation analysis results. A detailed mathematical explanation of the `network.tsv` file's weights can be found in the [README.md](../README.md) file of my CLI tool’s repository.

#### Steps:

1. **Input File:**
   - Takes gene expression data of two conditions as input.

2. **Prepare Inputs for DGCA Package:**
   - Construct a matrix of gene expression values.
   - Create a design matrix specifying the conditions associated with samples.
   - Specify the conditions for comparison.

3. **Execute DGCA:**
   - Run the DGCA analysis using the prepared input matrices from step 2 to generate results.

4. **Format Conversion of Results:**
   - Convert the raw results from DGCA into the required format for the project.

5. **Generate Output File:**
   - Output the final results into a `network.tsv` file which contains the network of differentially correlated genes as computed by the DGCA.

6. **Return Output:**
   - The process returns `network.tsv` containing the results of the differential gene correlation analysis. 

### Parameters:

- `--input_file_1`: Path to the TSV file containing gene expression data for the first condition.
- `--input_file_2`: Path to the TSV file containing gene expression data for the second condition.
- `--output_path`: Output path where the results will be saved. The results file will be named 'network.tsv'.

-----

## CODC-CLI-TOOL

### Rationale


## Add your tools here!
