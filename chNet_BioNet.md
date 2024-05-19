### chNet Algorithm: Differential Network Analysis

#### **Inputs:**
- **Gene Expression Datasets:** Two conditions, $X^{(1)}$ and $X^{(2)}$
- **Tuning Parameter $lambda$:** Controls the level of sparsity and sets the threshold for significance. Example setting: $lambda = 2.825$.

#### **Outputs:**
- **Differential Edges:** Edges that show significant changes between conditions.
- **Differentially Expressed Genes:** Genes that show significant changes in expression levels between conditions.

#### **Process:**

1. **Compute Test Statistics:**
   - **Partial Correlations (`t_ij`):** Calculate using the formula:
    $t_{ij} = \frac{t_{ij}^{(1)} - t_{ij}^{(2)}}{\sqrt{\text{var}(t_{ij}^{(1)}) + \text{var}(t_{ij}^{(2)})}}, \quad 1 \leq i \leq j \leq p$
   - **Expression Levels (`z_i`):** Compute using the formula:
    $z_i = \frac{\bar{x}_i^{(1)} - \bar{x}_i^{(2)}}{\sqrt{\frac{(S_i^{(1)})^2}{n_1} + \frac{(S_i^{(2)})^2}{n_2}}}, \quad 1 \leq i \leq p$


2. **Optimization Problem:**
   Minimize the following objective to find the best fitting \(\theta_{ij}\) and \(\phi_i\):
   $\min_{\theta, \phi} \frac{1}{2} \sum_{i=1}^{p} \sum_{j \neq i}^{p} (t_{ij} - \theta_{ij})^2 + \frac{1}{2} \sum_{i=1}^{p} (z_i - \phi_i)^2 + \lambda 
    \sum_{i=1}^{p} \sum_{j \neq i}^{p} |\theta_{ij}| + \lambda \sum_{i=1}^{p} |\phi_i|$

   Subject to:
     $\sum_{j=1}^{p} |\theta_{ij}| \leq |\phi_i|, \quad \text{for } i = 1, \ldots, p$

3. **Threshold Determination:**
   - **For Genes (`lambda_i`):**
      $\lambda_i = \max \{ |z_i|, \frac{|z_i| + \max_{j \neq i} |t_{ij}| }{2} \}$
   - **For Interactions (`lambda_{ij}`):**
      $\lambda_{ij} = \min \{ |t_{ij}|, \frac{|t_{ij}|}{2} + \frac{|z_i| - \sum_{r : |t_{ir}| > |t_{ij}|} ( |t_{ir}| - |t_{ij}| ) }{2} \}$

4. **Determine Significant Interactions and Gene Expressions:**
   - **Edges** are considered differential if $|\theta_{ij}| \geq \lambda$
   - **Genes** are flagged as differentially expressed if $|\phi_i| \geq \lambda$

#### **Parameters:**
```R
result <- chNet(X = gene_data, group = sample_groups, subsampling = TRUE, R = 20, lambar = 2.825, parallel = TRUE, nCpus = 4)
```

- **X**: A data matrix where rows represent samples and columns represent genes.

- **group**: A vector that defines two groups of samples under comparison. 

- **subsampling**: A logical value indicating whether to run a subsampling process to obtain a weighted matrix. Default is `FALSE`.

- **R**: An integer specifying the number of sub-sampled datasets to be used if subsampling is enabled. The default value is 20.

- **lambar**: A numeric value for the tuning parameter, which controls the sparsity level of the resulting network.

- **parallel**: A logical value that indicates whether the computation should be executed in parallel across multiple CPU cores. 

- **nCpus**: An integer indicating the number of CPU cores to use for parallel execution. 

#### **Returns:**
- **diff.edge.weight**: The estimated weighted differential network.
  
- **diff.edge**: The adjacency matrix of the estimated differential network.
  
- **diff.gene**: The adjacency matrix of the estimated differentially expressed genes.
  
- **Diff.net**: The estimated differential network across all genes.
  
- **Diff.net.connected**: The estimated differential network considering only connected genes.


#### **Rationale:**
Using the calculated thresholds $lambda_i$ and $lambda_{ij}$, genes and edges that exceed these values are classified as differentially expressed (Diff) or non-differentially expressed (Non-diff), respectively. This approach helps to isolate the most impactful genetic changes and interactions that differentiate the two conditions.


