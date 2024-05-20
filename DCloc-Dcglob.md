Paper by Bockmayr et al. (https://doi.org/10.1186/1752-0509-7-78)

# Methodology:
For a series of correlation thresholds $T$

1. Computes Pearson's Correlation Matrix for conditions A and B

2. Constructs the Correlation Network for both conditions for each threshold $t \in T$

## DCloc
3. - For each gene, selects set of neighbors in correlation networks of condition A and B
   - calculates the topological dissimilarity between the neighborhoods
   - topological dissimilarity $d$ between two networks is defined as the number of common next neighbors in both networks divided by the total number of next neighbors

4. - averages the topological dissimilarity $d$ of each gene over the correlation thresholds $T$
   - a larger $d$-value corresponds to a stronger correlation
5. returns list of differentially correlated genes with $d$ larger than threshold $dthresh$ 


## DCglob

3. - decomposes the networks into connected components containing 3 or more genes
   - removes genes contained in a connected component for both networks
   - builds subnetworks with remaining genes
   - genes remaining in correlation clusters for one of the conditions considered differentially correlated

4. - selects genes that are members of connected components in only one of the networks over large interval of the correlation thresholds $T$
   - converts interval to $p$-value
   - $p$-value measures strength of differential correlation
   - a smaller $p$-value corresponds to a stronger correlation

5. returns list of differentially correlated genes with $p$-vlue below threshold $pthresh$

# Rationale:
Identification of differentially correlated genes by comparing the local or global topology of correlation networks between two conditions. By iterating over a series of correlation thresholds, the detection of different kinds of correlation changes at the same level of significance is possible ; e.g. strong changes of few genes or moderate changes of many genes. 

# Parameters:

## DCloc
- dthresh: threshold of topological dissimilarity to select differentially correlated genes
## DCglob
- pthresh: threshold of $p$-value to select differentially correlated genes