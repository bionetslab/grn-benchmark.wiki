# Methodology:
DiNiro serves as an innovative tool developed for direct de novo enrichment and reconstruction of differential single-cell gene regulatory networks (scGRNs) from scRNA-seq data. It comes in a form of web-based interactive tool utilizes gene expression profiles to detect variations in co-expression
patterns for different conditions, which makes it excellent at uncovering molecular regulatory processes.

This is done by:

1) Preprocessing: the data preprocessed to be in the format of (.H5AD) Anndata by doing some preprocessing steps like quality control, normalization, dimensionality reduction and etc.

2) Sample selection: this is done by the user using the web interface for the tool to select two samples either by cluster selection or lasso selection.

3) Subsampling Process: random subsampling to reduce noise 

4) scGRN Construction: done by using GRNBoost2 because of it's scalability and ability to deal with large datasets and RcisTarget to filter the gene regulatory network based on cis-regulatory TF-binding motif enrichment analysis.

5) Alignment and De-noising: to create one comprehensive subsampled based scGRN by filtering out unreliable egjes.

6) Differential Network Analysis: by feeding the subsampled based scGRN to copula function to model the correlation of the pairs in each sample and to identify differential co-expression moduels.  

7) Output: differential modules are visualized with their GO terms in the shape of a table.

# Rationale:
DiNiro proved that it is a good tool to direct de novo enrichment and reconstruction of differential single-cell gene regulatory networks (scGRNs) from scRNA-seq data.It successfully demonstrated it is capability of working on large different datasets under different conditions and uncovering complex gene regulatory networks at single-cell resolution offering details insights about transcriptional regulation.

# Parameters:
- `Significance cutoff` : We use a permutation test to calculate the p-value for every gene-gene interaction found in the results. Here you can specify the cut-off value to reject the null hypothesis, Default = 0.05.
- `Species selection` : We use transcription factors (TFs) when searching for gene regulation. In case you have not uploaded your own TFs of interest, species-specific transcription factor files are used (Here you can specify which file to use).
- `Number of subsamples` : Number of subsamples to derive from each sample in order to generate multiple gene regulatory networks (for denoising purpose), Default = 4
- `Sub-sampling size (%)` :The percentage of cells that will be random subsample from each sample to form the subsamples, Default = 70 %.
- `Number of Modules` : Number of gene modules to keep in the final results. Modules are ignored based on ranking criteria. 
- `Max module size` : The maximum number of genes in a module in order to include it in the results.
- `Occurrence threshold (%)` : To reduce noise, gene regulatory networks are computed multiple times and gene interactions are filtered based on an occurrence threshold (in percentage), Default = 70%.
- `Min module size` : The minimum number of genes in a module in order to include it in the results.
- `Number of Representative Cells per Cluster`.
- `Correlation Cutoff`: to Specify the minimum threshold for co-expression strength to include an edge in the network.