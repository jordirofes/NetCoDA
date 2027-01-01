# NetCoDA

**Integrating quantitative proteomics with protein–protein interaction networks to identify coordinated protein abundance changes.**

NetCoDA is an R package for analyzing quantitative proteomics data in the context of protein–protein interaction (PPI) networks. Changes in protein abundance are usually assessed one protein at a time. Because proteins often act together in complexes and pathways, however, a biologically relevant response may appear as a coordinated shift across a group of interacting proteins rather than as a strong change in any single protein.

NetCoDA addresses this by mapping quantified proteins onto a PPI network, detecting and annotating network modules, and testing whether their members show coordinated changes in log2 fold-change across experimental contrasts.

## How NetCoDA works

1. **Prepare the input data.** Start with a quantitative proteomics matrix, sample metadata, and protein identifiers in UniProt format.
2. **Create a `NetCoDAExp` object.** `createNetCoDAExp()` combines the protein-by-sample matrix, sample metadata, and protein IDs into a single object for the analysis.
3. **Attach a PPI network.** Supply an interaction network as an edge list or graph. NetCoDA matches the quantified proteins to network nodes by UniProt ID and reports how many proteins are represented in the network.
4. **Detect and annotate modules.** Partition the network into modules using methods such as Leiden or Infomap, consensus clustering, or custom module assignments. Modules can then be annotated with Gene Ontology terms and pathways through g:Profiler2, clusterProfiler, or a custom enrichment function.
5. **Test coordinated changes in log2 fold-change.** For each experimental contrast, NetCoDA tests whether proteins within a module or annotated term show coordinated changes in log2 fold-change, using either a bootstrap Z-test or a binomial test. Log2 fold-changes can be calculated from the quantitative data using limma-style linear contrasts, or pre-calculated log2 fold-changes can be supplied directly. Multiple testing correction is supported.
6. **Explore and export results.** Inspect results for individual contrasts, compare coordinated changes across contrasts, visualize the findings, and export contrast summaries to Excel.

## Input data

- **Quantitative proteomics data.** A normalized, typically log2-transformed matrix with proteins in rows and samples in columns. Protein identifiers must be supplied as UniProt accessions.
- **Sample metadata.** A data frame with one row per sample, including the experimental groups and any other variables used to define contrasts.
- **PPI network.** An edge list or graph of protein–protein interactions whose node identifiers are UniProt accessions. Users provide the interaction network and its source; NetCoDA does not bundle a fixed PPI database.
- **Annotation resources.** Enrichment with clusterProfiler requires the appropriate organism annotation package to be installed. Enrichment with g:Profiler2 requires an internet connection.

## What you get

- A single object containing the experimental data, matched PPI network, detected modules, functional annotations, and contrast-level results.
- Summary tables identifying modules and annotated terms with significant coordinated up- or down-regulation in each contrast, together with the supporting fold changes, statistics, and adjusted p-values.
- Visualizations of fold-change distributions, module scores, term enrichment and overlap, and changes across contrasts.
- A formatted, multi-sheet Excel workbook summarizing the results for each contrast.

## Installation

Install the package from GitHub:

```r
install.packages(c("remotes", "BiocManager"))
remotes::install_github("jordirofes/PPIanalysis")
```

The source repository is currently hosted as `PPIanalysis`; the installed package is `NetCoDA`.

### Optional dependencies

- Infomap-based clustering through the Python implementation requires a Python environment with the `infomap` package, configured for use with reticulate. Other module-detection methods run in R.
- Enrichment through clusterProfiler requires the relevant organism annotation package to be installed separately.

## Documentation

After installation, browse the available vignettes and help pages from R:

```r
vignette(package = "NetCoDA")
help(package = "NetCoDA")
```

Questions and bug reports can be submitted through the [GitHub issue tracker](https://github.com/jordirofes/PPIanalysis/issues).

## Citation

A preprint describing NetCoDA is in preparation. Citation details and a DOI will be added here when it becomes available. Until then, please cite NetCoDA by name and include its version number.

## Development status

NetCoDA is under active development. Features, interfaces, and result formats may change between releases.

## License

NetCoDA is released under the GNU General Public License, version 3 or later. See [LICENSE.md](LICENSE.md) for details.
