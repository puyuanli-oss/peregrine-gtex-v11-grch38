# PEREGRINE GTEx v11 and GRCh38

Use the v11 launcher to stage human GRCh38 inputs and generate all four assay outputs. The root v7 launcher and its V7 inputs remain the baseline for rerunning GRCh37.

## Input manifest

Copy `peregrine_v11.inputs.example.json` and enter the paths and assemblies of your actual data. Relative paths are relative to that JSON file. List every experiment and tissue to include. The example demonstrates one sample per input type.

| Key | Input contract |
| --- | --- |
| `gtf` | Human GENCODE v47 GRCh38 GTF or GTF.gz. The parser checks the build in the header and canonical chromosome bounds. GENCODE v47 corresponds to the GTEx v11 gene annotation. |
| `gtex` | Published GTEx v11 cis-eQTL TAR or an extracted directory of `*.v11.eQTLs.signif_pairs.parquet`. The reader recurses through subdirectories and requires exactly one member per selected tissue. |
| `panther`, `tissues` | Omit `panther` to use the bundled PANTHER 20 mapping, or give a plain-text or gzip override. Start the required tissue TSV from `code/tissuetable_10092018.txt` and preserve existing tissue IDs while adding any missing v11 tissues. |
| `hgnc` or `uniprot` | Omit both to use the bundled human UniProt file for PSYCHIC. To override it, specify an approved HGNC TSV or a UniProt ID mapping in plain text or gzip format. The HGNC reader accepts the original export and the current HGNC complete-set header layouts. |
| `enhancers` | Headerless BED4 with durable enhancer IDs. To compare against your converted v7 archive, one option is its `final_grch38/coordinate_reference/CREbedDBenhancers.hg38.bed`, declared as GRCh38. |
| `psychic` | One or more human BED4 samples, with explicit `sample_id`, `tissue` and `species`. Keep the original gene-symbol and p-value field. |
| `btad`, `ttad` | One or more BED5 samples of each format, with explicit `sample_id` and `tissue`. bTAD names contain both boundary intervals as `name|build|chr:start-end___name|build|chr:start-end`. tTAD accepts an ordinary name or a single embedded interval. |
| `chia` | One or more significant eight-column MANGO interaction files, with explicit `sample_id`, `cell_type` and `target_protein`. Column 7 is PET count. Column 8 is the stored probability. |
| `chain` | UCSC `hg19ToHg38.over.chain.gz` when any coordinate input is declared GRCh37. The launcher checks the primary chromosome sizes in the chain headers and the chr1 direction. |

The [bundled reference notes](../reference-data/README.md) describe the supplied files, the ambiguity policy, and the GitHub update steps. Remove existing `panther` and `hgnc` or `uniprot` entries from your manifest to select the bundled pair for a new run.

Every coordinate-bearing track declares `path` and `assembly`. Supply `GRCh37` or `GRCh38`, or the corresponding `hg19` or `hg38` alias. The default input convention is `coordinates: "bed"` for zero-based half-open intervals. Use `"one-based-closed"` only if the source uses that convention. ENCODE entries can declare `embedded_coordinates` if the coordinates in their names use a different convention. For a BED6 or larger input, explicitly prepare the required columns while retaining the metadata the assay reads.

The converter requires aligned endpoints and at least 95% chain coverage of each interval, with a unique target placement. Input intervals may span alignment gaps. Both MANGO anchors must map. Boundary TADs must preserve coherent order and orientation on the same chromosome. Rejected records are written with the source line number and reason. A sample with zero usable rows stops preparation. A chain projection moves features and preserves their evidence labels. A native assay reanalysis can give a different set of features.

BED coordinates alone cannot identify the source genome or species. Use the assembly from the input’s verified provenance. The current annotation and v7 bTAD chromosome inventory covers autosomes, X and Y. The manifest controls which experiments are represented in the results.

References. [GTEx v11 cis-QTL data schema](https://storage.googleapis.com/adult-gtex/bulk-qtl/v11/single-tissue-cis-qtl/README_eQTL_v11.txt) · [GENCODE release 47](https://www.gencodegenes.org/human/release_47.html) · [UCSC chain format](https://genome.ucsc.edu/goldenPath/help/chain.html) · [UCSC hg19-to-hg38 chain](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz) · [Caitlin’s PEREGRINE workflow](https://github.com/USCbiostats/PEREGRINE_enhancer_gene_links)

## Run on CARC

Use the working PEREGRINE Python environment under Python 3.11 and load the BEDTools module available on CARC. From this checkout, install the additional v11 dependency.

```bash
module load bedtools2/2.31.1
bedtools --version
/path/to/venv/bin/python -m pip install -r pre-processing/requirements-v11.txt
/path/to/venv/bin/python -m unittest discover -s tests -v
```

For a fresh environment, first follow the base environment instructions in the root README, then install the v11 dependency. Use a writable scratch location for the run directory. The run retains staged inputs, rejection logs and assay intermediates.

```bash
/path/to/venv/bin/python run_peregrine_v11.py prepare /path/to/my-inputs.json /scratch/path/v11-run
/path/to/venv/bin/python run_peregrine_v11.py check /scratch/path/v11-run
/path/to/venv/bin/python run_peregrine_v11.py process /scratch/path/v11-run
```

`all MANIFEST RUN` combines preparation and processing. Prepare in a new run directory. If processing fails, correct the environment or installation and retry `process` on the same prepared inputs. To change any input, prepare in a new run directory. The launcher checks output IDs against the staged references and publishes completed results together under `RUN/results`. Review `RUN/preprocessing_manifest.json`, `RUN/rejected/`, `RUN/results/link_counts.json` and `RUN/results/eQTL/eqtl_v11_audit.tsv` before interpreting link count changes.

## What each assay retains

| Assay | Rule and deliverable |
| --- | --- |
| eQTL | Filter to PANTHER genes, exclude a variant whose first reference base overlaps any exon of its own gene on the same chromosome, and link through enhancer overlap. Native GTEx variant IDs are retained. `linksDBeqtl` gives variant-level links and `linksDBnumeqtl` counts distinct variants per enhancer, gene and tissue. |
| PSYCHIC | Require 90% of the enhancer to overlap a PSYCHIC prediction. Resolve its approved gene symbol to PANTHER using HGNC, then UniProt, then Ensembl where needed. Preserve the source p-value and sample tissue code in `PSYCHIClinksDB`. |
| ChIA-PET | Keep the original 50% overlap rule for either side of the overlap and link promoter and enhancer through paired interaction anchors. Preserve the original four-field `linksDBchia` assay schema. |
| Ordinary TAD | Compute bTAD boundary midpoints, retain tTAD intervals, and use 90% feature overlap for enhancers and promoters. Join within a sample and tissue. Retain pairs also supported by eQTL, PSYCHIC or ChIA-PET and publish `linksDBtad`. |

ChIA-PET and ordinary TAD share one set of PANTHER-eligible 600 bp upstream promoter windows. The v11 transcript rule is MANE Select, then Ensembl canonical, then most upstream transcript. A gene feature is the fallback. The original BioMart workflow used a different selection rule. v11 retains all canonical exon features and treats their coordinates as one-based closed for exon exclusion. The enhancer intersection receives one-base BED intervals. These choices can legitimately shift edge cases compared with a v7 output that was lifted after linking.

## Compare with your already converted v7 output

Extract the converted v7 archive. Use its `final_grch38` directory or its `associations` subdirectory.

```bash
/path/to/venv/bin/python compare_link_outputs.py \
  /path/to/final_grch38 /scratch/path/v11-run/results \
  --json comparison.json --differences differences.tsv
```

By assay, the comparator uses distinct enhancer ID, PANTHER gene ID, tissue ID and assay keys. It reports the shared keys, keys unique to each run and Jaccard similarity. It accepts a reviewed, one-to-one enhancer ID crosswalk via `--v7-enhancer-map` if the catalogs use different IDs. Use consistent gene and tissue ID namespaces on both sides.

This is a release-level comparison of links. It excludes variant identity, p-value, coordinate and variant-count differences from the equality key. Inspect those fields separately when explaining why a shared link changed strength. Use the supplied v7 mapping reports to establish the baseline coordinate coverage.

See [CHANGELOG_V11.md](../CHANGELOG_V11.md) for the implementation record and validation limits.
