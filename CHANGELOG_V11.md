# PEREGRINE GTEx v11 and GRCh38 change log

Baseline is the supplied `peregrine-v7-full-integration-main (1).zip`, ZIP revision `a17157d319bfc88f3eb6278c6457a3cbdec87454`. The source archive includes `baseline-to-v11.patch`, a unified diff against that baseline, including all added tests and documentation.

## Implementation changes

| File and entry point | Change and reason |
| --- | --- |
| `run_peregrine_v11.py` · `coordinate_source`, `samples`, `load_tissues` | Added a version-specific entry point and explicit inventory for each human data source, build, coordinate convention and tissue. Checks required assets, named samples, both TAD formats, chain direction and tissue codes. |
| `run_peregrine_v11.py` · `prepare` | Stages the shared catalog, sample sheets, mapped assays, exon and promoter annotations, and native v11 pairs in a fresh run. Records source checksums, per-track conversion and rejection counts, annotation policy results, GTEx pair counts and prepared file digests. Handles optional per-track embedded coordinate convention and inventories nested GTEx files. Publishes staging as a unit. |
| `run_peregrine_v11.py` · `check`, `process`, `validate_links`, `main` | Verifies the prepared inventory and hashes, calls the existing processing stages with the v11 input options, and passes all three supporting evidence types to final TAD filtering. Validates the published link schemas, assay codes and enhancer, PANTHER and tissue IDs. Reports zero-link outputs and atomically publishes the result directory and summary counts. Provides prepare, check, process and all modes. |
| `pre-processing/preprocess/grch38_convert.py` · `ChainLiftOver`, `stage_intervals` | Added offline parsing of UCSC chains, source and target build checks, chromosome normalization, BED and one-based input conventions, gap and orientation handling, unique-placement selection, and per-row rejection logs. Covers enhancer BED4, PSYCHIC BED4, bTAD, tTAD and MANGO. Rebuilds both embedded bTAD boundary coordinates and optionally the tTAD name. Keeps a MANGO pair only when both anchors map. |
| `pre-processing/preprocess/annotations_v11.py` · `grch38_features`, `prepare_annotations_v11` | Reads an explicitly GRCh38 GTF, accepts GENCODE chromosome labels, validates canonical chromosome bounds, and preserves stable ENSG identifiers including chrY PAR suffixes. Retains all canonical exon features in 1-based closed notation. Produces the common PANTHER-filtered promoter BED with a deterministic transcript rule and records clipping and selection counts. |
| `pre-processing/preprocess/gtex_v11.py` · `prepare_gtex_v11` | Added Parquet ingestion from an archive or extracted directory, one record stream per tissue, strict schema and release checks, and per-tissue staged output. Preserves original variant IDs and the 1-based variant position without a chr-prefix rewrite on the identifier itself. TAR members are read into a private temporary file. |
| `pre-processing/requirements-v11.txt` | Adds PyArrow for the v11 input path. Base v7 dependency setup is still usable independently. |
| `code/eQTL/eqtl.py` · `run_prepared_v11`, `filter_v11_pairs`, `closed_exon_index` | Adds an explicit v11 mode that consumes staged pairs. Checks build, chromosome, tissue and gene labels, applies PANTHER eligibility, and tests every exon of the target gene on the same chromosome. Sends a one-base BED interval to the enhancer intersection, preserves native variant IDs, and writes both original output schemas plus per-tissue QC. SQLite bounds memory for deduplication and distinct-variant counting. Retains the original raw TSV path as the default. |
| `code/chia_pet/ChIA_PET.py` · `validate_promoters`, `validate_inputs`, `main` | Adds `--promoters` to consume the same checked promoter BED as ordinary TAD. Keeps the legacy six-column input mode and paired-anchor, overlap and output rules. |
| `code/heirarchicalTAD/heirarchicalTAD.py` · `load_samples`, `hgnc_records`, `approve_symbol_links`, `run_samples` | Adds an explicit sample manifest and HGNC TSV or UniProt mapping input. Uses source labels and tissue keys per sample. Resolves approved symbols through HGNC, UniProt and Ensembl, retaining Caitlin’s intended priority and rejecting ambiguous matches. Preserves source p-values and the PSYCHIC output layout. Keeps the default v7 input discovery path. |
| `code/tad/TADorder.py` · `domain_rows`, `load_samples`, `prepare_samples` | Generalizes the original Caki2-only formatter to multiple boundary and linear TAD datasets with explicit tissue labels. Qualifies internal domain IDs by sample to prevent cross-experiment joins. Retains midpoint math, score labels and the default v7 behavior. Ordinary TAD in the v11 runner receives promoter windows rather than point annotations. |
| `compare_link_outputs.py` · `association_root`, `compare_results` | Adds disk-backed comparison of normalized assay link keys. Reads the original result layout and the converted v7 archive’s `associations` layout. Reports matched and unique links, Jaccard similarity and optional row-level differences. Accepts a reviewed one-to-one enhancer ID mapping. |
| `README.md`, `docs/GRCH38_V11.md`, `peregrine_v11.inputs.example.json` | Adds the run guide, example manifest, coordinate and biological rules, and comparison instructions. |
| `tests/test_annotations_v11.py` | Checks GRCh38 build declaration, TSS selection and both ChIA annotation inputs. |
| `tests/test_grch38_convert.py` | Checks a shared locus across assay inputs, mapping ambiguity, chain direction, reverse boundaries, scope validation, paired anchors and preserved source metadata. |
| `tests/test_gtex_v11.py` | Checks release and schema handling, Parquet/TAR equivalence, tissue validation, true BED overlap edges and own-gene exon filtering. |
| `tests/test_psychic_v11.py` | Checks sample metadata, p-value placement, identifier priority, ambiguity and source support. |
| `tests/test_tad_v11.py` | Checks original midpoint behavior, both TAD formats, multiple tissues, and isolation of same-tissue samples with reused domain names. |
| `tests/test_compare_link_outputs.py` | Checks deduplication, four output schemas, baseline archive layout, optional enhancer remapping, and malformed inputs. |
| `tests/test_v11_pipeline.py` | Checks coordinate handoff across all assays, checksum drift, mouse and chain rejection, output referential integrity, and a dependency-gated Parquet-to-final-links fixture. |

## Scientific differences to account for in comparison

- Caitlin’s intended own-gene exon exclusion is applied on the same chromosome, and a variant is excluded when it lies in any of that gene’s exons. The archived code can keep a row when it finds a nonoverlapping exon even if another exon contains the variant. The v7 baseline path retains its historical behavior.
- The GRCh38 annotation uses MANE Select, then Ensembl canonical, then the most upstream transcript, and finally the gene feature. Caitlin’s final result depended on the input BioMart row order. ChIA and ordinary TAD share the same upstream windows in v11.
- GRCh37 assay intervals projected before overlap can produce different links from GRCh37 overlaps projected after linking. Source coordinate conventions, mapping gap thresholds, GTEx releases, sample inventories and gene and tissue crosswalks can all change counts.
- PSYCHIC keeps Caitlin’s approved-symbol lookup and corrects fallback control flow when an approved HGNC key has no PANTHER mapping. Ambiguous mappings remain unmatched.
- The converter permits a reviewable loss of unmapped or ambiguous legacy records. See the rejection report and complete per-track counts for the actual run.

## Validation performed

| Check | Result |
| --- | --- |
| Rebuilt source test suite | 35 passed and 3 skipped. The skipped cases require real PyArrow or BEDTools and the full Python runtime. |
| v7 regression | The original bundled v7 preprocessing test passed. The original v7 launcher also passed shell syntax checking. |
| Processing source validation | 13 Python entry points and two shell scripts passed the repository’s syntax checks. |
| All four assay handoffs | A controlled fixture using staged GTEx rows and a substitute for interval intersection reproduced the expected eQTL, PSYCHIC, ChIA-PET and TAD links through the actual processing scripts. |
| Caitlin Perl fixture comparisons | bTAD and tTAD formatter output matched byte-for-byte in legacy mode. Controlled precomputed-overlap fixtures matched PSYCHIC mapping and reformatting, ChIA partner links and final TAD filtering. Ordinary TAD produced the same unique support links. |
| Real converted v7 association archive | The comparator read the supplied archive and self-compared 2,451,510 eQTL, 1,029,262 PSYCHIC, 2,886 ChIA-PET and 905,233 TAD link keys. Each result had Jaccard 1.0 and zero side-only links. |
| Real v7 enhancer catalog reconciliation | The supplied hg19 and hg38 catalogs contain 1,085,794 and 1,085,538 unique IDs, respectively. The 256 missing IDs reconcile exactly with the archive’s unmapped enhancer list. |

A production run on actual GTEx v11 Parquet and the complete GRCh38 input inventory remains unverified. The working environment lacked PyArrow and BEDTools. The converted v7 archive provides the reference catalog and links for comparison. It does not contain the raw data required for a production v11 run.
