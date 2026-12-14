# PEREGRINE V7 preprocessing and full integration

For the GTEx v11 and GRCh38 build, use the [v11 input, run and comparison guide](docs/GRCH38_V11.md) and [change log](CHANGELOG_V11.md).

This branch combines V7 preprocessing and downstream PEREGRINE linking on GRCh37. Run it first with the exact archived exon and TSS annotations, then with the V7-generated annotations and compare the links. Earlier checks found differences in the annotation records. The full link comparison measures their effect.

The root runner reads V7 from `pre-processing/` and the downstream stages from `code/`. It uses a separate workspace for inputs, the Python environment, and results, and stages the files needed by the legacy downstream readers for each run.

## 1. Releases and coordinates

| Input | Version and coordinate convention |
| --- | --- |
| GTEx | **GTEx Analysis V7**, 48 tissues for eQTL, **GRCh37/hg19**, with variant IDs ending in `_b37`. GTEx used GENCODE v19. [GTEx release history](https://gtexportal.org/home/releaseInfoPage) |
| Ensembl annotations | `Homo_sapiens.GRCh37.87.gtf.gz`, **Ensembl release 87 on GRCh37**. The GTF uses 1-based inclusive coordinates. V7 carries the numeric exon coordinates and TSS positions into the legacy-shaped text outputs. [Ensembl GRCh37 archive](https://grch37.ensembl.org/) |
| ENCODE linear TAD | `ENCFF274VJU.bed` and `ENCFF588KUZ.bed`, the boundary and TAD files used in the original hg19 workflow. [Original TAD instructions](https://github.com/USCbiostats/PEREGRINE_enhancer_gene_links#generating-enhancer-gene-links-from-tad-data) |
| PSYCHIC hierarchical TAD | The source inventory contains nine human hg19 BEDs and eight mouse mm9 BEDs at the `enh_1e-4` threshold. The human run uses the nine human files. [PSYCHIC study and data availability](https://pmc.ncbi.nlm.nih.gov/articles/PMC5740158/) |
| ChIA-PET and enhancer catalog | Use the archived hg19 inputs. Enhancers and Mango anchors use BED interval conventions. Preserve the ChIA gene table’s archived coordinates and strand values. [Original ChIA-PET instructions](https://github.com/USCbiostats/PEREGRINE_enhancer_gene_links#generating-enhancer-gene-links-from-chia-pet-data) |

The human pipeline uses **GRCh37/hg19**. UCSC `hg17` corresponds to NCBI Build 35. PANTHER 17 is a separate release number. Use the exact archived `pantherGeneList.txt` for the baseline and record its release if known. [UCSC assembly table](https://genome.soe.ucsc.edu/FAQ/FAQreleases.html) · [PANTHER PEREGRINE downloads](https://data.pantherdb.org/ftp/peregrine_data/)

V7 `TSSgenesbed` and converted eQTL files use point records with equal start and end. V7 `promoters_600bp.bed` uses intervals. The archived Python TSS generator also emits point records. The original Perl README describes 600 bp promoter intervals under the TSS filename. Compare the actual file and consumer in the downstream commit before switching profiles.

## 2. Prepare the workspace

Run this from the assembled Git checkout. Set `PEREGRINE_WORK` to a writable directory outside the checkout. On CARC, use your scratch path and load Python 3.11 and BEDTools before starting. On a Mac, install both tools first.

```bash
export PEREGRINE_REPO="$(git rev-parse --show-toplevel)"
export PEREGRINE_WORK="$HOME/peregrine-v7-run"
export PEREGRINE_RUNNER="$PEREGRINE_REPO/run_peregrine_v7.sh"

(
  set -euo pipefail
  mkdir -p "$PEREGRINE_WORK"
  cd "$PEREGRINE_WORK"
  mkdir -p data/raw/annotations data/processed data/reference/chia_pet/mango
  command -v python3.11
  bedtools --version
  python3.11 -m venv venv
  venv/bin/python -m pip install 'pip>=25.3'
  venv/bin/python -m pip install --build-constraint "$PEREGRINE_REPO/code/build-constraints.txt" \
    -r "$PEREGRINE_REPO/code/requirements.txt" -r "$PEREGRINE_REPO/pre-processing/requirements.txt"
  venv/bin/python -m pip check
  venv/bin/python -m pip freeze > environment.freeze.txt
)
```

The workspace holds `data/raw/` for original downloads, `data/processed/` for V7 output, `data/reference/` for separately supplied files, and `runs/` for per-run staging and results. The downstream dependency pins come from `code/requirements.txt`. The V7 requirements add Requests to the same environment. [pip build constraints](https://pip.pypa.io/en/stable/user_guide/#build-constraints)

## 3. Scripted downloads

```bash
bash "$PEREGRINE_RUNNER" "$PEREGRINE_WORK" download
```

| Resource | Acquisition and expected path under `data/raw/` |
| --- | --- |
| GTEx V7 significant pairs | V7 downloads the [significant-association archive](https://storage.googleapis.com/gtex_analysis_v7/single_tissue_eqtl_data/GTEx_Analysis_v7_eQTL.tar.gz) to `gtex/GTEx_Analysis_v7_eQTL.tar.gz` and extracts 48 `*.v7.signif_variant_gene_pairs.txt.gz` files to `gtex/GTEx_Analysis_v7_eQTL/`. The portal archive also contains eGenes. The current downstream eQTL reader uses the significant-pair files. [GTEx downloads](https://gtexportal.org/home/downloads/adult-gtex/) |
| Ensembl GRCh37.87 GTF | The runner downloads the [release-87 GTF](https://ftp.ensembl.org/pub/grch37/release-87/gtf/homo_sapiens/Homo_sapiens.GRCh37.87.gtf.gz) to `annotations/Homo_sapiens.GRCh37.87.gtf.gz` and tests the gzip stream before renaming the temporary file. |
| ENCODE boundaries and TADs | V7 fetches [ENCFF274VJU](https://www.encodeproject.org/files/ENCFF274VJU/) and [ENCFF588KUZ](https://www.encodeproject.org/files/ENCFF588KUZ/) by accession and decompresses the payloads to `encode/ENCFF274VJU.bed` and `encode/ENCFF588KUZ.bed`. |
| PSYCHIC | V7 tries the 17 filenames pinned in `pre-processing/preprocess/download.py` and saves them in `psychic/`. PSYCHIC can exit cleanly even when some of the nine human files are missing. Always check that all nine are present before you continue. [PSYCHIC supplementary downloads](https://www.cs.huji.ac.il/w~tommy/PSYCHIC/) |

If a download fails, just copy the file from a previous good run into the expected path. Move any incomplete files out of the way first — V7 skips anything that already exists. On CARC you can then run offline.

```bash
(
  cd "$PEREGRINE_REPO/pre-processing" || exit 1
  PEREGRINE_WORKSPACE="$PEREGRINE_WORK" \
    "$PEREGRINE_WORK/venv/bin/python" -m preprocess.cli download --steps encode --force
)
```

## 4. Manually supplied resources

Use the exact archived copies of these files. The public links are only for orientation — do not substitute newer PANTHER or UniProt releases yet, or the comparison will no longer be fair.

| Required location under `data/reference/` | What to obtain |
| --- | --- |
| `CREbedDBenhancers_10092018` | The exact hg19 enhancer catalog used by the baseline. Stage a single readable, headerless BED4 file with chromosome, start, end, and enhancer ID. If the archive contains a directory at that name, identify the actual BED4 inside it. The project provides a public `PEREGRINEenhancershg19` export. Verify the content and IDs before substitution. [PEREGRINE data](https://data.pantherdb.org/ftp/peregrine_data/) |
| `pantherGeneList.txt` | The archived PANTHER long-ID to Ensembl gene-ID map. The first column contains the PANTHER long ID and the second the Ensembl gene ID. [PANTHER 17.0 release files](https://data.pantherdb.org/ftp/sequence_classifications/17.0/) |
| `UP000005640_9606.idmapping` | The archived human UniProt reference proteome mapping. The hierarchical TAD reader uses accession, ID type, and ID value, including `Gene_Name`, `HGNC`, and `Ensembl` rows. Record the archived release if known. [UniProt human reference proteome](https://www.uniprot.org/proteomes/UP000005640) |
| `chia_pet/hg19genes.txt` | The archived GRCh37 six-column gene table. The first six tab-separated fields are gene stable ID, TSS, gene end, gene start, strand (`1` or `-1`), and chromosome without the `chr` prefix. V7’s generated gene table has four fields and different TSS selection. [Ensembl GRCh37 BioMart](https://grch37.ensembl.org/biomart/martview/) |
| `chia_pet/mango/*.interactions.fdr.mango` | The six processed hg19 interaction files selected by the validated run. Use the archived files and inventory. ENCODE has the upstream POLR2A assays for [HCT116](https://www.encodeproject.org/experiments/ENCSR000BZX/), [K562](https://www.encodeproject.org/experiments/ENCSR000BZY/), and [MCF7](https://www.encodeproject.org/experiments/ENCSR000CAA/). Recovering processed files from raw reads is a separate [Mango](https://github.com/dphansti/mango) workflow. |
| `chia_pet/samples.tsv` | The active sample manifest. Copy it from the validated run or reconstruct it from the inventory, with the four columns below. Adjust relative Mango paths to the current manifest location. |
| `legacy-annotations/exons_genes.txt` and `legacy-annotations/TSSgenesbed` | The exact archived annotations for the `legacy` run and for comparing V7. The `v7` downstream profile reads the generated annotations from `data/processed/annotations/`. |

Keep the **exact `code/tissuetable_10092018.txt` exported from the integration commit**. It is the versioned tissue and cell-type ID lookup. Record its checksum with the inputs.

This creates a matching manifest if you have the six Mango files. If the archived `samples.tsv` uses different sample or protein labels, keep the archived version instead.

```bash
(
  set -euo pipefail
  cd "$PEREGRINE_WORK/data/reference/chia_pet"
  test ! -e samples.tsv
  printf '%s\t%s\t%s\t%s\n' sample_id cell_type target_protein mango_file > samples.tsv
  for sample in HCT116_POLR2A K562_POLR2A_rep1 K562_POLR2A_rep2 \
      MCF7_POLR2A_rep1 MCF7_POLR2A_rep3 MCF7_POLR2A_rep4; do
    cell=${sample%%_*}
    printf '%s\t%s\t%s\t%s\n' "$sample" "$cell" POLR2A \
      "mango/$sample.interactions.fdr.mango" >> samples.tsv
  done
)
```

Mango rows are headerless TSV with eight fields: two chromosome/start/end anchors, PET count, and p-value. The ChIA input preflight validates the manifest, gene table, and specified interactions before linking. Relative interaction paths resolve from the manifest’s directory.

## 5. Check downloads and record provenance

```bash
bash "$PEREGRINE_RUNNER" "$PEREGRINE_WORK" check-downloads
```

The check reads the GTF and all 48 GTEx gzip streams through EOF, checks the GTF assembly header and GTEx columns, and checks the first variant’s build suffix in each tissue. It validates interval columns for ENCODE and the nine human PSYCHIC files. At this stage the original PSYCHIC files may contain negative coordinates.

Write a deterministic inventory for the files actually supplied, including the exact tissue table. When a trusted archived SHA-256 manifest is available, compare the digests for matching relative paths before running.

```bash
(
  set -euo pipefail
  cd "$PEREGRINE_WORK"
  find -L data/raw data/reference "$PEREGRINE_REPO/code/tissuetable_10092018.txt" -type f -print0 |
    xargs -0 shasum -a 256 | LC_ALL=C sort -k2 > inputs.sha256
  shasum -a 256 -c inputs.sha256
)
```

Record the archive or accession, source release, assembly where relevant, and checksum for manually supplied resources alongside the source commit and `environment.freeze.txt`.

## 6. Preprocess and check outputs

```bash
bash "$PEREGRINE_RUNNER" "$PEREGRINE_WORK" preprocess
bash "$PEREGRINE_RUNNER" "$PEREGRINE_WORK" check-preprocessing
```

The runner executes the V7 unit test and environment check, then calls the existing V7 CLI with `all --offline --gtf … --steps gtex,encode`. That produces the annotations, converted GTEx files, and formatted ENCODE files. It calls V7 `psychic --dir … --outdir …` separately so cleaned human files and discarded rows go to `processed/psychic/` and future runs read the original BEDs.

| Output under `data/processed/` | Check and downstream use |
| --- | --- |
| `annotations/exons_genes.txt` | Eight fields and valid coordinates. The `v7` profile stages it for eQTL exon filtering. Compare exon coverage and multiplicity by gene against the legacy input. |
| `annotations/TSSgenesbed` | Four-field point records. The `v7` profile stages it for the linear TAD reader. V7 uses gene-level strand endpoints. Compare coordinate and gene multiplicities with the exact baseline. |
| `annotations/{genes_from_gtf.tsv,exons_from_gtf.tsv}` and `promoters_600bp.bed` | Inspect annotation provenance and strand-specific promoter geometry. V7 clips negative promoter starts. The archived ChIA runner uses its own gene table and promoter logic. |
| `eqtl/*.v7.signif_variant_gene_pairs.bed` | 48 five-field files with `b37` variant IDs and point coordinates. The legacy eQTL stage still reads the raw significant-pair gzip files and performs its own conversion and filtering. |
| `tad/ENCFF{274VJU,588KUZ}.bed` | Check formatting and record counts. The staging runner supplies the raw accessions to the legacy TAD stage, which applies its own transformation. |
| `psychic/nn_*.bed` and `psychic/tossed_*.bed` | Confirm kept intervals are nonnegative and the kept/discarded counts sum to the original record count. Legacy hierarchical TAD still reads the original human filenames and applies its own negative-coordinate filter. |

Expect differences between the archived exon/TSS files and the V7-generated ones even on the same assembly. Sort both sides before you compare them with `comm` and keep the difference files.

```bash
(
  set -euo pipefail
  cd "$PEREGRINE_WORK"
  mkdir -p comparisons
  export LC_ALL=C
  for name in exons_genes.txt TSSgenesbed; do
    sort "data/reference/legacy-annotations/$name" > "comparisons/$name.legacy.sorted"
    sort "data/processed/annotations/$name" > "comparisons/$name.v7.sorted"
    comm -23 "comparisons/$name.legacy.sorted" "comparisons/$name.v7.sorted" \
      > "comparisons/$name.legacy-only"
    comm -13 "comparisons/$name.legacy.sorted" "comparisons/$name.v7.sorted" \
      > "comparisons/$name.v7-only"
    wc -l "comparisons/$name.legacy-only" "comparisons/$name.v7-only"
  done
)
```

## 7. Process and validate the downstream run

```bash
bash "$PEREGRINE_RUNNER" "$PEREGRINE_WORK" process legacy
bash "$PEREGRINE_RUNNER" "$PEREGRINE_WORK" process v7
```

Each run gets its own directory under `runs/`. The runner stages a temporary copy of the downstream code, links the inputs where the old scripts expect them, and runs the ChIA preflight before calling `steps.sh`. The stages run in order: eQTL, hierarchical TAD, ChIA-PET, then linear TAD.

Preserve `peregrine.log` and verify the outputs listed below. The runner requires a successful exit, checks output presence, prints row counts, and checks the four-column ChIA schema with assay ID `1`.

| Output under the printed results directory | Validation |
| --- | --- |
| `eQTL/linksDBeqtl` and `eQTL/linksDBnumeqtl` | Compare rows and distinct enhancer/gene/tissue keys. Inspect per-tissue `overlaps` and `unmatched` counts when exon inputs change. |
| `heirarchicalTAD/PSYCHIClinksDB` | Compare record counts and tissue IDs against the archived baseline. Check that expected human basename-derived tissues were processed. |
| `chia_pet/linksDBchia` | Compare enhancer ID, PANTHER long ID, tissue ID, and assay. Resolve differences against the sample manifest, Mango inventory, and tissue table. |
| `tad/linksDBtad` | Compare final enhancer/gene/tissue records and review `tad/selectTAD` if changes appear. Separate changed candidate overlaps from changes in evidence support. |

Equal row counts can hide changed enhancer–gene assignments. Compare both the full records and the distinct keys. Keep the archived annotations until the V7 profile is accepted.

## 8. Run everything

Once the reference files are in place, one command runs the full sequence.

```bash
bash "$PEREGRINE_RUNNER" "$PEREGRINE_WORK" all v7
```

On CARC, stage the inputs first, then run the same runner in offline mode from the compute job.

```bash
bash "$PEREGRINE_RUNNER" "$PEREGRINE_WORK" offline v7
```

Use `legacy` in place of `v7` for the baseline run. Set the runner and workspace to absolute paths in the Slurm script. Save the scheduler exit status and job log with the run outputs.

## 9. Repository layout

`pre-processing/` contains the V7 modules and their standalone entry point. `code/` contains the downstream stages and the exact tissue lookup. Run both from the root `run_peregrine_v7.sh`. Stage READMEs document the original component workflows.

The runner passes the external workspace to V7 and stages a per-run downstream checkout with the inputs at its legacy paths. A full production run with the archived biological datasets still needs verification.

## Source revisions

- V7 source commit: `cecf873feb0e213c6514efce945393f9b3d0cad0`
- V7 source ZIP SHA-256: `19a862b02d86c7353fd6fad5ef37b917e26f9f9118e7b25532bd7feef8bba0d6`
- Full integration source ZIP SHA-256: `dedb3de61da323e5d33b318a280c089819472e9d0fe279d9047699eccd6e2950`
- Tissue lookup SHA-256: `e032a100a2a55217f7a51b32952b0ecb79c16102860619fd341782fe25cf0e90`
