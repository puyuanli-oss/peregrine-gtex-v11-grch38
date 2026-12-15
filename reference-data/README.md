# Bundled PEREGRINE v11 references

These are the two supplied gzip files. Their compressed bytes are identical to the supplied copies.

| File | Contents | SHA-256 |
| --- | --- | --- |
| `panther_ensg_gene_list_20.tsv.gz` | Human PANTHER mapping supplied as version 20 | `9a226fe12e27c634d61f263df4872aa9027f4fd2ceb6b8b9b6ccccc98098917f` |
| `UP000005640_9606.idmapping.gz` | Human UniProt reference proteome UP000005640, taxonomy 9606. The supplied file lacks a release stamp. | `f97d055ee9c66a470aac9827c6e1e52681007e8a3fc063ad8ee0bc132ef4b9c6` |

Reference sources. [PANTHER Classification System](https://www.pantherdb.org/) · [UniProt human reference proteome](https://www.uniprot.org/proteomes/UP000005640) · [UniProt terms and data license](https://www.uniprot.org/api-documentation/)

V11 uses the bundled PANTHER file when the manifest omits `panther`. It uses the bundled UniProt file when the manifest omits both `hgnc` and `uniprot`. Explicit paths take precedence. Preparation verifies bundled checksums and writes the plain-text references inside the run directory.

## Identifier handling

PANTHER preprocessing expands each comma-separated ENSG list into individual pairs and preserves the full PANTHER long ID. The attached export contains 22,652 pairs across 22,400 ENSGs. The single-ID lookup for eQTL, ChIA-PET, promoter filtering, and ordinary TAD contains 22,225 ENSGs. An audit in `rejected/panther_ambiguous_ensg.tsv` lists all 427 candidate rows for the 175 ENSGs with multiple PANTHER matches. The supplied UniProt file supports each candidate, which leaves those ties unresolved.

PSYCHIC receives the full candidate table and uses its existing HGNC, UniProt, then ENSG priority. At the first priority with matches, the resolver requires a single PANTHER ID. This permits independent identifier evidence even for a gene excluded from the single-ID lookup. The staged UniProt mapping preserves all source records and source order. The combined input manifest records pair checks and raw and staged checksums.

## Add the update to the existing GitHub repository

Extract the update ZIP. Copy the changed paths below from its project folder into the matching paths in your existing local checkout.

- `run_peregrine_v11.py`
- `code/heirarchicalTAD/heirarchicalTAD.py`
- `pre-processing/preprocess/reference_mappings.py`
- `peregrine_v11.inputs.example.json`
- `docs/GRCH38_V11.md`
- `reference-data/`
- `tests/test_reference_mappings.py`

Use Terminal to stage and commit the update, then push to the existing origin.

```bash
git add -- run_peregrine_v11.py code/heirarchicalTAD/heirarchicalTAD.py \
  pre-processing/preprocess/reference_mappings.py peregrine_v11.inputs.example.json \
  docs/GRCH38_V11.md reference-data tests/test_reference_mappings.py
git diff --cached --stat
git commit -m "Bundle PANTHER 20 and UniProt references for PEREGRINE v11"
git push origin HEAD
```

Keep the data files compressed when adding them to Git. The UniProt gzip is 25.9 MiB and can be pushed with ordinary Git. [GitHub file size limits](https://docs.github.com/en/repositories/working-with-files/managing-large-files/about-large-files-on-github)
