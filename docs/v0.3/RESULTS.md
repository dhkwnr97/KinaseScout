# KinaseScout 0.3.0rc1 development results

[Subsequent exploratory GNN training and frozen ESM-2 evaluation](neural/README.md) left the release decision unchanged. The blocked statuses below describe the original prespecified run.

**Decision — retain the existing policies.** No candidate met the adoption criteria. KiRHub outcome rows remain sealed. The primary construct-specific pocket experiment is blocked. The canonical-pocket experiment below is exploratory and cannot authorize a bundle.

[Paired results](results/report.md) · [All split counts](results/counts.tsv) · [Decisions](results/decisions.tsv) · [Run hashes and permutation distributions](results/receipt.json) · [Locked protocol](protocol.json)

## Population and endpoints

The [PKIS source](https://pubmed.ncbi.nlm.nih.gov/26501955/) and [processed activity table](https://github.com/SpencerEricksen/informers/tree/5fd3934f5789c371026fc9eece1846ff1294122b/data) were reconciled by compound and assay. The two pinned connectivity exceptions are documented in the [contract](07_Data_contract.md). Missing measurements removed 42 compounds with 44 empty cells. Another compound, 44571449, disagreed with the raw data. Both training and test sets excluded these 43 rows. All 192 assay columns were retained.

Leave one of 31 author chemotypes out. Reveal five inhibition values from columns chosen by training prevalence. Select five different assays in one batch. Count a success if any selected inhibition is at least 90%. Of 323 compounds, 113 had a remaining positive and 210 could not yield a hit. Supplied distances produced 43/323 successes (13.31%) or 43/113 among eligible compounds. Morgan produced 41/323 (12.69%) or 41/113. All 62 rows of the [regression fixture](baseline_folds.tsv) agreed. All four full-panel checks matched the [historical totals](01_Development_evidence.md).

## What the extra features changed

Counts below use the same held-out compounds and observations within each fingerprint comparison. The last column uses all 366 compounds grouped by the union of both 0.60 similarity graphs, scored with Morgan.

| Method | Supplied hits | Rescued / lost | Morgan hits | Rescued / lost | Full union hits |
|---|---:|---:|---:|---:|---:|
| square_blend | 43 | 0 / 0 | 41 | 0 / 0 | 91 |
| Empirical, all targets | 45 | 2 / 0 | 43 | 2 / 0 | 89 |
| Canonical pocket one-hot | 46 | 3 / 0 | 43 | 2 / 0 | 89 |
| Family control | 46 | 3 / 0 | 44 | 3 / 0 | 88 |
| Marginal scenario ranking | 35 | 10 / 18 | 37 | 11 / 15 | 71 |
| Greedy scenario ranking | 34 | 10 / 19 | 35 | 11 / 17 | 58 |

The [KLIFS API](https://klifs.net/swagger/) linked 175/192 assays to a single human accession-level canonical pocket with at least 68 standard positions, including all six initial assays. All 323 queries had five mapped observations and 170/187 mapped candidates. A canonical pocket establishes no experimental clone, mutation, partner, ligand exclusion or chain provenance. None had a complete reviewed construct record. Using `--exploratory-proxy` explicitly enables these weaker features. They do not enter the strict gate.

- Supplied distances gained 0.93 percentage points (paired cluster 95% interval 0.00 to 2.46). The equal-series mean gained 0.66 points (0.00 to 1.75). One of 53 rescuable initially negative cases and two of 17 initially positive cases were rescued. Gains came from series 07 and 09. Removing series 03, 05, 07 and 10 together left one additional success.
- Morgan gained 0.62 points (0.00 to 2.04). The equal-series mean gained 0.43 points (0.00 to 1.29). Both gains came from series 07. Removing it erased the gain. Across the 317 compounds below 0.60 in both representations the two baseline counts were 43 and 41 and the exploratory counts were 46 and 43.
- Both one-hot totals matched the higher 95th percentile of 199 distinct within-family shuffles (46 and 43). Neither beat family alone. Neither reached the required seven net successes or preserved the full union baseline. The 323-row restricted union tied at 73 each. The two selectors shared weights, tie rules and budget. Greedy lost one and two successes relative to marginal selection.
- The 10,000 series bootstrap replicates resample fixed paired predictions with seed 20261212. They omit retraining and selection uncertainty. Shuffles are structural controls. The study supplies no independent efficacy estimate. Threshold changes to 80% and 95% regenerate prevalence, disclosure and co-hit labels separately. See [counts](results/counts.tsv).

## Initial assay catalogue review

A post-replay metadata check of the pinned author workbook linked 172/192 source assay labels to supplier rows and 173/192 to HUGO rows. Run `python docs/v0.3/check_catalog.py tmp/study tmp/catalog` to produce a separate review table. Normalization removes punctuation, case and a terminal supplier suffix such as `-002`. The resulting leads do not change the frozen mapping.

| Assay | Accession | Author lot | Product evidence |
|---|---|---|---|
| Aurora.C | Q9UQB9 | 09CBS-1339 | [Carna 05-103](https://www.carnabio.com/profiling_pdf/p122.pdf) · GST, residues 1–275 |
| CLK2 | P49760 | 271879 | [Invitrogen PV4201](https://documents.thermofisher.com/TFS-Assets%2FLSG%2Fcertificate%2FCertificates-of-Analysis%2FCOA_PV4201_2073266C.pdf) · GST, residues 137–498, certificate for a different lot |
| ERBB4 | Q15303 | 32657A | [Invitrogen PV3626](https://documents.thermofisher.com/TFS-Assets/LSG/certificate/Certificates-of-Analysis/COA_PV3626_2011831F.pdf) · GST, residues 708–993, certificate for a different lot |
| KIT | P10721 | 401941Z2A | [Invitrogen P3081](https://www.thermofisher.com/proteins/product/Human-KIT-His-Tag-Recombinant-Protein/P3081) · His, residues 544–976 |
| PLK1 | P53350 | 39441Q | [Invitrogen PV3501](https://www.thermofisher.com/order/genome-database/dataSheetPdf?productId=PV3501&productsubtype=antibody_protein&producttype=antibody&version=Local) · His, full length |
| PYK2 | Q14289 | 33057U | [Upstate 14-567M](https://www.sigmaaldrich.com/US/en/product/mm/14567m) · PTK2B, His, full length |

Current product descriptions and individual certificates provide candidate construct boundaries. No complete matching experimental chain record with aligned residue numbers and a reviewed benchmark ligand exclusion was established for these six assays. This table cannot be substituted for verified structure inputs.

## Input audit and conditional pilots

All nine [local file checksums](local_inputs.tsv) matched. KinConfBench supplied 1,701 chain summaries and nine local CIF files. Chain names are review leads. HuKSA had 226,804 blank fields in its activity table. KinomeMETA had 58,941 rows without a DOI. Neither was treated as additional ground truth. DT-Kinase human train, validation and test headers and checksums passed. The allowed four columns omit row-level pChEMBL and scaffold provenance, so no records were trained on. All 137,962 kinase1000 activity IDs occurred in kinase200.

**GNN.** Of 216,858 kinase200 records, 206,090 passed the WT-label, endpoint and numeric checks and 94,798 also had single-valued provenance fields. These counts precede human, document and overlap clearance. S1 supplied 92 drug names with no verified structure crosswalk. Only S1 names, S2 metadata and the S4 row 9 header were read. External training and effect estimation stopped. [CPU check](check_graph.py) verified finite 64 × 128 outputs for the D-MPNN and fingerprint encoders on real structures. The five-way training and readout test used synthetic labels. No real transfer performance is claimed.

**ESM.** The verified coverage gate requires at least five initial and 96 total reviewed constructs. Both counts were zero. Domain offset and token pooling were tested on synthetic arrays. No weights were fetched. The optional adapter accepts numeric, frozen, last-layer embeddings from [ESM-2 35M](https://huggingface.co/biohub/esm2_t12_35M_UR50D). It does not run a remote embedding service.

## Reproduce

Use the exact [source tree layout](07_Data_contract.md) and a fresh output path for each step. Install the development environment with `uv sync --locked --group audit --all-extras`. The protocol parser accepts the frozen JSON values with formatting and key-order changes only. Keep the sibling fixture files. Commands below use the activated environment.

```sh
kinasescout audit-inputs --root . --protocol docs/v0.3/protocol.json --out tmp/audit
kinasescout prepare-targets --audit tmp/audit --ids tmp/audit/public_ids.txt --cache tmp/klifs --allow-network --out tmp/targets
kinasescout study --audit tmp/audit --targets tmp/targets --protocol docs/v0.3/protocol.json --modules core,esm,gnn,batch --exploratory-proxy --out tmp/study
```

For offline replay replace `--allow-network` with `--offline`, retain the same IDs and cache, and choose a new output directory. Omit both IDs and cache for a strict local-only mapping. Live provider responses may change. Compare the receipt before interpreting a rerun. The local RC cache is `tmp/klifs03`. No provider data is shipped. The CPU study took 62.5 seconds with 190.4 MiB peak process memory. The initial and offline runs had identical recommendation, paired outcome and summary hashes. Individual run identifiers and fold provenance keys change. Keep `predictions.jsonl`, `folds.jsonl`, `paired.tsv` and source records locally.

- `prepare-targets --mapping reviewed.tsv` consumes the fields in [the structure contract](03_Physics_and_structure.md) plus `pocket, residues, resolution, dfg, alpha_c, ligand_check`. Use 85 characters and 85 comma-separated residue numbers with optional insertion letters, using a hyphen for each gap. Only reviewed `verified` rows with `no_ligand` or `excluded_all_pkis1` qualify. Reviewers must establish the ligand exclusion and clone match upstream. The software checks these attestations and selects by coverage, resolution, PDB and chain.
- `study --esm-cache DIR` expects `domains.tsv` with assay_id, uniprot, isoform, sequence, sequence_sha256, model, revision, license, layer, mode, tokenizer, weights_sha256, dtype and sha256. Each file is named SEQUENCE_HASH.npy. Supply full domain coordinates and two special tokens. Review the [cached input checks](../../src/kinasescout/research/esm.py).
- `study --gnn-curation DIR` requires `kirhub.tsv` with drug, smiles, status and source_url plus `assays.tsv` with source, doc_id, AID, accession, taxon, construct, status, use, independent_of, evidence_url and license. See [review and exclusion checks](../../src/kinasescout/research/curation.py). Only audited, licensed, independent, single measurements enter the scaffold split. PyTorch is a separate optional installation. The local CPU tests used 2.15.0+cpu. No automatic subscription or external computation occurs.

## AlphaFold Kinome

For noncommercial research only, save the [Q96FF9 kinase annotation response](https://alphafold.ebi.ac.uk/api/kinase-annotations/Q96FF9) and [UniProt FASTA](https://rest.uniprot.org/uniprotkb/Q96FF9.fasta) as `tmp/afk-Q96FF9.json` and `tmp/afk-Q96FF9.fasta`. Review the [separate AFK terms](https://alphafold.ebi.ac.uk/download). The offline adapter uses canonical coordinates and the protein identity of [CHEMBL1962097](https://www.ebi.ac.uk/chembl/explore/assay/CHEMBL1962097). This identity does not verify the assay construct for pocket modeling.

```sh
python docs/v0.3/check_afk.py tmp cases/_annotations/sororin
```

Run the [plugin example](../../README.md#install-a-local-assistant-plugin) and request the registered dataset `sororin`. A public reference example (16236469, no observed values) selected PLK1 among the five assays. Sororin T105 listed PLK1 with pair score 0.67 and site confidence 4.06. No explicit rank was supplied. The saved ranking checksum stayed unchanged. The example tests a data join and cannot establish that the compound modulates this phosphorylation event. Never redistribute the annotation cache with the code.
