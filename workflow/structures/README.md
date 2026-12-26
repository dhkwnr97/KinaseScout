# Experimental AKT pilot

This adapter verifies a small public snapshot and writes **quality-control data only**. It has no network client, assay outcomes, fitted model or authority to promote a construct. Run it independently from the project root using the root audit group and chem extra. The workflow environment is separate.

## Replay

The original run is local under `runs/v0.5/02/akt-pilot`. Choose an empty output directory. The snapshot remains unchanged. On PowerShell with the project environment already provisioned, run

```powershell
$env:OPENBLAS_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$env:OMP_NUM_THREADS = '1'
$env:KINASESCOUT_AKT_SNAPSHOT = 'runs/v0.5/02/akt-pilot'
.venv/Scripts/python.exe -m workflow.structures.experimental $env:KINASESCOUT_AKT_SNAPSHOT runs/v0.5/02/akt-reproduction
.venv/Scripts/python.exe -m pytest -q workflow/structures/test_experimental.py
```

Without the local snapshot, unset `KINASESCOUT_AKT_SNAPSHOT` to run only data-independent tests. A new snapshot needs a new run ID. A different selected structure set requires explicit review of the pinned IFP request and integration fixtures.

## Inputs and provenance

- `start.json` pins the run ID, sample seed and four local inputs by relative filename and SHA-256. They are the audit manifest, target manifest, target mapping and canonical PKIS1 compound file named in the adapter. The target manifest pins the audit and mapping plus each original accession lookup in `tmp/klifs03`. The assay table is in reference order. Only assay metadata and identifiers are used.
- `snapshot_manifest.json` contains `snapshot_id` and a list of `records` with basename, URL, UTC retrieval timestamp, local research scope, schema version and SHA-256 of each file under `raw/`. The receipt stores the digest of the saved response body after transport decoding. PDB and KLIFS use downloaded bytes. PubChem and RCSB REST metadata use UTF-8 response text as saved by the local REST tools. A later live request can return different content.
- The [KLIFS API](https://klifs.net/swagger/) snapshot contains its Swagger specification, structures for kinase IDs 1, 2 and 3, interaction types, the IFP for structure IDs 2544, 2540, 1922 and 1913, and a separate residue alignment for each structure. The contact vector contains 85 consecutive seven-bit blocks in the order supplied by the type lookup.
- The [RCSB PDB](https://www.rcsb.org/) inputs include coordinate files, core entry records and chemical component descriptors for 3QKL/SMR, 4EKL/0RF, 2JDO/I5S and 2X39/X39. The [PubChem](https://pubchem.ncbi.nlm.nih.gov/) input contains property records for public CIDs 10113568, 10125875 and 10133732, the first three records of the PKIS1 canonical file. No private query is needed. Check source terms before reuse or redistribution.

## Interpretation

The subset uses a single orthosteric ligand, no alternate conformer, DFG-in and alpha-C-in. It excludes ATP, ADP and ANP and entries with an allosteric ligand. Within each kinase it sorts by descending KLIFS quality, then increasing resolution value, PDB identifier, chain and KLIFS structure ID. It retains at most two unique PDB experiments. This is a post-retrieval pilot choice for checking parsing. Fold-specific template selection must begin from the allowable sources after temporal and chemical exclusions. The original release date alone cannot certify the availability of a later revision, annotation or fingerprint at a historical cutoff.

Join the manifest to each Parquet table by `structure_id` and both tables by 1-based `position`. The manifest keeps the PDB chain, DBREF segments, sequence differences and modifications separately from assay fields. An empty assay construct, mutation or isoform field means unknown. A missing coordinate or unobserved position yields null contact and null fingerprint. Any nonzero observed block denotes contact. Minimum heavy-atom distances are a separate diagnostic. They do not set the contact bits. The adapter rejects ambiguous alpha carbons and does not infer identities for modified residues.

The compound table retains the original and isomeric SMILES and full InChIKeys. RDKit FragmentParent supplies an additional fragment-cleaned representation. Multiple fragments flag potential salts or mixtures. There is no explicit neutralization, stereoisomer enumeration or tautomer search. A full key match does not prove sample composition. These three identity checks give no estimate of library-wide matching accuracy.

`coverage.csv` distinguishes unqueried assays, an empty response and extracted candidates. `exclusions.csv` includes separate assay-level and structure-level rows. An empty structure ID identifies the former. `review_queue.csv` contains a fixed random sample of 30 and every unresolved variant, absent ID and multiple match. An independent reviewer must also inspect all sequence differences and constructs before any promotion. No structure in this pilot is eligible for inference.
