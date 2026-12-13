# Neural pilot on public data

**Exploratory follow-up to [the RC study](../RESULTS.md).** This directory is separate from package inference and the prespecified promotion experiment. Use the source checkout and a fresh workspace. The original RC inputs and cache remain necessary. KiRHub outcome sheets stay sealed.

## Results

[Machine-readable outcomes, paired intervals and hashes](evidence.json)

| Policy | Supplied baseline comparison, n=323 | Morgan baseline comparison, n=323 | Union, n=366 |
|---|---:|---:|---:|
| square_blend | 43 | 41 | 91 |
| Revised pretrained D-MPNN | 29 | 29 | 77 |
| Pretrained fingerprint MLP | 37 | 37 | 81 |
| Random graph encoder | 34 | 34 | 81 |
| Morgan ridge | 31 | 31 | 69 |
| Direct graph training | 31 | 31 | unavailable |
| ESM-2 pocket, 171 | 44 | 42 | 89 |
| ESM-2 domain, 171 | 44 | 42 | 89 |
| Pocket one-hot, 171 | 46 | 43 | 89 |
| ESM-2 pocket, 94 | 46 | 43 | 89 |
| Pocket one-hot, 94 | 46 | 43 | 89 |

The chemical encoder supplies its own representation. Its predictions are identical across the two author-series comparisons because the training partition and five disclosures are identical. These are paired comparisons against different baselines, not independent replications. The revised GNN recovered two cases and lost sixteen versus supplied square_blend, a difference of −4.33 percentage points (fixed-prediction cluster interval −7.96 to −0.93). Its seed-specific counts were 43, 29 and 33. The ensemble averages chemical scores before selection. No seed was selected post hoc.

ESM pocket pooling rescued two cases and lost one against each baseline, a gain of 0.31 percentage points (−0.96 to 1.84). Both totals equalled the higher 95th percentile of 199 within-family shuffles. The smaller subset tied its one-hot control and failed the minimum coverage requirement. Neither neural module qualifies for promotion. This is a developmental screen with a restricted task sample, not a general comparison of architecture families.

## Data and assumptions

- The 92 S1 names were resolved by [PubChem PUG REST](https://pubchem.ncbi.nlm.nih.gov/docs/pug-rest). Barcitinib was interpreted as Baricitinib and Vandetanib-Final as Vandetanib. One CID per name and full InChIKey reconstruction in RDKit check the returned structure. A name lookup alone cannot confirm the material in a historical assay. These structures only expand the exclusion set.
- [Papyrus 05.6](https://zenodo.org/records/7821775) supplied the upstream activity data via the local kinase200 archive. The pilot restricted to single ChEMBL31 IC50 measurements with equality relations, WT labels, a PMID, a human accession in the UniProt pull and a single assay ID. It rejected matching connectivity, matching nonempty Murcko scaffolds and chiral Morgan Tanimoto at least 0.60 against all 366 PKIS1 references and all 92 S1 candidates. It also excluded the two study PMIDs, ambiguous parents and repeated parent–task pairs. Complete source independence and WT status are unconfirmed.
- The first five-epoch pilot used ten small eligible tasks. A [ChEMBL assay](https://www.ebi.ac.uk/chembl/api/data/assay/CHEMBL4058537.json) metadata audit found 14 variant annotations among 363 assay IDs. Disregard that GNN result. The corrective review queried 806 IDs across 18 candidate tasks. It rejected 18 variant records, 25 records by description and 251 by format, organism or confidence. The 512 retained IDs passed automated checks. The ten smallest qualifying tasks used 308 assays and 266 documents. Absence of a variant annotation cannot establish a WT construct.
- The corrected training set has 1,951 measurements on 1,905 parents. Hold out whole scaffold groups by SHA-256 order. Require 100 training and 20 validation parents per output. Keep missing values masked, normalize per output on training only and choose by validation MSE. The ten tasks are frozen before downstream scoring. Both encoders use hidden width 128, AdamW, learning rate 0.001, batch size 64, patience five and at most 30 epochs. The direct graph control used five epochs per fold on the author split only. Random graph, fingerprint MLP and raw Morgan controls use the same ridge readout. Average the three clipped predictions from seeds 11, 29 and 47. No inference weights are approved.
- [ESM-2 35M](https://huggingface.co/biohub/esm2_t12_35M_UR50D/tree/6fbf070e65b0b7291e7bbcd451118c216cff79d8) is frozen. The model file SHA-256 is e35647818e0e064351d4531ed480d225a002567b4b2b93ad3a9246d753150fc0. Encode whole human [UniProt](https://rest.uniprot.org/) protein kinase domains. Align the standard residues from the [KLIFS](https://klifs.net/swagger/) canonical pocket as an exact ordered subsequence using affine gaps. Discard incomplete or mismatching alignments. The first optimum is used for 171 targets, including all six initial assays. A sensitivity subset uses only 94 uniquely optimal alignments and three initial assays. These are sequence proxies. They do not verify historical constructs, experimental residue numbering or ligand exclusion. Compare masked pocket mean against whole-domain mean, one-hot, family and 199 family-preserving pocket embedding permutations on the larger mask.
- Rank the next five assays after disclosing five training-prevalence leaders. Assess any additional hit at 90% inhibition per held-out compound. The controls share the same folds and observations. Fixed-prediction intervals resample 31 chemotypes 10,000 times. The 366-row union comparison uses Morgan scoring. No claim of prospective validation is supported.

## Reproduce in PowerShell

Use the [RC setup](../RESULTS.md#reproduce) with audit and target destinations tmp/rc-audit and tmp/rc-targets. Include the KLIFS cache and public IDs. The scripts use fixed paths relative to the checkout. Run once per workspace. The two evaluation output directories must be new. The fetch and assay audit scripts request only public data. Store downloaded materials, weights and detailed predictions locally.

```powershell
uv venv tmp/neural --python 3.13
$n = "tmp/neural/Scripts/python.exe"
uv pip install --python $n torch==2.15.0+cpu --index https://download.pytorch.org/whl/cpu
uv pip install --python $n -e ".[chem]" transformers==4.57.6 biopython==1.88 openpyxl==3.1.5 numpy==2.5.5 rdkit==2026.9.3
$env:OPENBLAS_NUM_THREADS=1
$env:OMP_NUM_THREADS=3
$env:HF_HUB_OFFLINE=1
$d = "docs/v0.3/neural"
foreach ($step in "fetch","prepare","embed","train","direct","evaluate","assays","clean") {
    & $n "$d/$step.py"
    if ($LASTEXITCODE) { throw $step }
}
& $n "$d/train.py" --clean
& $n "$d/evaluate.py" --clean
& $n "$d/verify_run.py"
```

Inspect tmp/neural-data for public snapshots, tmp/neural-prep for the crosswalk and domain alignments, tmp/neural-clean for revised training data and encoder weights, tmp/neural-study for ESM comparisons and tmp/neural-reviewed for revised GNN comparisons. Live metadata can change. Do not combine this pilot with the RC decision records.
