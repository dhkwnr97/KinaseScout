# KinaseScout reference panels | 0.6.0 preview

Prepared by Junggeon Han. Data and software have independent release cycles. The data archive requires the corresponding preview reader. The source catalogue covers all evaluated resources. A catalogue entry does not imply that the data are bundled or cleared for reuse.

## Files

- All-panels-local.zip contains the complete source and processed collection. Extract into a fresh directory. The raw inputs are under data/raw. Under runs/multipanel use phase04 for six matrices, pkis2 and s8 for two further matrices, evidence for annotation JSON and its audit, and files.csv for the MassIVE file inventory. Each panel includes its original local review manifest for provenance. The original review labels predate the depositor's permission confirmation.
- KinaseScout-Reference-0.6.0-preview.zip provides a smaller PKIS2 and KCGS v2 subset with a usage guide. Do not count the duplicated subset twice.
- Inventory-SHA256.txt covers files in the full archive. Paths are relative to the extraction directory.

PKIS supplemental material comes from [Elkins et al.](https://doi.org/10.1038/nbt.3374). The PKIS folder retains structures, assay heatmaps, reference IDs and ancillary screening files. KCGS v1 supplemental PDFs document the material agreement and protocol. The Kinobeads article and supplementary workbooks are retained alongside the measurements. The software is distributed independently. No private lab panels are included.

## Processing and interpretation

```mermaid
flowchart TD
  A[Source files and checksums] --> B[Review identifiers and assay conditions]
  B --> C[One protocol per matrix]
  B --> D[Structure-linked annotations]
  B --> E[Unresolved records held for review]
  C --> F[Drop incomplete assay columns]
  F --> G[Exclude query connectivity]
  G --> H[Rank within each panel]
  D --> I[Report supporting evidence]
  H --> I
  I --> J[HTML, CSV and JSON]
```

In the structure-only setting, compute chiral Morgan fingerprints with radius 2 and 2,048 bits. Select up to five positive Tanimoto similarities after removing matching query connectivity. Abstain without support. Rank assay j by

$$
S_j = 0.5 \frac{\sum_{i \in N_5} s_i x_{ij}^2}{\sum_{i \in N_5} s_i} + 0.5 p_j.
$$

Here x is the normalized response in [0,1] and p is the training hit fraction for that assay. Equal weights preserve the fixed design without tuning on the user's panel. Break ties by assay label. The score is not a probability. Report a separate budget per panel. Shared names do not establish equivalent constructs. Exact full InChIKey evidence never changes a score.

## Complete single-condition subsets

- [x] Resolve drug names against pinned historical structure mappings. Verify the mappings by SHA-256. Do not use historical outcome arrays.
- [x] Exclude unresolved compounds before dropping assays with any missing retained values. Save counts in exclusions.json. Do not impute zeros or clip invalid values.
- [x] Recheck raw values, hit masks, identifiers and three top-ten round trips per new subset.

| Local bundle | Source grid | Retained | Direction | Hits |
|---|---:|---:|---|---:|
| phase04/emd1 | 128 × 234 | 128 × 234 | Inhibition, 1 µM | 1,090 |
| phase04/emd10 | 127 × 234 | 127 × 234 | Inhibition, 10 µM | 2,483 |
| phase04/rbc | 178 × 300 | 178 × 225 | Inhibition, 0.5 µM | 840 |
| phase04/lincs | 93 × 471 | 89 × 147 | Processed binding inhibition, 10 µM | 2,321 |
| phase04/kirhub | 92 × 409 | 92 × 385 | 100 minus residual enzyme activity, 1 µM | 1,342 |
| phase04/pkis1-review | 366 × 192 | 354 × 192 | Inhibition, 1 µM | 392 |
| pkis2 | 645 × 406 | 628 × 406 | Binding displacement, 1 µM | 7,265 |
| s8 | 40 × 468 | 40 × 468 | 100 minus percent control, 1 µM | 813 |

The new Phase 04 panels use >=90 as an exploratory convention. The two earlier binding imports use >90. The PKIS1 comparison subset excludes both members of six shared connectivity groups. It is separate from the release default. LINCS coverage is especially limited. A kinase absent from the retained grid could not be selected. Results from different panels must not be pooled as independent observations.

## Phase 05 | Kinobeads

- [x] Use S1 identity and S2 apparent Kd in nM. Require exact compound IDs and agreement of SMILES-derived and InChI-derived InChIKeys. Hold ten identifier conflicts and one unmatched S2 ID. Retain 10,495 positive values and record 22 zero entries for review. The 36 remaining numeric cells fall in held columns.
- [x] Preserve file-level audit results for the 1,374 MassIVE files separately. The preview does not fit dose curves or turn unreported proteins into negative labels.

## Phase 06 | KCGS

- [x] Attach 187 v1 and 300 v2 well annotations by full InChIKey. Preserve repeated wells. No name-only merging or selection based on reference annotations.
- [x] Keep the v1 S8 assay screen separate. The combined evidence index contains 1,204 keys. No evidence match means unknown.

## Phase 07 | Custom Mode A

- [x] Provide a three-file example, strict reader and a local export with digests. Accept one normalized protocol, one dose, one unqualified measurement per compound-assay pair and unique connectivity. Test both response directions, equality at the cutoff, malformed input, missing results and duplicate metadata.
- [x] Verify the fictional example and public-panel round trips. The software cannot independently verify an asserted unit or assay protocol. Mixed doses, replicate resolution and censored observations require upstream review. No private laboratory data was used.

## Phase 08 | Comparison and reporting

- [x] Report independent rankings, sample sizes, exclusions, neighbor evidence, per-panel dose, shared literal assay labels and exact-structure annotations. A budget of five applies separately to each panel. Repeated labels do not imply matched constructs.
- [x] GSK2336394 software smoke test. Check 40 CSV rows and 200 HTML table cells against JSON and repeat at budgets 3, 5 and 10. The example is present in the evidence collection and is not an independent validation compound.
- [x] Run the offline and project regression suites. 162 passed, three skipped (two optional Torch tests and one Windows symlink test). One openpyxl warning concerned a worksheet extension. No source workbook was saved.
- [ ] Desktop host routing, visual acceptance and release tests remain outside this phase. Validate external generalization separately.


## Kinobeads adjudication ledger

The following S2 columns are held in full. No alias was silently accepted. Structure conflicts require a source-level review of stereochemistry and chemical form.

| Compound | Reason |
|---|---|
| BIBW3133BS | S1 structure identifiers disagree |
| GSK2269557 | S1 structure identifiers disagree |
| GW284408X | S1 structure identifiers disagree |
| GW770249A_KCGS | S1 structure identifiers disagree |
| PFE-PKIS3 | S2 name absent from S1 |
| RO0316045-000 | S1 structure identifiers disagree |
| RO0316233-000 | S1 structure identifiers disagree |
| RO0316873-000 | S1 structure identifiers disagree |
| RO0320344-000 | S1 structure identifiers disagree |
| RO0320346-000 | S1 structure identifiers disagree |
| SB-614067-R | S1 structure identifiers disagree |

### Zero entries

The following pairs have zero recorded apparent Kd. Preserve the source entries. Omit them from affinity interpretation and logarithms until the source convention is resolved.

| Compound | Target |
|---|---|
| GSK619487A | PKN3 |
| GSK902056A | PKN3 |
| GSK977617A | ACAD11 |
| GSK977620A | ACAD11 |
| GW282449A | ERBB3 |
| GW305178X | CDK16 |
| GW305178X | MYLK3 |
| GW305178X | NUAK1 |
| GW441806A | ACVR2B |
| GW557777X | EPHA1 |
| GW557777X | TGFBR2 |
| GW589933X | NUAK1 |
| GW786460X | ACVR1B |
| GW801372X | TGFBR2 |
| PFE-PKIS_39 | MET |
| RO0320234-001 | NUAK1 |
| RO3202312-001 | MAPK11 |
| RO4442245-000 | MAPKAPK2 |
| SB-226605 | NLK |
| SB-236687 | MAPKAPK2 |
| SB-239272 | MAPKAPK2 |
| SB-477794-AAA | NLK |

The MassIVE inventory contains 1,374 distinct CSV files across nine layouts. Of the 1,183 S1 names, 1,182 match ignoring case. PFE-PKIS_3 has only a provisional separator match. D2202-1 and GSK1000163A use 196 columns instead of 27. The other 191 files remain separate. No absent protein is labelled inactive.

## Sources and acquisition



1. Drewry DH, Wells CI, Andrews DM, Angell R, Al-Ali H, Axtman AD et al. (2017). [Progress towards a public chemogenomic set for protein kinases and a call for contributions](https://doi.org/10.1371/journal.pone.0181585). © 2017 Drewry et al., [Creative Commons Attribution](https://creativecommons.org/licenses/by/4.0/). Download [S4](https://doi.org/10.1371/journal.pone.0181585.s004). Use the first worksheet, Compound, Smiles, >90 and the 406 columns following >70. A local [informers](https://github.com/SpencerEricksen/informers/tree/5fd3934f5789c371026fc9eece1846ff1294122b/data/original_data/pkis2) mirror supplies pkis2_download_journal.pone.0181585.s004.xlsx and its CSV. Check the complete numeric grid and structures against the workbook. Convert spaces in compound IDs to underscores. Exclude repeated connectivity groups and unresolved components, retain original assay identifiers and reshape into 628 × 406 observations. The response is percent inhibition of binding at 1 µM. Use >90, with no second inversion. The exclusions ledger records 17 held rows.
2. Mohammad Anwar Hossain and David H. Drewry (2023). [Kinase ChemoGenomic Set (KCGS) v 2.0 data set](https://doi.org/10.5281/zenodo.7830352), record v1, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Use the pinned record, not its latest-version redirect. Download KCGS2.0 plate map and kinase data and coverage summary.xlsx, MD5 308920b52e6fed6ec4a19140d4d67d8e. From Data summary select KCGS 2.0 = yes and retain compound, well, SMILES, target data and screening panel. Derive full InChIKeys and group 300 occupied wells without discarding repeats. Mixed assay technologies preclude a uniform quantitative matrix.

KinaseScout performed the filtering, reshaping, structure matching and indexing. The original authors do not endorse these changes. Retain attribution, license links and a description of further changes. Physical compound agreements are separate from the data record. Verify source-specific exceptions before publication.

The mirrored S4 worksheet ends with one orphan numeric cell (row 647, column 367, value 13). It has no compound identifier or structure. Exclude this footer from the 645-row comparison. The CSV uses underscores in place of spaces in 47 compound identifiers.

## Files and interpretation

| Path | Fields and purpose |
|---|---|
| pkis2/manifest.json | Version, source digest, protocol, direction, cutoff, comparator, units and checksums |
| pkis2/compounds.csv | compound_id and smiles |
| pkis2/assays.csv | assay_id and protocol_id. Preserve construct suffixes |
| pkis2/observations.csv | compound_id, assay_id, value, status and concentration_uM |
| pkis2/exclusions.json | Source compound IDs and exclusion reasons |
| kcgs2.json | Full InChIKey to a list of source, compound, well and text annotations |
| provenance.json | Upstream file digests, software versions and processing scope |
| SHA256SUMS.txt | Per-file integrity checks excluding the list itself |

## Additional inputs in the full archive

The paths below are relative to data/raw. Access to a website alone does not establish redistribution rights. The depositor confirms permission to distribute the collection. Original source terms continue to apply. This does not grant a blanket sublicense to downstream users.

| Source and acquisition | Local input and fields | Use and limitations |
|---|---|---|
| [PKIS1 mirror](https://github.com/SpencerEricksen/informers/tree/5fd3934f5789c371026fc9eece1846ff1294122b/data) | informers-1.0.2/data/pkis1.csv and compounds/pkis1_uniq_tested.can and pkis1_jaccard_distmat_ecfp4.csv | IDs, inhibition fractions, SMILES and distances. The comparison subset excludes repeated connectivity. The frozen product keeps 366 rows. |
| [KInhibition repository](https://github.com/FredHutch/KInhibition-Public) | KInhibition/EMD_dataset.csv and rbio_old_dataset.csv. Compound, CAS, Dose and assay columns | Export percent inhibition, separate 1 and 10 µM EMD and 0.5 µM RBC. |
| [LINCS](https://lincs.hms.harvard.edu/kinomescan/) via [KInhibition](https://github.com/FredHutch/KInhibition-Public) | KInhibition/LINCS_dataset.csv. Compound, HMS LINCS ID, Dose and assay columns | Use the processed binding inhibition at 10 µM. Exclude four unresolved drugs and incomplete columns. |
| [KiRHub paper](https://doi.org/10.1038/s41587-026-03090-8) | KiRHub/41587_2026_3090_MOESM4_ESM.xlsx, Table S4, row 9 header, Compound and wild-type assays | Residual enzyme activity at 1 µM. Apply 100 minus the source value once. |
| [KCGS v1 supplements](https://www.mdpi.com/1422-0067/22/2/566/s1) | KCGSv1.0/KCGS Kinase Profiles.xlsx and SI Table 8 PKIS DiscoverX screening data.xlsx Sheet2 | Inhibitor, SMILES, position, coverage and 40 compounds with Percent Control and concentration. S8 uses 100 minus control and >90. Verify the separate profile workbook before sharing. |
| [Kinobeads study](https://doi.org/10.1038/s41589-023-01459-3) | Kinobeads/41589_2023_1459_MOESM2_ESM.xlsx and 41589_2023_1459_MOESM3_ESM.xlsx | Tool compounds: Compound, SMILES, InChI. Kinobeads Drugmatrix - all: Gene Name and apparent Kd in nM. Only matched, positive numeric entries are linked. |
| [MassIVE MSV000092248](https://massive.ucsd.edu/ProteoSAFe/dataset_files.jsp?task=bdc9dd21a81a4b98ac375086cd0948f3) | Kinobeads/MSV000092248/other/*.csv | Optional processed intensity and fit tables with nine layouts. Used for inventory only. Do not label missing proteins as inactive. |

EMD, RBC, LINCS and KiRHub additionally require the separately curated v0.4 structure mappings P4s, P3s, P7 and P6 respectively. They are included under tmp/v0.3.2_test/bayes/data in the full archive. A downloaded assay table alone cannot reconstruct those panels. Custom laboratory data stays local.
