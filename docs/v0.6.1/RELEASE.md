## KinaseScout v0.6.1 Research Preview

Download **KinaseScout-ChatGPT-0.6.1.zip** or **KinaseScout-Claude-0.6.1.zip** for the desktop plugin. Use Python 3.11+, NumPy and RDKit in an execution-enabled host. The CLI wheel is available separately.

### AKT1 evidence update

The manufacturer certificate for Millipore 14-276 lot 25446AU matches the product and lot in the [PKIS Nanosyn study](https://doi.org/10.1038/nbt.3374), supplementary workbook 3, panel row 8. Only derived facts are provided. The certificate and its raw sequences are excluded.

- The declared 508-residue recombinant protein contains a 28-residue N-terminal extension and full-length human AKT1. Translation of the supplied coding sequence agreed with the declared protein. The AKT1 portion matches all 480 residues of [UniProt P31749](https://www.uniprot.org/uniprotkb/P31749/entry), sequence version 2. The historical S478G note is consistent with Gly478 in this reference. Reported mass spectrometry coverage was 53%, so this does not establish direct measurement of every residue.
- [3MVH chain A](https://www.rcsb.org/structure/3MVH) represents the AKT1 segment 144–480 with S473D and G478S relative to P31749. It is a partial structural example. Its deposited DBREF uses B2RAM5. The two differences here are relative to P31749.
- Lot linkage is recorded separately from the existing grade C pocket evidence. Grade A and structural scoring remain pending independent review. The manufacturer's activity QC conditions do not replace the study assay conditions.

### Panel boundaries

The annotation appears for selected AKT1 in the original PKIS1 reference and the pinned 354-compound pkis1-review subset. It is absent from PKIS2, S8, EMD1, EMD10, RBC, LINCS, KiRHub and unrelated custom panels. The same assay name alone is insufficient. The dataset versions, eight comparison panels, KCGS and Kinobeads annotations, rankings and probability holds are unchanged.

[Reference data and attribution](https://doi.org/10.5281/zenodo.25735105) · [Changes](https://github.com/dhkwnr97/KinaseScout/compare/v0.6.0...v0.6.1). Source-specific terms apply. Desktop runner checks do not establish host GUI acceptance.

### Verification

- [x] Matched the PKIS1 product and lot, checked the translated sequence and compared 3MVH chain A to P31749.
- [x] Tested default PKIS1 and all eight comparison panels using both extracted desktop runners. The 43 reference, panel and annotation payload files per plugin matched the v0.6.0 ChatGPT archive byte for byte.
- [x] Tested missing or changed manifest identity and unrelated panel names. Checked that neither plugin includes a PDF.
- [ ] Independent construct review and host GUI acceptance remain open.
