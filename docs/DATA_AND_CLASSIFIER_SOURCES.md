# Public Datasets and Third-Party Classifier Provenance

Companion provenance reference for: *Peer-cohort dependence, reference transportability, and multiregional context in single-patient deployment of colorectal cancer transcriptomic classifiers*.

In accordance with the manuscript's *Methods* and *Availability of data and materials* statements, **no third-party patient expression matrices, clinical tables, or serialized classifier model weights are redistributed in this repository**. All datasets and published classifier artifacts are referenced by public accession, publication DOI, official source repository, and pinned commit SHA.

---

## 1. Public Colorectal Cancer Cohorts

| Cohort | Accession / Portal | Platform & Expression Input | Audited Analytical Denominator | Primary Endpoint / Usage | Access URL |
|---|---|---|---|---|---|
| **U-CAN** | ArrayExpress `E-MTAB-12862` (with accompanying published clinical table) | Bulk RNA-seq (`log2(TPM + 1)`) | **639** strictly eligible surgical stage II/III CRC patients (from 1,063 total → 811 stage II/III → 737 surgical → 639 strictly eligible; 343 stage II, 296 stage III) | Primary 3-year competing-risk recorded recurrence (day 1,095; 94 recurrences, 53 competing deaths) and secondary 3-year composite RFS under published surgery-origin RFS/OS fields | https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-12862 |
| **TCGA-COAD / TCGA-READ** | NCI Genomic Data Commons (GDC) STAR primary-tumor RNA-seq + TCGA-CDR clinical resource (Liu et al., *Cell* 2018) | Bulk RNA-seq (`log2(TPM + 1)`) | **406** PFI-evaluable primary stage II/III patients (from 407 STAR primary stage II/III tumors; 227 stage II, 179 stage III; 80 PFI events by day 1,095; 93 across full follow-up) | Independent perturbation audit, external reference freezing, and secondary 1,095-day progression-free interval (PFI) | https://portal.gdc.cancer.gov/ and https://doi.org/10.1016/j.cell.2018.02.052 |
| **GSE241101** | NCBI Gene Expression Omnibus (GEO) `GSE241101` | Affymetrix HTA 2.0 microarray (public RMA expression) | **96** independent patients (**98** primary tumors, **286** multiregional tumor biopsies) | Within-primary multiregional intratumoral discordance contextualization | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE241101 |

---

## 2. Evaluated Transcriptomic Classifier Inventory (12 Families, 14 Implementations)

All 14 cataloged implementations (10 executed on frozen public inputs; 4 archival unrun due to unverified artifacts or unavailable runtimes) are listed below with their exact pinned provenance.

### 2.1 Prognostic Classifiers

| Family | Implementation | Year | Target Stage | Execution Status | Peer-Dependence Mechanism | Primary Reference (DOI / PubMed) | Official Code / Pinned Commit SHA |
|---|---|---|---|---|---|---|---|
| **PIANOS** | `PIANOS` | 2025 | Stage II–III (broader published scope) | Executed (reconstruction from pinned source) | Cohort gene centering in gene-level RNA-seq workflow | https://doi.org/10.1038/s41467-025-61713-1 | https://github.com/LidocaineQ/PIANOS (`4b29dbb846859d8c5de12966e028b647415bcc60`) |
| **ColoGuideEx** | `ColoGuideEx` | 2012 | Stage II | Executed (published 13-gene rule) | Cohort 20th / 80th gene percentiles | https://pubmed.ncbi.nlm.nih.gov/22213796/ | Published formula (`NOT_APPLICABLE_AUTHOR_FORMULA`) |
| **ColoGuidePro** | `ColoGuidePro` | 2012 | Stage III (primary) | Executed (published 7-gene rule) | Cohort 20th / 80th gene percentiles | https://pubmed.ncbi.nlm.nih.gov/22991413/ | Published formula (`NOT_APPLICABLE_AUTHOR_FORMULA`) |
| **3-GPS** | `3-GPS` | 2016 | Stage II without adjuvant chemotherapy | Executed (published gene-pair rule) | Fixed within-sample gene-pair ranks (true N = 1) | https://doi.org/10.18632/oncotarget.7956 | Published formula (`NOT_APPLICABLE_AUTHOR_FORMULA`) |
| **Chen 16-GP** | `Chen_16GP` | 2018 | Stage II–III subset | Executed (published gene-pair rule; 0/639 in U-CAN due to missing `GOLGA2P10`) | Fixed within-sample gene pairs (true N = 1) | https://doi.org/10.2147/CMAR.S176260 | Published formula (`NOT_APPLICABLE_AUTHOR_FORMULA`) |

### 2.2 Molecular Subtype Classifiers

| Family | Implementation | Year | Target Stage | Execution Status | Peer-Dependence Mechanism | Primary Reference (DOI) | Official Code / Pinned Commit SHA |
|---|---|---|---|---|---|---|---|
| **CMScaller** | `CMScaller` | 2017 | All stages | Executed (native R + verified accelerated equivalent) | Batch gene centering and scaling prior to NTP matching | https://doi.org/10.1038/s41598-017-16747-x | https://github.com/peterawe/CMScaller (`f1541730b56c2f37c123037476eed0e6de0ee6f0`) |
| **CRIS** | `CRIS_NTP` | 2017 | All stages | Executed (author code; 0/639 U-CAN & 0/406 TCGA due to zero-variance template gene `NOXO1`) | Batch standardization before nearest-template matching | https://doi.org/10.1038/ncomms15107 | Author supplementary R package ZIP (`AUTHOR_ZIP_NO_VERIFIED_GIT_COMMIT`) |
| **CRIS** | `CRIS_kTSP` | 2017 | All stages | Executed (author packaged code) | Fixed within-sample gene-pair ranks (true N = 1) | https://doi.org/10.1038/ncomms15107 | Author supplementary R package ZIP (`AUTHOR_ZIP_NO_VERIFIED_GIT_COMMIT`) |
| **iCMS.SSC** | `iCMS_DQ` | 2025 | All stages | Executed (discriminant quantile [DQ] branch) | Per-sample DQ with fixed prototypes (true N = 1) | https://doi.org/10.1186/s12967-025-07363-9 | Pinned author repository (`96def6ab254807acd59ea75c70e2c8e1f82c975f`) |
| **PDSclassifier** | `PDSclassifier` (v1.0.1) | 2024 | All stages | Executed (author R package; tested release `c89a19c` called only PDS2, remaining Mixed) | ssGSEA pathway scores followed by batch ComBat before RBF SVM | https://doi.org/10.1038/s41588-024-01654-5 | https://github.com/sidmall/PDSclassifier (`c89a19c891185f7806848a990571423d6a32d2a8`) |

### 2.3 Archival Unrun Classifiers (Cataloged for Completeness)

| Family | Implementation | Year | Target Stage | Execution Status | Documented Exclusion Reason | Primary Reference (DOI / PMC) | Pinned Reference Snapshot |
|---|---|---|---|---|---|---|---|
| **Guinney 2015** | `Guinney_RF` | 2015 | All stages | Not run | Matching model weights and software version unverified | https://doi.org/10.1038/nm.3967 | Source mirror (`SOURCE_MIRROR_NO_VERIFIED_COMMIT`) |
| **Guinney 2015** | `Guinney_SSP` | 2015 | All stages | Not run | Matching centroid assets and software version unverified | https://doi.org/10.1038/nm.3967 | Source mirror (`SOURCE_MIRROR_NO_VERIFIED_COMMIT`) |
| **CRPS** | `UCAN_CRPS` | 2024 | All stages | Not run | Required TensorFlow runtime unavailable in audit environment | https://pmc.ncbi.nlm.nih.gov/articles/PMC11374687/ | Pinned repository (`8bcc340e1d3babaf972e3f77089665a15ec4f6e7`) |
| **ReProMSig** | `ReProMSig_II` | 2023 | Stage II | Not run | Portable scoring entry and fitted artifact linkage unverified | https://doi.org/10.1093/bib/bbad267 | Repository snapshot (`ef8e3c8d8b15b32fdd758ab9e40ef336e21f6778`) |

---

## 3. Historical Cohort Exposure Codes (`H1`–`H5`)

To contextualize reference-freezing comparisons alongside Main Tables 1–2 and Additional file 2:
- **H1**: TCGA author validation.
- **H2**: Prior U-CAN benchmark and TCGA published examples.
- **H3**: TCGA author application.
- **H4**: FOCUS discovery/training and SPINAL among author cohorts.
- **H5**: No documented U-CAN use, with legacy cohort reuse or overlap noted.
