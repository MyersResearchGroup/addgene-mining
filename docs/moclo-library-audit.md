# MoClo library audit

Written for: colleagues who maintain or use the MoClo part libraries for SYNBICT annotation.

Scope: the eight MoClo collections in `/home/sophia/addgene_data/moclo_libs/` (642 component definitions):
Densmore CIDAR MoClo, Murray CIDAR MoClo v1, Freemont EcoFlex, Shapiro EcoFlex extension, MoClo YTK,
Patron MoClo, El Samad mammalian toolkit, McCormick Cyanogate.

Only problems in the libraries are listed here. Problems in the analysis pipeline or in the sequence
data are tracked separately.

How the parts were checked: each part's SO role (from the SBOL file) and its Addgene record (name and insert
field, from `plasmids_meta.tsv`).

## 1. Library structure and metadata

1.1 **No interaction or module objects.** The eight files contain 0 `Interaction` and 0 `Module` elements.
Regulator-promoter relations are not stored in the libraries. They can only be inferred from part names and
Addgene insert fields.

1.2 **Generic part descriptions.** Every part description is a template, such as "payload functions: cds".
The functional information is only in the Addgene record.

1.3 **Collection descriptions are just the collection name.** For example, the Patron MoClo collection
description is "Patron MoClo", with no source, citation or kit reference.

1.4 **Patron MoClo: no Addgene ID in part names.** 62 parts (`pICH…`, `pICSL…`, `pAGM…`, `pAGT…`) have no
`addgene_plasmid_<id>` in their display ID, unlike the other seven collections. 34 of them match an Addgene
record by name (for example `pICH45173` → Addgene plasmid 50259, "promoter, RbcS1B"). The other 28 match no
Addgene name (for example `pICSL30009`, `pICH45089`, `pICH45152`), so their identity is unknown from the
data provided.

## 2. Part roles (SO type) that do not match the part

2.1 **Spacers typed as promoters or terminators** (5 parts):
- `MTK2_012` pSpacer and `MTK2_013` pSpacer multicistronic: typed as promoter (SO:0000167)
- `MTK4_004` Spacer and `MTK4_006` Spacer for multicistronic: typed as terminator (SO:0000141)
- `MTK6_006` Spacer: typed as SO:0000755

2.2 **Generic engineered-region type (SO:0000804) used for guide RNAs and other parts** (120 parts).
SO:0000804 is `engineered_region` ("A region that is engineered."). It is a generic label, not the sgRNA type.
The sgRNA type is SO:0001998 (`sgRNA`).
- 20 parts are real guide RNAs (their Addgene insert field contains "gRNA" or "sgRNA"). They should use SO:0001998.
  (The ElSamad file has 21 SO:0000804 parts, of which 20 are gRNAs; the other 100 are not.)
- 100 parts are not guide RNAs. The generic label is not wrong for them, but they need a functional type:
  - ORFs such as GFP, eCFP and mCherry (`pBP_ORF_*`)
  - tags and linkers (`pBP_HexHis`, `pBP_Strep_II`, `pBP_Tag_linker`)
  - homology flanks for the *Synechocystis* PCC 6803 chromosome (`pC0_024`, `pC0_166`, `pC0_170`)
  - the GFP dropout cassette (`MTK234_008`)
  - coding sequences such as tetR (`C27m`, Murray file), which should be CDS
  - 5′ UTRs such as `pAGM1479` and `pAGT707`, and dummy placeholders such as `pBP-C_dummy-CDS`

2.3 **Element parts typed as SO:0000755** (42 parts). They are not coding sequences. They include AAV ITRs,
WPRE, FRT, LoxP, PiggyBac transposon ends, homology arms (`LA_cROSA`, `LA_hCLYBL`) and marker/origin
cassettes (`F1-AmpR-ColE1`). Their SO type should be an element type, not CDS or other. I have not yet
confirmed the label of SO:0000755 in the SO ontology file.

## 3. Regulators and promoters

3.1 **Regulator and promoter in one part** (11 parts, all in `ShapiroEcoflexExtension_collection.xml`, named
`pBP_P_…`). The SBOL file gives each of these parts one role only (promoter, SO:0000167), with no sub-components and
no sequence annotations. The regulator gene is therefore not recorded in the library. The Addgene insert names
(for example "tetR repressor and PTet* promoter") are the only description of what the part contains.

To check the Addgene descriptions, each part was BLASTed against the library parts (`blastn -task blastn -word_size 9`,
hits kept at identity ≥95% and coverage ≥90% of the library part). Coordinates are on the composite sequence.

| Composite part (length) | Regulator-gene parts found | Promoter parts found | Notes |
|---|---|---|---|
| `pBP_P_tetR_PTet` (826 bp) | tetR CDS `C0040_tetR__CD` (48–668) | PTet `R0040_pTet` (773–826) | Matches the Addgene description. |
| `pBP_P_lacI_Ptac_lacO` (1265 bp) | lacI CDS `C0012m_lacI__CD` (48–1135) | `pC_264` (PlacIQ, 1128–1201) | Ptac-lacO itself is not a library part. |
| `pBP_P_TALEsp1_PUPsp1_lacI_Ptac_lacO` (4265 bp) | lacI CDS `C0012m_lacI__CD`, plus `C63m` and `C72m` (CDS role, identity not checked) | none | Terminators `T12m` and `pBP_T_ECK120029600` (1307–1400). |
| `pBP_P_araC_PBAD` (1334 bp) | araC CDS `C0080_araC__CD` (92–967) | PBAD `pC0_093` (1050–1334); `pC_264` (968–1041) | Matches the Addgene description. |
| `pBP_P_luxR_PLuxB` (934 bp) | luxR CDS `C0062_luxR__CD` (47–797) | `pC_264` (798–871) | PLuxB is not a library part. |
| `pBP_P_nahR_PSalTTC` (1146 bp) | `C75m` (CDS, 46–947; identity not checked) | `pC_264` (948–1022, 96% identity) | nahR and PSalTTC are not confirmed. |
| `pBP_P_cymR_PCymRC` (828 bp) | none | `pC_264` (657–730) | cymR CDS and PCymRC are not in the library. |
| `pBP_P_phlF_PPhlF` (795 bp) | none | `pC_264` (648–721) | phlF CDS and PPhlF are not in the library. |
| `pBP_P_vanR_PVanCC` (912 bp) | none | `pC_264` (781–854) | vanR CDS and PVanCC are not in the library. |
| `pBP_P_TALEsp1_PUPsp1_phlF_PPhlF` (3836 bp) | none | none | Terminators `T12m` and `pBP_T_ECK120029600` only. |
| `pBP_P_rhaS_PRhaB` (1081 bp) | none | none | No library match. |

What this shows:
- Only the tetR and araC composites match their Addgene descriptions in the library. The lacI, luxR and nahR
  composites contain the regulator gene. Their promoters match only the shared 74 bp `pC_264` (PlacIQ) element.
- `pC_264` appears in 8 of the 11 composites. The regulator-specific promoters (PCymRC, PPhlF, PVanCC, PLuxB, PSalTTC,
  PRhaB) are not library parts, so their family assignment rests only on the part name.
- `C63m`, `C72m` and `C75m` are CDS parts whose identity has not been checked. `C75m` is the only candidate for nahR.
- The composite parts are therefore not a reliable source of regulator-promoter pairs. A tool that reads the library
  alone will not find these pairs.

3.2 **cI857 (`C64m`) is typed as a plain CDS.** Its insert field reads "temperature sensitive lambda
repressor (cI857)", but it is not labelled "Transcription factor" like the other four regulator CDS parts.

3.3 **No lambda PR/PL promoter part.** The libraries contain no promoter that cI857 can regulate, so cI857
cannot be linked to a target promoter from the library.

3.4 **`MTK2_015` pSynTF is typed as a promoter.** Its name suggests a synthetic transcription-factor unit.
Its identity needs to be confirmed.

## 4. Open items for the library owners

- Identify the 28 Patron MoClo parts that match no Addgene name, and add Addgene IDs (or another stable
  identifier) to the 62 Patron part names.
- Fix the SO types of the 5 spacer parts (2.1), the 20 guide RNAs that should use SO:0001998 (2.2), the 100
  non-guide-RNA parts that need functional types (2.2), and the 42 element parts typed SO:0000755 (2.3).
- Decide whether composite regulator + promoter parts (3.1) should be split into separate regulator and promoter
  parts, or annotated with an explicit interaction.
- Add a lambda PR/PL promoter part so that cI857 can be linked to a target (3.3).
- Confirm the identity of `MTK2_015` pSynTF (3.4).
- Add a real description and source to each collection, including the Patron MoClo collection (1.3).
