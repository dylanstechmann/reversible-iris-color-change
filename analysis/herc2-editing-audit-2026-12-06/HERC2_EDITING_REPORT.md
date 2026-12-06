# HERC2 Intron 86 (rs12913832) Base-Editing & CRISPRi Sequence Audit (GRCh38)

*Generated 2026-12-06 from authoritative Ensembl GRCh38 reference sequence (`chr15:28120372..28120572`, `rs12913832` at `chr15:28120472`). Personal hobby and learning project; AI-run sequence-window audit aligned with the precision/bystander discipline of `base-editing-evidence`. Not an experimental guide design, off-target screen, or clinical protocol.*

## Locus context and central PAM/bystander findings

- **Locus:** GRCh38 `chr15:28120472` (`HERC2` intron 86 enhancer looping to the `OCA2` promoter; Sturm et al., 2008 PMID `18252222`; Visser et al., 2012 PMID `22234890`).
- **Local GRCh38 `+`-strand sequence (±15 bp):** `TCATTTGAGCATTAA[A/G]TGTCAAGTTCTGCAC` (`A` = brown-associated reference allele; `G` = blue-associated alternate allele).
- **Canonical `SpCas9-NGG` PAM absence for base editing:** `0` `SpCas9-NGG` guides exist for `A->G` ABE (out of `5` total; only `1` within `SpG-NGN`: `CGC` at `pos 6`) and `0` `SpCas9-NGG` guides exist for `G->A` CBE reversal (out of `5` total; only `1` within `SpG-NGN`: `TGA` at `pos 8`).
- **3'-end `AAA` homopolymer bystander trade-off (`...CATTAA[A/G]TGTC...`):** Because `rs12913832` is the **3'-most `A`** of a three-adenine run (`T-A-A-[A]-T`, upstream bystander `A`s at `-2` and `-1`), the sole `SpG-NGN` ABE guide (`pos 6`, `CGC`) suffers bystander `A`s in both `ABE8e` (`pos 4,5`) and narrowed `ABE8e-Y149V` (`pos 5`, `0/1` clean `ABE8e`, `0/1` clean `Y149V`). Shifting the target to the 5' edge of the window achieves bystander-clean windows (`1/5` in `ABE8e`: `CTA (SpRY-NYN, pos 4)`; `1/3` in `ABE8e-Y149V`: `GCT (SpRY-NYN, pos 5)`), **but only by stepping down to low-efficiency near-PAMless `SpRY-NYN` PAMs (`CTA`, `GCT`)**, which increases genome-wide Cas9-dependent off-target risk.
- **Reversal symmetry (`G->A` CBE on the blue `G` allele):** On the `-` strand of the blue `G` allele (`5'-...GACACTTAATG...-3'`, target `C` flanked by `A` and `A/T`), `2/5` CBE guides have zero bystander `C`s in `BE4max` (4–8) and `2/3` are bystander-clean in narrowed `YE1-BE4max` (5–7) — though still requiring `SpRY-NRN`/`NYN` PAMs (`AAC`, `AAA`, `ACT`).
- **Reversible `dCas9-KRAB` (CRISPRi) contrast:** Unlike base editing, `9` canonical `SpCas9-NGG` guides (`8` allele-invariant, not overlapping `rs12913832`) tile within `±60 bp` of the enhancer core with balanced GC (`45–60%`) and zero poly-T terminators — eliminating both PAM-relaxation and bystander-mutation liabilities (while retaining epigenetic-durability and intracameral delivery barriers).

## 1. Brown -> Blue (`A -> G`) ABE candidates (`+` strand, target in positions 4–8)

| Guide ID | Spacer (5'->3') | PAM | PAM class | Target pos | Byst. A (ABE8e 4-8) | Clean 8e? | Byst. A (Y149V 5-7) | Clean Y149V? | GC% |
| --- | --- | --- | --- | ---: | --- | --- | --- | --- | ---: |
| `ABE_plus_pos8_CAC` | `GCATTAAATGTCAAGTTCTG` | `CAC` | `SpRY-NRN` | 8 | `6,7` | `False` | `out_of_window` | `False` | 35% |
| `ABE_plus_pos7_ACG` | `CATTAAATGTCAAGTTCTGC` | `ACG` | `SpRY-NYN` | 7 | `5,6` | `False` | `5,6` | `False` | 35% |
| `ABE_plus_pos6_CGC` | `ATTAAATGTCAAGTTCTGCA` | `CGC` | `SpG-NGN` | 6 | `4,5` | `False` | `5` | `False` | 30% |
| `ABE_plus_pos5_GCT` | `TTAAATGTCAAGTTCTGCAC` | `GCT` | `SpRY-NYN` | 5 | `4` | `False` | `none` | `True` | 35% |
| `ABE_plus_pos4_CTA` | `TAAATGTCAAGTTCTGCACG` | `CTA` | `SpRY-NYN` | 4 | `none` | `True` | `out_of_window` | `False` | 40% |

## 2. Blue -> Brown reversal (`G -> A`) CBE candidates (`-` strand `C -> T` on `G` allele)

| Guide ID | Spacer (5'->3') | PAM | PAM class | Target pos | Byst. C (BE4 4-8) | Clean BE4? | Byst. C (YE1 5-7) | Clean YE1? | GC% |
| --- | --- | --- | --- | ---: | --- | --- | --- | --- | ---: |
| `CBE_minus_pos4_ACT` | `ACACTTAATGCTCAAATGAA` | `ACT` | `SpRY-NYN` | 4 | `none` | `True` | `out_of_window` | `False` | 30% |
| `CBE_minus_pos5_AAC` | `GACACTTAATGCTCAAATGA` | `AAC` | `SpRY-NRN` | 5 | `none` | `True` | `none` | `True` | 35% |
| `CBE_minus_pos6_AAA` | `TGACACTTAATGCTCAAATG` | `AAA` | `SpRY-NRN` | 6 | `4` | `False` | `none` | `True` | 35% |
| `CBE_minus_pos7_GAA` | `TTGACACTTAATGCTCAAAT` | `GAA` | `SpRY-NRN` | 7 | `5` | `False` | `5` | `False` | 30% |
| `CBE_minus_pos8_TGA` | `CTTGACACTTAATGCTCAAA` | `TGA` | `SpG-NGN` | 8 | `6` | `False` | `out_of_window` | `False` | 35% |

## 3. Reversible CRISPRi (`dCas9-KRAB`) enhancer-core tiling (±60 bp)

- **SpCas9-NGG guides within ±60 bp:** `9` total (`8` allele-invariant guides that do not overlap `rs12913832`, avoiding heterozygous `A/G` spacer mismatches).
- **Additional SpG-NGN guides within ±60 bp:** `43`.
- **Top 8 nearest `SpCas9-NGG` guides:**

| Guide ID | Strand | Offset (bp) | PAM | Overlaps SNP? | GC% | Poly-T? |
| --- | --- | ---: | --- | --- | ---: | --- |
| `CRISPRi_minus_-8bp_TGG` | `-` | -8.0 | `TGG` | `True` | 25% | `False` |
| `CRISPRi_plus_+18bp_AGG` | `+` | +18.0 | `AGG` | `False` | 45% | `False` |
| `CRISPRi_plus_+19bp_GGG` | `+` | +19.0 | `GGG` | `False` | 45% | `False` |
| `CRISPRi_plus_+20bp_GGG` | `+` | +20.0 | `GGG` | `False` | 50% | `False` |
| `CRISPRi_minus_-21bp_TGG` | `-` | -21.0 | `TGG` | `False` | 55% | `False` |
| `CRISPRi_plus_+26bp_AGG` | `+` | +26.0 | `AGG` | `False` | 60% | `False` |
| `CRISPRi_plus_-34bp_AGG` | `+` | -34.0 | `AGG` | `False` | 55% | `False` |
| `CRISPRi_plus_-39bp_AGG` | `+` | -39.0 | `AGG` | `False` | 50% | `False` |

![HERC2 rs12913832 PAM, bystander and CRISPRi map](herc2_locus_pam_map.svg)

## Interpretation boundaries (aligned with `base-editing-evidence`)

- Window cleanliness is only one axis of editing precision; Cas9-dependent/independent DNA off-targets, RNA deamination, indels, cell-level zygosity, and intracameral anterior-stroma delivery remain completely unresolved.
- Even an ideal `rs12913832` `A->G` conversion would not distinguish anterior stromal `Uveal_Melanocyte` from posterior `Iris_PPE` unless delivery or transcriptional control is compartment-restricted (`HERC2`/`OCA2` co-expression across iris compartments is quantified in `iris-anterior-selectivity-2026-12-06`).
- For reversible `dCas9-KRAB` CRISPRi, epigenetic silencing duration after editor clearance is unestablished in adult post-mitotic human iris stromal melanocytes.
