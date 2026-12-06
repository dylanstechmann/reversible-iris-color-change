# Track A & Track B Structural Modeling Audit: MC1R/ASIP & AlphaFold TYR vs TYRP1 (2026-12-06)

*Generated 2026-12-06 from experimental RCSB cryo-EM/NMR/X-ray structures (`7F4H`, `7F4I`, `9K3P`, `1Y7J`, `1Y7K`, `5M8Q`, `9EY5`, `9EY7`) and AlphaFold DB v6 models (`AF-P14679-F1` human TYR, `AF-P42127-F1` human ASIP). Personal hobby and learning project; AI-run computation pending owner and scientific review. AlphaFold coordinates are strictly flagged `non_experimental_alphafold_hypothesis_only`; no docking scores were fabricated.*

## 1. Track B — MC1R Constitutive Activation (`9K3P`) vs Agonist (`7F4H`) & SHU9119 (`7F4I`)

- **Global transmembrane backbone similarity (257 shared chain-R C-alpha atoms):** `7F4I` (SHU9119) aligns to `7F4H` (afamelanotide) with **RMSD `0.66` Å**, and **unliganded constitutive `9K3P`** aligns to `7F4H` with **RMSD `1.329` Å** (`1.319` Å vs `7F4I`).
- **Active TM3–TM6 cytoplasmic cavity maintained without any ligand or Ca2+:** `R142(DRY)`–`T242(TM6)` C-alpha distance is `13.598` Å in `7F4H`, `13.833` Å in `7F4I`, and **`12.766` Å in unliganded `9K3P`** (aligned `W254` CWxP toggle shift `1.253` Å; `Y298` NPxxY shift `0.526` Å).
- **Orthosteric `Ca2+` acidic triad (`E94`/`D117`/`D121`):** Both `7F4H` and `7F4I` retain a bound `Ca2+` cofactor bridging `E94`/`D117`/`D121`, whereas `9K3P` carries **no `Ca2+` ion (`has_ca2_ion = False`)** yet still stabilizes the active Gs-coupled conformation — directly illustrating why a Track B depigmenting MC1R ligand must act as an **inverse agonist** (actively stabilizing an inactive TM6-inward state) rather than merely blocking α-MSH.

## 2. Human ASIP Endogenous Inverse-Agonist Cysteine Knot (`1Y7J` / `1Y7K` NMR & `AF-P42127-F1`)

- **Observed cysteine-knot disulfide topology (`1Y7J` NMR, residues 93–132):** `5` disulfide bonds resolved (`CYS93-CYS108, CYS100-CYS114, CYS107-CYS125, CYS111-CYS132, CYS116-CYS123`), locking both the central `ARG117-PHE118-PHE119` active loop and the C-terminal MC1R-selectivity loop (`125–132`: `CRVLSLNC`, `C125–C132` C-alpha span `14.029` Å).
- **Pharmacophore geometry contrast:** In `1Y7J`, `ARG117–PHE119` C-alpha span is `6.996` Å (`ARG117–PHE118`: `3.785` Å), structurally presented on a rigid beta-hairpin constrained by five disulfides — distinct from the flexible `Ca2+`-bridged `DPN7–ARG8–TRP9` / `4J2–ARG5–TRP6` agonist pose in `7F4H`/`7F4I`. Wild-type AlphaFold ASIP (`AF-P42127-F1`, `non_experimental_alphafold_hypothesis_only`, mean pLDDT `87.6` across 93–132) aligns to `1Y7J` with RMSD `3.664` Å. Consistent with Patel et al. (2010, PMID `20831872`), the 6-aa C-terminal disulfide loop (`125–132`) is required for MC1R selectivity and inverse agonism over MC4R.

## 3. Track A — AlphaFold Human TYR (`AF-P14679-F1`) vs Experimental Human TYRP1 (`5M8Q`/`9EY5`/`9EY7`)

> **Model tier:** `non_experimental_alphafold_hypothesis_only` (`docking_score_fabricated: False`). Human TYR (`P14679`) still has **zero** experimental catalytic structures in RCSB PDB.

- **Global catalytic-domain alignment:** `AF-P14679-F1` ectodomain shares `47.9%` sequence identity with experimental human `TYRP1` (`5M8Q` chain A) and superimposes over `381` core C-alpha pairs with **RMSD `0.95` Å** (mean AlphaFold pocket pLDDT `98.01`, min `95.94`).
- **Exact conservation of the dinuclear metal center (6/6 histidines conserved):** All six metal-coordinating histidines align 1-to-1 with sub-Ångström backbone agreement (`HIS192->HIS180, HIS215->HIS202, HIS224->HIS211, HIS377->HIS363, HIS381->HIS367, HIS404->HIS390`), while TYRP1 coordinates **Zn2+** (`ZnA–ZnB = 3.524` Å) rather than TYR's catalytically active dinuclear **Cu2+** center.
- **Divergent second-shell gatekeeper residues (5 substitutions around the `KOJ` / `2,4-DOPA` cleft):** These exact substitutions separate human TYR from human TYRP1 and explain why resorcinyl-thiazole inhibitors (`thiamidol`, `KT-939`) require human-TYR-specific structural validation rather than TYRP1/mushroom-TYR extrapolation:

| TYRP1 (5M8Q) | Aligned human TYR (AF-P14679-F1) | Dist to Zn (Å) | Dist to KOJ (Å) | 9EY5 (S)-DOPA? | 9EY7 (R)-DOPA? | Cα sep (Å) | AF TYR pLDDT |
| --- | --- | ---: | ---: | --- | --- | ---: | ---: |
| `SER214` | `ALA201` | 4.78 | 6.99 | `False` | `False` | 0.623 | 98.38 |
| `LEU382` | `ILE368` | 8.43 | 3.34 | `True` | `True` | 0.528 | 97.62 |
| `GLY388` | `MET374` | 6.53 | 4.02 | `False` | `False` | 0.273 | 97.44 |
| `GLY389` | `SER375` | 8.47 | 2.87 | `True` | `True` | 0.851 | 96.81 |
| `LEU403` | `HIS389` | 4.57 | 7.33 | `False` | `False` | 0.466 | 98.75 |

## 4. Track A parent vs masked prodrug 3D steric & chelation audit

| Compound | Class | Heavy atoms | Free phenolic OH | 3D max span (Å) | Δ span vs thiamidol (Å) | 3D Rg (Å) | Ready to chelate Cu? |
| --- | --- | ---: | ---: | ---: | ---: | ---: | --- |
| `4_butylresorcinol` | `parent` | 12 | 2 | 8.78 | -3.69 | 2.80 | `True` |
| `thiamidol` | `parent` | 19 | 2 | 12.47 | +0.00 | 3.78 | `True` |
| `kt939` | `parent` | 20 | 2 | 12.32 | -0.15 | 3.93 | `True` |
| `thiamidol_diacetate` | `prodrug_diester` | 25 | 0 | 14.46 | +1.99 | 4.30 | `False` |
| `kt939_diacetate` | `prodrug_diester` | 26 | 0 | 15.68 | +3.21 | 4.62 | `False` |
| `thiamidol_dipivalate` | `prodrug_bulky_diester` | 31 | 0 | 14.74 | +2.27 | 4.71 | `False` |
| `thiamidol_cationic_amide` | `cationic_depot_probe` | 22 | 2 | 14.43 | +1.96 | 4.63 | `True` |

- **Mechanistic takeaway:** Intact phenolic diester prodrugs (`thiamidol_diacetate`, `kt939_diacetate`, `thiamidol_dipivalate`) have **0 free phenolic OH groups** (ablating the resorcinol Cu-binding pharmacophore) and expand 3D heavy-atom span by `+1.99` to `+3.21` Å relative to `thiamidol` (vs `5M8Q` KOJ-cleft mean Cα diameter `14.22` Å). Consequently, prodrugs are **inactive pro-moieties that strictly depend on ocular esterase unmasking (`CES1`/`CES2`/hydrolases)** before reaching active human TYR.

![MC1R active-state conservation and AF-TYR vs TYRP1 structural audit](structural_modeling_overview.svg)
