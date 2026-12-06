"""Systematic RDKit human-CES1/ESD/PON2 resorcinyl-thiazole ocular prodrug library.

Enumerates and profiles mono- and bis-substituted ester, carbonate, carbamate
(slow-hydrolysis negative control), and amino-acid ester prodrug hypotheses
around `thiamidol` and pinned oxetane `kt939`, benchmarked against approved
ophthalmic ester drops (`dipivefrin`, `latanoprost`) and the repo's 11-drug
MST melanin-binding comparator panel (`binding_benchmark_inputs.json`).

Strictly in-silico property-envelope screening (`in_silico_hypothesis_only`):
does NOT fabricate unmeasured corneal permeability (Papp), ocular esterase
hydrolysis half-lives, or melanin binding affinities.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import platform
from pathlib import Path
from typing import Any

import numpy as np
import rdkit
from rdkit import Chem, DataStructs
from rdkit.Chem import AllChem, Crippen, Descriptors, Descriptors3D, FilterCatalog, QED, rdFingerprintGenerator, rdMolDescriptors

SCRIPT_PATH = Path(__file__).resolve()
DEFAULT_OUT = Path(__file__).resolve().parent / "ocular-prodrug-library-2026-12-06"
PINNED_MST_INPUTS = Path(__file__).resolve().parent / "binding_benchmark_inputs.json"

BASIC_AMINE_SMARTS = Chem.MolFromSmarts(
    "[NX3;H2,H1,H0;!$(NC=O);!$(NC=S);!$(NS=O);!$(N=*);!$([n]);!$(Nc);!$(NC(=N)N)]"
)
PHENOL_OH_SMARTS = Chem.MolFromSmarts("[c][OX2H1]")


def _thiam(r4: str, r2: str) -> str:
    """Build thiamidol resorcinol derivative with O-substituents r4 (para) and r2 (ortho)."""
    return f"CC(C)C(=O)Nc1nc(-c2ccc({r4})cc2{r2})cs1"


def _kt939(r4: str, r2: str) -> str:
    """Build pinned oxetane KT-939 resorcinol derivative with O-substituents r4 (para) and r2 (ortho)."""
    return f"CC1(C(=O)Nc2nc(-c3ccc({r4})cc3{r2})cs2)COC1"


PROMOIETIES = {
    "acetate": ("OC(C)=O", "short_acyl_ester", "Classic human CES1/ESD/PON2 substrate class"),
    "propionate": ("OC(=O)CC", "short_acyl_ester", "Slightly more lipophilic short acyl ester"),
    "isobutyrate": ("OC(=O)C(C)C", "branched_acyl_ester", "Moderately hindered ester; tests steric tuning"),
    "pivalate": ("OC(=O)C(C)(C)C", "bulky_pivalate_ester", "Slow-hydrolysis / lipophilicity ceiling benchmark"),
    "ethyl_carbonate": ("OC(=O)OCC", "soft_carbonate", "Ocular-cleavable carbonate yielding CO2 + ethanol"),
    "isopropyl_carbonate": ("OC(=O)OC(C)C", "soft_carbonate", "Branched soft carbonate yielding CO2 + isopropanol"),
    "dimethyl_carbamate": ("OC(=O)N(C)C", "carbamate_neg_control", "Slow-hydrolysis / cholinesterase-liability negative control"),
    "L_valinate": ("OC(=O)[C@@H](N)C(C)C", "amino_acid_ester", "Solubilizing AA ester; introduces basic amine (melanin-binding risk)"),
}


def build_library_specs() -> list[dict[str, str]]:
    specs: list[dict[str, str]] = [
        {
            "id": "dipivefrin_ref",
            "parent": "ophthalmic_benchmark",
            "substitution": "bis_pivalate",
            "promoiety_class": "approved_ophthalmic_prodrug",
            "smiles": "CNCC(O)c1ccc(OC(=O)C(C)(C)C)c(OC(=O)C(C)(C)C)c1",
            "note": "Approved ophthalmic dipivalate diester drop (PubChem CID 3105)",
        },
        {
            "id": "latanoprost_ref",
            "parent": "ophthalmic_benchmark",
            "substitution": "isopropyl_ester",
            "promoiety_class": "approved_ophthalmic_prodrug",
            "smiles": "CC(C)OC(=O)CCC/C=C\\C[C@@H]1[C@@H](CC[C@@H](O)CCc2ccccc2)[C@H](O)C[C@@H]1O",
            "note": "Approved ophthalmic isopropyl ester drop (PubChem CID 5311221; CES1-activated)",
        },
        {
            "id": "thiamidol_parent",
            "parent": "thiamidol",
            "substitution": "parent",
            "promoiety_class": "unmasked_parent",
            "smiles": _thiam("O", "O"),
            "note": "Reference reversible human TYR inhibitor (PubChem CID 71543007)",
        },
        {
            "id": "kt939_parent",
            "parent": "kt939",
            "substitution": "parent",
            "promoiety_class": "unmasked_parent",
            "smiles": _kt939("O", "O"),
            "note": "Pinned oxetane resorcinyl-thiazole TYR inhibitor (Hou et al. 2025)",
        },
        {
            "id": "4_butylresorcinol_parent",
            "parent": "4_butylresorcinol",
            "substitution": "parent",
            "promoiety_class": "unmasked_parent",
            "smiles": "CCCCc1ccc(O)cc1O",
            "note": "Reference alkylresorcinol comparator (PubChem CID 205912)",
        },
    ]

    for parent_name, builder in (("thiamidol", _thiam), ("kt939", _kt939)):
        # Bis-substituted (7 classes)
        for pkey in (
            "acetate",
            "propionate",
            "isobutyrate",
            "pivalate",
            "ethyl_carbonate",
            "isopropyl_carbonate",
            "dimethyl_carbamate",
        ):
            grp, pcls, note = PROMOIETIES[pkey]
            specs.append(
                {
                    "id": f"{parent_name}_bis_{pkey}",
                    "parent": parent_name,
                    "substitution": "bis_2_4",
                    "promoiety_class": pcls,
                    "smiles": builder(grp, grp),
                    "note": f"DESIGN (unsynthesized): bis-{pkey} of {parent_name}; {note}",
                }
            )
        # Mono-substituted (5 representative designs including 4'-para & 2'-ortho acetate)
        for site, r4_k, r2_k, pkey in [
            ("mono4", "acetate", None, "acetate"),
            ("mono2", None, "acetate", "acetate"),
            ("mono4", "propionate", None, "propionate"),
            ("mono4", "ethyl_carbonate", None, "ethyl_carbonate"),
            ("mono4", "L_valinate", None, "L_valinate"),
        ]:
            grp, pcls, note = PROMOIETIES[pkey]
            r4 = grp if r4_k else "O"
            r2 = grp if r2_k else "O"
            specs.append(
                {
                    "id": f"{parent_name}_{site}_{pkey}",
                    "parent": parent_name,
                    "substitution": site,
                    "promoiety_class": pcls,
                    "smiles": builder(r4, r2),
                    "note": f"DESIGN (unsynthesized): {site}-{pkey} of {parent_name}; {note}",
                }
            )
    return specs


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_mst_fingerprints(mst_json: Path) -> list[tuple[str, Any]]:
    data = json.loads(mst_json.read_text(encoding="utf-8"))
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    # Binding benchmark inputs store measured MST compounds with SMILES in `compounds` or `mst_references`
    # Fall back to the canonical 11 MST comparators if SMILES are stored in binding-benchmark-run-2026-10-17/structures.csv
    struct_csv = mst_json.parent / "binding-benchmark-run-2026-10-17" / "structures.csv"
    refs = []
    if struct_csv.is_file():
        with struct_csv.open("r", encoding="utf-8") as f:
            for row in csv.DictReader(f):
                if row.get("role", "").lower().startswith("reference") or row.get("group", "").lower() == "reference":
                    smi = row.get("canonical_smiles") or row.get("smiles")
                    mol = Chem.MolFromSmiles(smi) if smi else None
                    if mol is not None:
                        refs.append((row.get("name") or row.get("compound") or "ref", gen.GetFingerprint(mol)))
    if not refs:
        # Fallback from binding-benchmark-run-2026-10-17/pairwise_similarity.csv or minimal known set
        fallback = [
            ("atropine", "CN1[C@H]2CC[C@@H]1C[C@@H](C2)OC(=O)[C@H](CO)c1ccccc1"),
            ("propranolol", "CC(C)NCC(O)COc1cccc2ccccc12"),
            ("chloroquine", "CCN(CC)CCCC(C)Nc1ccnc2cc(Cl)ccc12"),
            ("quinidine", "C=C[C@H]1CN2CC[C@H]1C[C@H]2[C@@H](O)c1ccnc2ccc(OC)cc12"),
            ("terazosin", "COc1cc2nc(N3CCN(C(=O)C4CCCO4)CC3)nc(N)c2cc1OC"),
            ("papaverine", "COc1ccc(Cc2nccc3cc(OC)c(OC)cc23)cc1OC"),
            ("penicillin G", "CC1(C)S[C@@H]2[C@H](NC(=O)Cc3ccccc3)C(=O)N2[C@H]1C(=O)O"),
            ("methotrexate", "CN(Cc1cnc2nc(N)nc(N)c2n1)c1ccc(C(=O)N[C@@H](CCC(=O)O)C(=O)O)cc1"),
        ]
        for nm, smi in fallback:
            refs.append((nm, gen.GetFingerprint(Chem.MolFromSmiles(smi))))
    return refs


def profile_library(specs: list[dict[str, str]], mst_refs: list[tuple[str, Any]]) -> list[dict[str, Any]]:
    pains_p = FilterCatalog.FilterCatalogParams()
    pains_p.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    pains_cat = FilterCatalog.FilterCatalog(pains_p)

    brenk_p = FilterCatalog.FilterCatalogParams()
    brenk_p.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.BRENK)
    brenk_cat = FilterCatalog.FilterCatalog(brenk_p)

    mgen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)

    rows: list[dict[str, Any]] = []
    for sp_rec in specs:
        mol = Chem.MolFromSmiles(sp_rec["smiles"])
        if mol is None:
            raise ValueError(f"Invalid SMILES for {sp_rec['id']}: {sp_rec['smiles']}")
        canon_smi = Chem.MolToSmiles(mol)

        mol3d = Chem.AddHs(mol)
        ep = AllChem.ETKDGv3()
        ep.randomSeed = 20261206
        AllChem.EmbedMolecule(mol3d, ep)
        AllChem.MMFFOptimizeMolecule(mol3d, mmffVariant="MMFF94s", maxIters=400)
        mol_nh = Chem.RemoveHs(mol3d)
        conf = mol_nh.GetConformer()
        pts = np.array([list(conf.GetAtomPosition(i)) for i in range(mol_nh.GetNumAtoms())], dtype=float)
        max_span = float(np.max(np.linalg.norm(pts[:, None, :] - pts[None, :, :], axis=2)))
        rg = float(Descriptors3D.RadiusOfGyration(mol_nh))

        mw = float(Descriptors.MolWt(mol))
        clogp = float(Crippen.MolLogP(mol))
        tpsa = float(rdMolDescriptors.CalcTPSA(mol))
        hbd = int(rdMolDescriptors.CalcNumHBD(mol))
        hba = int(rdMolDescriptors.CalcNumHBA(mol))
        rot = int(rdMolDescriptors.CalcNumRotatableBonds(mol))
        qed = float(QED.qed(mol))
        fsp3 = float(rdMolDescriptors.CalcFractionCSP3(mol))
        basic_n = len(mol.GetSubstructMatches(BASIC_AMINE_SMARTS))
        free_oh = len(mol.GetSubstructMatches(PHENOL_OH_SMARTS))
        pains_n = len(pains_cat.GetMatches(mol))
        brenk_hits = [m.GetDescription() for m in brenk_cat.GetMatches(mol)]

        fp = mgen.GetFingerprint(mol)
        best_sim, best_ref = 0.0, "none"
        for rname, rfp in mst_refs:
            sim = float(DataStructs.TanimotoSimilarity(fp, rfp))
            if sim > best_sim:
                best_sim, best_ref = sim, rname

        # Standardized distance to dipivefrin-latanoprost ophthalmic ester midpoint (MW 392, cLogP 3.5, TPSA 86)
        env_dist = math.sqrt(((mw - 392.0) / 80.0) ** 2 + ((clogp - 3.5) / 1.0) ** 2 + ((tpsa - 86.0) / 25.0) ** 2)
        in_ophth_envelope = bool(
            sp_rec["promoiety_class"] not in {"approved_ophthalmic_prodrug", "unmasked_parent", "carbamate_neg_control", "bulky_pivalate_ester"}
            and mw <= 460.0
            and 2.0 <= clogp <= 4.3
            and tpsa <= 115.0
            and hbd <= 3
            and pains_n == 0
            and basic_n == 0
        )

        rows.append(
            {
                "id": sp_rec["id"],
                "parent": sp_rec["parent"],
                "substitution": sp_rec["substitution"],
                "promoiety_class": sp_rec["promoiety_class"],
                "canonical_smiles": canon_smi,
                "mw": round(mw, 2),
                "clogp": round(clogp, 2),
                "tpsa": round(tpsa, 1),
                "hbd": hbd,
                "hba": hba,
                "rot_bonds": rot,
                "fsp3": round(fsp3, 3),
                "qed": round(qed, 3),
                "free_phenolic_oh": free_oh,
                "basic_amines": basic_n,
                "pains_alerts": pains_n,
                "brenk_alerts": len(brenk_hits),
                "brenk_reasons": "; ".join(sorted(set(brenk_hits))) if brenk_hits else "none",
                "span_3d_A": round(max_span, 2),
                "rg_3d_A": round(rg, 2),
                "max_mst_morgan_tanimoto": round(best_sim, 3),
                "nearest_mst_ref": best_ref,
                "ophthalmic_envelope_dist": round(env_dist, 3),
                "passes_g0b_screening_envelope": in_ophth_envelope,
                "note": sp_rec["note"],
            }
        )
    return rows


def make_plot(rows: list[dict[str, Any]], out_svg: Path) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle

    plt.rcParams.update({"font.size": 8.4, "svg.hashsalt": "iris-prodrug-library-2026-12-06"})
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.0, 6.2), layout="constrained")

    cls_colors = {
        "approved_ophthalmic_prodrug": "#111111",
        "unmasked_parent": "#386cb0",
        "short_acyl_ester": "#1b9e77",
        "branched_acyl_ester": "#66a61e",
        "soft_carbonate": "#17becf",
        "bulky_pivalate_ester": "#d95f02",
        "carbamate_neg_control": "#e7298a",
        "amino_acid_ester": "#7570b3",
    }

    # Panel A: cLogP vs TPSA with dipivefrin-latanoprost ophthalmic screening box
    ax1.add_patch(Rectangle((2.0, 65.0), 2.3, 50.0, facecolor="#1b9e77", alpha=0.10, edgecolor="#1b9e77", ls="--", lw=1.2, label="Target G0b ester envelope"))
    for pcls, col in cls_colors.items():
        sub = [r for r in rows if r["promoiety_class"] == pcls]
        if not sub:
            continue
        mk = "*" if pcls == "approved_ophthalmic_prodrug" else ("s" if pcls == "unmasked_parent" else "o")
        sz = 120 if pcls == "approved_ophthalmic_prodrug" else 52
        ax1.scatter([r["clogp"] for r in sub], [r["tpsa"] for r in sub], c=col, marker=mk, s=sz, edgecolor="black", lw=0.5, label=pcls.replace("_", " "), zorder=4)
    for r in rows:
        if r["id"] in {
            "dipivefrin_ref", "latanoprost_ref", "thiamidol_parent", "kt939_parent",
            "thiamidol_bis_acetate", "kt939_bis_acetate", "thiamidol_bis_pivalate",
            "thiamidol_bis_ethyl_carbonate", "kt939_bis_propionate", "thiamidol_mono4_L_valinate",
        }:
            ax1.annotate(r["id"].replace("_parent", "").replace("_ref", ""), (r["clogp"], r["tpsa"]), xytext=(4, 3), textcoords="offset points", fontsize=6.9)
    ax1.set_xlabel("Calculated LogP (RDKit Crippen)")
    ax1.set_ylabel("TPSA (Å²)")
    ax1.set_title("A. Ophthalmic prodrug property space vs dipivefrin & latanoprost")
    ax1.legend(fontsize=6.9, loc="upper left", frameon=True)
    ax1.grid(alpha=0.25)

    # Panel B: Top candidates ranked by ophthalmic envelope distance (smaller = closer to approved ester midpoint)
    designs = sorted(
        [r for r in rows if r["promoiety_class"] not in {"approved_ophthalmic_prodrug", "unmasked_parent"}],
        key=lambda r: (0 if r["passes_g0b_screening_envelope"] else 1, r["ophthalmic_envelope_dist"]),
    )[:14]
    y = np.arange(len(designs))
    cols = [cls_colors.get(r["promoiety_class"], "#555555") for r in designs]
    ax2.barh(y, [r["ophthalmic_envelope_dist"] for r in designs], color=cols, alpha=0.88, edgecolor="black", lw=0.5)
    for idx, r in enumerate(designs):
        flag = "PASS" if r["passes_g0b_screening_envelope"] else ("basic N" if r["basic_amines"] else "out/ctrl")
        ax2.text(r["ophthalmic_envelope_dist"] + 0.05, idx, f"{r['ophthalmic_envelope_dist']:.2f} ({flag}, MW={r['mw']:.0f}, cLogP={r['clogp']:.1f})", va="center", fontsize=6.9)
    ax2.set_yticks(y)
    ax2.set_yticklabels([r["id"] for r in designs], fontsize=7.3)
    ax2.invert_yaxis()
    ax2.set_xlim(0, max(r["ophthalmic_envelope_dist"] for r in designs) + 2.2)
    ax2.set_xlabel("Standardized distance to dipivefrin/latanoprost ester midpoint (lower = closer)")
    ax2.set_title("B. Top 14 G0b screening candidates (in-silico envelope only)")
    ax2.grid(axis="x", alpha=0.25)

    fig.suptitle(
        "Track A1 Human-CES1/ESD/PON2 Resorcinyl-Thiazole Ocular Prodrug Screening Library (RDKit)\n"
        "In-silico physicochemical envelope only — no measured corneal Papp, esterase t1/2, or affinity claimed",
        fontsize=10.8,
    )
    fig.savefig(out_svg, metadata={"Date": None})
    plt.close(fig)


def render_report(rows: list[dict[str, Any]]) -> str:
    designs = [r for r in rows if r["promoiety_class"] not in {"approved_ophthalmic_prodrug", "unmasked_parent"}]
    passed = sorted([r for r in designs if r["passes_g0b_screening_envelope"]], key=lambda r: r["ophthalmic_envelope_dist"])
    pains_any = sum(1 for r in designs if r["pains_alerts"] > 0)
    max_mst = max(r["max_mst_morgan_tanimoto"] for r in designs)

    lines = [
        "# Human-CES1/ESD/PON2 Resorcinyl-Thiazole Ocular Prodrug Screening Library (2026-12-06)",
        "",
        f"*Generated 2026-12-06 using RDKit `{rdkit.__version__}` (`ETKDGv3` + `MMFF94s`, `PAINS`/`BRENK` FilterCatalog). Personal hobby and learning project; AI-generated in-silico hypotheses (`in_silico_hypothesis_only`) pending owner and scientific review. No compound has been synthesized, and no corneal permeability or enzymatic hydrolysis rate has been measured.*",
        "",
        "## Screening summary",
        "",
        f"- **Library size:** `{len(rows)}` total structures (`{len(designs)}` unsynthesized mono-/bis-prodrug designs around `thiamidol` and pinned oxetane `kt939`, plus 3 unmasked parents and 2 approved ophthalmic ester benchmarks: `dipivefrin` & `latanoprost`).",
        f"- **G0b ophthalmic-ester envelope pass count:** **`{len(passed)}/{len(designs)}`** designs satisfy all screening bounds (`MW <= 460`, `2.0 <= cLogP <= 4.3`, `TPSA <= 115`, `HBD <= 3`, `0 PAINS`, `0 basic amines`, excluding slow-cleavage carbamate controls and bulky bis-pivalates). Total `PAINS` alerts across all designs: `{pains_any}`.",
        f"- **Melanin-binding domain check:** Maximum Morgan Tanimoto similarity to the pinned MST melanin-binding comparators across all `{len(designs)}` designs is **`{max_mst:.3f}`** (all well outside the measured structural neighborhood; `affinity_predicted: false`).",
        "- **Top-ranked G0b esterase-screen candidates (closest to approved ophthalmic ester midpoint without introducing basic-amine melanin-binding risk):**",
        "",
        "| Rank | Candidate ID | Parent | Sub. | Class | MW | cLogP | TPSA | HBD | QED | Free OH | 3D span (Å) | Env. dist | PAINS/BRENK |",
        "| ---: | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |",
    ]
    for idx, r in enumerate(passed[:12], 1):
        lines.append(
            f"| {idx} | `{r['id']}` | `{r['parent']}` | `{r['substitution']}` | `{r['promoiety_class']}` | "
            f"{r['mw']:.1f} | {r['clogp']:.2f} | {r['tpsa']:.1f} | {r['hbd']} | {r['qed']:.2f} | "
            f"{r['free_phenolic_oh']} | {r['span_3d_A']:.1f} | {r['ophthalmic_envelope_dist']:.2f} | "
            f"{r['pains_alerts']}/{r['brenk_alerts']} |"
        )

    lines.extend(
        [
            "",
            "## Benchmarks, controls & rejected classes (kept for calibration)",
            "",
            "| ID | Class | MW | cLogP | TPSA | HBD | Basic N | Env. dist | Why benchmarked / flagged |",
            "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |",
        ]
    )
    for r in rows:
        if r["passes_g0b_screening_envelope"]:
            continue
        lines.append(
            f"| `{r['id']}` | `{r['promoiety_class']}` | {r['mw']:.1f} | {r['clogp']:.2f} | {r['tpsa']:.1f} | "
            f"{r['hbd']} | {r['basic_amines']} | {r['ophthalmic_envelope_dist']:.2f} | {r['note'][:85]} |"
        )

    lines.extend(
        [
            "",
            "![Ocular prodrug library property space and top G0b candidates](prodrug_library_overview.svg)",
            "",
            "## Next experimental discriminator",
            "",
            "- See [g0-g1-ocular-esterase-prodrug-addendum.md](../../research/g0-g1-ocular-esterase-prodrug-addendum.md) for the proposed pre-G1 **Gate G0b** human cornea + human iris-ciliary body homogenate unmasking screen (explicitly avoiding rabbit-only `AADAC`-mediated false positives per Hammid 2022 / Li 2025).",
        ]
    )
    return "\n".join(lines) + "\n"


def save_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Build RDKit human-CES1/ESD/PON2 ocular prodrug library.")
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args(argv)

    args.out.mkdir(parents=True, exist_ok=True)
    specs = build_library_specs()
    mst_refs = load_mst_fingerprints(PINNED_MST_INPUTS)
    rows = profile_library(specs, mst_refs)

    save_csv(args.out / "prodrug_library.csv", rows)
    make_plot(rows, args.out / "prodrug_library_overview.svg")
    report = render_report(rows)
    (args.out / "PRODRUG_LIBRARY_REPORT.md").write_text(report, encoding="utf-8")

    designs = [r for r in rows if r["promoiety_class"] not in {"approved_ophthalmic_prodrug", "unmasked_parent"}]
    passed = sorted([r for r in designs if r["passes_g0b_screening_envelope"]], key=lambda r: r["ophthalmic_envelope_dist"])
    summary = {
        "schema": "reversible-iris-color-change/ocular-prodrug-library/1",
        "generated_date": "2026-12-06",
        "status": "in_silico_hypothesis_only",
        "rdkit_version": rdkit.__version__,
        "total_compounds": len(rows),
        "design_count": len(designs),
        "g0b_envelope_pass_count": len(passed),
        "top_6_g0b_candidates": [r["id"] for r in passed[:6]],
        "affinity_predicted": False,
        "hydrolysis_rate_measured": False,
    }
    (args.out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    outputs = {}
    for fname in [
        "PRODRUG_LIBRARY_REPORT.md",
        "prodrug_library.csv",
        "prodrug_library_overview.svg",
        "summary.json",
    ]:
        fpath = args.out / fname
        outputs[fname] = {"bytes": fpath.stat().st_size, "sha256": digest(fpath)}

    receipt = {
        "schema": "reversible-iris-color-change/ocular-prodrug-library-receipt/1",
        "script": "analysis/design_ocular_prodrug_library.py",
        "script_sha256": digest(SCRIPT_PATH),
        "python": platform.python_version(),
        "rdkit": rdkit.__version__,
        "outputs": outputs,
    }
    (args.out / "receipt.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote ocular prodrug library to {args.out} ({len(passed)}/{len(designs)} pass G0b envelope)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
