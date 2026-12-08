#!/usr/bin/env python3
"""Deterministic corrected-comparator reconciliation for the two Wave 1-4 medium audit bugs.

Recomputes, from pinned inputs only:
  1. Morgan Tanimoto (radius 2, 2048 bits) for all 29 ocular-prodrug-library rows and
     all 22 melanin-chemistry-followup rows against all 11 MST references loaded from
     `binding-benchmark-run-2026-10-17/identities.csv` and cross-checked against
     `binding_benchmark_inputs.json` (fails closed unless exactly 11 references load).
  2. Heavy-atom ETKDGv3/MMFF94s 3D descriptors (seed 20261206) for the 7-compound
     Track A steric panel using the pinned canonical oxetane KT-939 SMILES from
     `kt939-comparison-run-2026-10-22/structures.csv` instead of the isovaleryl amide
     drift in `analyze_mc1r_tyr_structural_models.py`.

Archived runs remain untouched; this is an additive corrected comparator result set with
per-row deltas versus the archived `prodrug_library.csv` and
`structural-modeling-2026-12-06/prodrug_steric_comparison.csv` values.

Deterministic and software-only: no affinity prediction, no wet-lab or clinical claims.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import platform
import sys
from pathlib import Path
from typing import Any

import numpy as np
import rdkit
from rdkit import Chem, DataStructs
from rdkit.Chem import AllChem, Descriptors3D, rdFingerprintGenerator

SCRIPT_PATH = Path(__file__).resolve()
ANALYSIS_DIR = Path(__file__).resolve().parent
REPO_ROOT = ANALYSIS_DIR.parent
DEFAULT_OUT = ANALYSIS_DIR / "chemistry-comparator-reconciliation-run-2026-12-08"

IDENTITIES = ANALYSIS_DIR / "binding-benchmark-run-2026-10-17" / "identities.csv"
BENCH_INPUTS = ANALYSIS_DIR / "binding_benchmark_inputs.json"
LIBRARY = ANALYSIS_DIR / "ocular-prodrug-library-2026-12-06" / "prodrug_library.csv"
FOLLOWUP = ANALYSIS_DIR / "melanin-chemistry-followup-2026-12-06" / "extended_descriptors.csv"
STERIC_ARCHIVE = ANALYSIS_DIR / "structural-modeling-2026-12-06" / "prodrug_steric_comparison.csv"
KT939_STRUCTURES = ANALYSIS_DIR / "kt939-comparison-run-2026-10-22" / "structures.csv"
ASSUMPTIONS = ANALYSIS_DIR / "chemistry_comparator_reconciliation_assumptions.json"

EXPECTED_REF_COUNT = 11
EXPECTED_LIBRARY_COUNT = 29
EXPECTED_FOLLOWUP_COUNT = 22
SEED = 20261206
RADIUS = 2
BITS = 2048
TANIMOTO_TOL = 0.0006
SPAN_TOL = 0.02

PHENOL_OH_SMARTS = Chem.MolFromSmarts("[c][OX2H1]")
CANONICAL_KT939 = "CC1(C(=O)Nc2nc(-c3ccc(O)cc3O)cs2)COC1"
OXETANE_KT939_DIACETATE = "CC1(C(=O)Nc2nc(-c3ccc(OC(C)=O)cc3OC(C)=O)cs2)COC1"

PANEL: list[tuple[str, str, str]] = [
    ("4_butylresorcinol", "parent", "CCCCc1ccc(O)cc1O"),
    ("thiamidol", "parent", "CC(C)C(=O)Nc1nc(-c2ccc(O)cc2O)cs1"),
    ("kt939", "parent", CANONICAL_KT939),
    ("thiamidol_diacetate", "prodrug_diester", "CC(C)C(=O)Nc1nc(-c2ccc(OC(C)=O)cc2OC(C)=O)cs1"),
    ("kt939_diacetate", "prodrug_diester", OXETANE_KT939_DIACETATE),
    ("thiamidol_dipivalate", "prodrug_bulky_diester", "CC(C)C(=O)Nc1nc(-c2ccc(OC(=O)C(C)(C)C)cc2OC(=O)C(C)(C)C)cs1"),
    ("thiamidol_cationic_amide", "cationic_depot_probe", "CN(C)CCCC(=O)Nc1nc(-c2ccc(O)cc2O)cs1"),
]


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def load_references(identities: Path, bench_inputs: Path) -> list[tuple[str, str, Any]]:
    rows = read_csv(identities)
    require(rows, f"{identities}: empty identities table")
    refs = [r for r in rows if (r.get("role") or "").strip().lower() == "reference"]
    require(
        len(refs) == EXPECTED_REF_COUNT,
        f"{identities}: expected exactly {EXPECTED_REF_COUNT} references, found {len(refs)}",
    )
    ids = [r["id"] for r in refs]
    require(len(set(ids)) == len(ids), f"{identities}: duplicate reference ids")

    bench = json.loads(bench_inputs.read_text(encoding="utf-8"))
    bench_ids = [r["id"] for r in bench["reference_2020"]]
    require(
        len(bench_ids) == EXPECTED_REF_COUNT,
        f"{bench_inputs}: expected exactly {EXPECTED_REF_COUNT} reference_2020 ids, found {len(bench_ids)}",
    )
    require(
        set(bench_ids) == set(ids),
        f"{bench_inputs}: reference id set differs from identities.csv",
    )

    gen = rdFingerprintGenerator.GetMorganGenerator(radius=RADIUS, fpSize=BITS)
    out: list[tuple[str, str, Any]] = []
    seen: set[str] = set()
    for row in refs:
        smi = (row.get("parent_smiles") or row.get("original_smiles") or "").strip()
        require(bool(smi), f"{identities}: missing SMILES for reference {row['id']}")
        mol = Chem.MolFromSmiles(smi)
        require(mol is not None, f"{identities}: unparseable SMILES for reference {row['id']}")
        canon = Chem.MolToSmiles(mol)
        require(canon not in seen, f"{identities}: duplicate reference structure {row['id']}")
        seen.add(canon)
        out.append((row["id"], row.get("name") or row["id"], gen.GetFingerprint(mol)))
    return out


def load_panel_structures(path: Path, expected: int, label: str) -> list[dict[str, str]]:
    rows = read_csv(path)
    require(rows, f"{path}: empty {label} table")
    require(
        len(rows) == expected,
        f"{path}: expected exactly {expected} {label} structures, found {len(rows)}",
    )
    for row in rows:
        smi = (row.get("canonical_smiles") or "").strip()
        row_id = row.get("id") or row.get("compound") or "<unknown>"
        require(bool(smi), f"{path}: missing canonical_smiles for {row_id}")
        require(Chem.MolFromSmiles(smi) is not None, f"{path}: unparseable SMILES for {row_id}")
    return rows


def nearest_reference(fp: Any, refs: list[tuple[str, str, Any]]) -> tuple[float, str, str]:
    best_sim, best_name, best_id = -1.0, "none", "none"
    for ref_id, ref_name, ref_fp in refs:
        sim = float(DataStructs.TanimotoSimilarity(fp, ref_fp))
        if sim > best_sim:
            best_sim, best_name, best_id = sim, ref_name, ref_id
    return best_sim, best_name, best_id


def compute_mst_rows(
    rows: list[dict[str, str]],
    panel_name: str,
    refs: list[tuple[str, str, Any]],
    gen: Any,
) -> list[dict[str, Any]]:
    out = []
    for row in rows:
        fp = gen.GetFingerprint(Chem.MolFromSmiles(row["canonical_smiles"]))
        sims = {ref_id: float(DataStructs.TanimotoSimilarity(fp, ref_fp)) for ref_id, _, ref_fp in refs}
        best_sim, best_name, best_id = nearest_reference(fp, refs)
        out.append(
            {
                "panel": panel_name,
                "id": row.get("id") or row.get("compound") or "",
                "canonical_smiles": row["canonical_smiles"],
                "max_mst_morgan_tanimoto": round(best_sim, 6),
                "nearest_mst_ref": best_name,
                "nearest_mst_ref_id": best_id,
                "ref_similarities": {k: round(v, 6) for k, v in sorted(sims.items())},
            }
        )
    return out


def heavy_atom_descriptors(smiles: str) -> tuple[int, int, float, float]:
    mol = Chem.MolFromSmiles(smiles)
    require(mol is not None, f"unparseable panel SMILES: {smiles}")
    free_oh = len(mol.GetSubstructMatches(PHENOL_OH_SMARTS))
    mol_h = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = SEED
    embed_rc = AllChem.EmbedMolecule(mol_h, params)
    require(embed_rc == 0, f"ETKDGv3 embed failed: {smiles}")
    AllChem.MMFFOptimizeMolecule(mol_h, mmffVariant="MMFF94s", maxIters=400)
    mol_nh = Chem.RemoveHs(mol_h)
    conf = mol_nh.GetConformer()
    pts = np.array(
        [list(conf.GetAtomPosition(i)) for i in range(mol_nh.GetNumAtoms())], dtype=float
    )
    span = float(np.max(np.linalg.norm(pts[:, None, :] - pts[None, :, :], axis=2)))
    rg = float(Descriptors3D.RadiusOfGyration(mol_nh))
    return mol_nh.GetNumAtoms(), free_oh, span, rg


def compute_steric_rows(kt939_pin: str) -> list[dict[str, Any]]:
    struct_rows = read_csv(KT939_STRUCTURES)
    pinned_kt939 = next(
        (r for r in struct_rows if (r.get("compound") or "").strip().upper() == "KT-939"), None
    )
    require(pinned_kt939 is not None, f"{KT939_STRUCTURES}: missing KT-939 row")
    require(
        Chem.MolToSmiles(Chem.MolFromSmiles(pinned_kt939["canonical_smiles"]))
        == Chem.MolToSmiles(Chem.MolFromSmiles(CANONICAL_KT939)),
        f"{KT939_STRUCTURES}: pinned KT-939 SMILES differs from canonical oxetane",
    )

    computed: list[dict[str, Any]] = []
    for row_id, klass, smi in PANEL:
        atoms, free_oh, span, rg = heavy_atom_descriptors(smi)
        computed.append(
            {
                "compound": row_id,
                "class": klass,
                "canonical_smiles": smi,
                "heavy_atoms": atoms,
                "free_phenolic_OH_count": free_oh,
                "rdkit_3d_max_span_A": span,
                "rdkit_3d_rg_A": rg,
            }
        )
    thiamidol_span = next(r["rdkit_3d_max_span_A"] for r in computed if r["compound"] == "thiamidol")
    for rec in computed:
        rec["span_delta_vs_thiamidol_A"] = rec["rdkit_3d_max_span_A"] - thiamidol_span
        rec["resorcinol_OH_unmasked_for_metal_chelation"] = rec["free_phenolic_OH_count"] > 0
    return computed


PIN_TABLE = {
    "binding_reference_identities_sha256": IDENTITIES,
    "binding_benchmark_inputs_sha256": BENCH_INPUTS,
    "prodrug_library_csv_sha256": LIBRARY,
    "chemistry_followup_descriptors_sha256": FOLLOWUP,
    "structural_modeling_steric_comparison_sha256": STERIC_ARCHIVE,
    "pinned_kt939_structures_sha256": KT939_STRUCTURES,
}


def verify_pins(declared: dict[str, str]) -> dict[str, str]:
    actual: dict[str, str] = {}
    for key, path in PIN_TABLE.items():
        require(path.is_file(), f"missing input: {path}")
        require(key in declared, f"assumptions missing input pin {key!r}")
        require(_is_hex64(declared[key]), f"assumptions input pin {key!r} is not 64-hex")
        actual[key] = digest(path)
        require(
            actual[key] == declared[key],
            f"input pin drift for {path} (expected {declared[key]}, got {actual[key]})",
        )
    actual["assumptions_sha256"] = digest(ASSUMPTIONS)
    return actual


def _is_hex64(value: Any) -> bool:
    return isinstance(value, str) and len(value) == 64 and all(c in "0123456789abcdef" for c in value)


def assert_expected(mst: list[dict[str, Any]], steric: list[dict[str, Any]]) -> dict[str, Any]:
    by_id = {r["id"]: r for r in mst}
    dip = by_id["dipivefrin_ref"]
    piv = by_id["kt939_bis_pivalate"]
    require(dip["nearest_mst_ref_id"] == "nadolol", f"dipivefrin nearest {dip['nearest_mst_ref_id']!r} != nadolol")
    require(abs(dip["max_mst_morgan_tanimoto"] - 0.238) <= TANIMOTO_TOL, "dipivefrin Tanimoto != 0.238")
    require(piv["nearest_mst_ref_id"] == "timolol", f"kt939_bis_pivalate nearest {piv['nearest_mst_ref_id']!r} != timolol")
    require(abs(piv["max_mst_morgan_tanimoto"] - 0.153) <= TANIMOTO_TOL, "kt939_bis_pivalate Tanimoto != 0.153")
    s_by_id = {r["compound"]: r for r in steric}
    kt = s_by_id["kt939"]
    ktd = s_by_id["kt939_diacetate"]
    require(kt["heavy_atoms"] == 21, f"kt939 heavy atoms {kt['heavy_atoms']} != 21")
    require(ktd["heavy_atoms"] == 27, f"kt939_diacetate heavy atoms {ktd['heavy_atoms']} != 27")
    require(abs(kt["rdkit_3d_max_span_A"] - 12.50) <= SPAN_TOL, "kt939 span != 12.50 A")
    require(abs(ktd["rdkit_3d_max_span_A"] - 14.74) <= SPAN_TOL, "kt939_diacetate span != 14.74 A")
    return {
        "dipivefrin_nearest_ref": dip["nearest_mst_ref"],
        "dipivefrin_max_tanimoto": dip["max_mst_morgan_tanimoto"],
        "kt939_bis_pivalate_nearest_ref": piv["nearest_mst_ref"],
        "kt939_bis_pivalate_max_tanimoto": piv["max_mst_morgan_tanimoto"],
        "kt939_heavy_atoms": kt["heavy_atoms"],
        "kt939_diacetate_heavy_atoms": ktd["heavy_atoms"],
        "kt939_span_A": round(kt["rdkit_3d_max_span_A"], 4),
        "kt939_diacetate_span_A": round(ktd["rdkit_3d_max_span_A"], 4),
    }


def build_deltas(
    mst: list[dict[str, Any]], steric: list[dict[str, Any]]
) -> list[dict[str, Any]]:
    archived_mst = {
        r["id"]: r for r in read_csv(LIBRARY)
    } | {
        r["id"]: {
            "max_mst_morgan_tanimoto": r["max_mst_morgan_tanimoto"],
            "nearest_mst_ref": r["nearest_mst_ref_morgan"],
        }
        for r in read_csv(FOLLOWUP)
    }
    archived_steric = {r["compound"]: r for r in read_csv(STERIC_ARCHIVE)}
    deltas: list[dict[str, Any]] = []
    for rec in mst:
        old = archived_mst[rec["id"]]
        old_sim = float(old["max_mst_morgan_tanimoto"])
        deltas.append(
            {
                "panel": "mst_all11",
                "id": rec["id"],
                "metric": "max_mst_morgan_tanimoto",
                "archived_value": f"{old_sim:.6f}",
                "recomputed_value": f"{rec['max_mst_morgan_tanimoto']:.6f}",
                "delta": f"{rec['max_mst_morgan_tanimoto'] - old_sim:+.6f}",
                "changed": str(abs(rec["max_mst_morgan_tanimoto"] - old_sim) > 0.001),
            }
        )
        deltas.append(
            {
                "panel": "mst_all11",
                "id": rec["id"],
                "metric": "nearest_mst_ref",
                "archived_value": old["nearest_mst_ref"],
                "recomputed_value": rec["nearest_mst_ref"],
                "delta": "",
                "changed": str(old["nearest_mst_ref"] != rec["nearest_mst_ref"]),
            }
        )
    for rec in steric:
        old = archived_steric[rec["compound"]]
        for metric in ("heavy_atoms", "rdkit_3d_max_span_A", "rdkit_3d_rg_A", "span_delta_vs_thiamidol_A"):
            old_val = float(old[metric])
            new_val = float(rec[metric])
            deltas.append(
                {
                    "panel": "structural_panel_oxetane",
                    "id": rec["compound"],
                    "metric": metric,
                    "archived_value": f"{old_val:.6f}",
                    "recomputed_value": f"{new_val:.6f}",
                    "delta": f"{new_val - old_val:+.6f}",
                    "changed": str(
                        abs(new_val - old_val) > 0.01 if metric in {"rdkit_3d_max_span_A", "rdkit_3d_rg_A", "span_delta_vs_thiamidol_A"} else new_val != old_val
                    ),
                }
            )
    return deltas


def write_csv(path: Path, fieldnames: list[str], rows: list[dict[str, Any]]) -> None:
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def render_summary(
    expected: dict[str, Any],
    mst: list[dict[str, Any]],
    steric: list[dict[str, Any]],
    deltas: list[dict[str, Any]],
) -> str:
    changed = [d for d in deltas if d["changed"] == "True"]
    changed_mst = [d for d in changed if d["panel"] == "mst_all11" and d["metric"] == "nearest_mst_ref"]
    lines = [
        "# Chemistry comparator reconciliation (2026-12-08)",
        "",
        "> Deterministic in-silico recomputation only. No wet-lab or clinical validity is claimed;",
        "> `affinity_predicted: false` and no measured rates are produced.",
        "",
        "Additive corrected comparator set for the two medium findings in",
        "[`docs/WAVE1_4_ADVERSARIAL_AUDIT.md`](../../docs/WAVE1_4_ADVERSARIAL_AUDIT.md) §1.2 and §1.6.",
        "The archived `ocular-prodrug-library-2026-12-06` and `structural-modeling-2026-12-06`",
        "artifacts are preserved byte-identically; this run stores corrected values and per-row deltas.",
        "",
        "## Method",
        "",
        f"- All `{EXPECTED_REF_COUNT}` MST references loaded from `identities.csv`, cross-checked against `binding_benchmark_inputs.json` (fail closed unless exactly `{EXPECTED_REF_COUNT}`).",
        f"- Morgan Tanimoto radius `{RADIUS}`, `{BITS}` bits, chirality false; `{EXPECTED_LIBRARY_COUNT}` library + `{EXPECTED_FOLLOWUP_COUNT}` follow-up structures.",
        f"- Heavy-atom ETKDGv3 + MMFF94s descriptors, seed `{SEED}`, 400 MMFF iterations; canonical oxetane KT-939 `{CANONICAL_KT939}`.",
        "",
        "## Corrected headline values",
        "",
        "| Check | Corrected value | Archived value |",
        "| --- | --- | --- |",
        f"| `dipivefrin_ref` nearest MST reference | `{expected['dipivefrin_max_tanimoto']:.4f}` `{expected['dipivefrin_nearest_ref']}` | `0.203` `propranolol` |",
        f"| `kt939_bis_pivalate` nearest MST reference | `{expected['kt939_bis_pivalate_max_tanimoto']:.4f}` `{expected['kt939_bis_pivalate_nearest_ref']}` | `0.141` `penicillin G` |",
        f"| `kt939` heavy atoms / max span | `{expected['kt939_heavy_atoms']}` / `{expected['kt939_span_A']:.2f} Å` | `20` / `12.32 Å` |",
        f"| `kt939_diacetate` heavy atoms / max span | `{expected['kt939_diacetate_heavy_atoms']}` / `{expected['kt939_diacetate_span_A']:.2f} Å` | `26` / `15.68 Å` |",
        "",
        f"## Rows shifted versus the archive ({len(changed)} metric changes, "
        f"{len(changed_mst)} nearest-reference shifts)",
        "",
        "| Panel | ID | Metric | Archived | Recomputed | Delta |",
        "| --- | --- | --- | --- | --- | --- |",
    ]
    for row in changed:
        lines.append(
            f"| `{row['panel']}` | `{row['id']}` | `{row['metric']}` | `{row['archived_value']}` | "
            f"`{row['recomputed_value']}` | `{row['delta']}` |"
        )
    lines.extend(
        [
            "",
            "## Files",
            "",
            "- `mst_all11_tanimoto.csv`: all 51 structures × 11 reference similarities, max and nearest reference.",
            "- `structural_panel_oxetane.csv`: corrected 7-compound heavy-atom descriptor panel.",
            "- `comparison_deltas.csv`: machine-readable archived-vs-recomputed deltas (all rows, `changed` flag).",
            "- `summary.json`: counts, expected-value assertions, and scope flags.",
            "- `receipt.json`: script SHA-256, input pins, versions, seed, and output hashes.",
            "",
            "## Scope caveats",
            "",
            "- Morgan similarity is a 2D structural proxy only; it is not an affinity predictor.",
            "- 3D descriptors use one deterministic ETKDGv3 embedding per compound; they are not an ensemble or a docking score.",
            "- Archived reports keep their original values; cite this run for the corrected comparator numbers.",
        ]
    )
    return "\n".join(lines) + "\n"


def run(out: Path) -> dict[str, Any]:
    if out.exists() and any(out.iterdir()):
        raise FileExistsError(f"output directory exists and is not empty: {out}")

    assumptions = json.loads(ASSUMPTIONS.read_text(encoding="utf-8"))
    require(assumptions["seed"] == SEED, "assumptions seed drift")
    require(assumptions["morgan"]["radius"] == RADIUS, "assumptions Morgan radius drift")
    require(assumptions["morgan"]["bits"] == BITS, "assumptions Morgan bits drift")
    pins = verify_pins(assumptions["input_pins"])

    refs = load_references(IDENTITIES, BENCH_INPUTS)
    library_rows = load_panel_structures(LIBRARY, EXPECTED_LIBRARY_COUNT, "library")
    followup_rows = load_panel_structures(FOLLOWUP, EXPECTED_FOLLOWUP_COUNT, "follow-up")
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=RADIUS, fpSize=BITS)
    mst = compute_mst_rows(library_rows, "library", refs, gen) + compute_mst_rows(
        followup_rows, "followup", refs, gen
    )
    steric = compute_steric_rows(KT939_STRUCTURES)
    expected = assert_expected(mst, steric)
    deltas = build_deltas(mst, steric)

    out.mkdir(parents=True, exist_ok=True)
    ref_fields = [f"sim_{ref_id}" for ref_id, _, _ in refs]
    write_csv(
        out / "mst_all11_tanimoto.csv",
        [
            "panel",
            "id",
            "canonical_smiles",
            "max_mst_morgan_tanimoto",
            "nearest_mst_ref",
            "nearest_mst_ref_id",
            *ref_fields,
        ],
        [
            {
                **{k: v for k, v in rec.items() if k != "ref_similarities"},
                **{f"sim_{k}": f"{v:.6f}" for k, v in rec["ref_similarities"].items()},
            }
            for rec in mst
        ],
    )
    write_csv(
        out / "structural_panel_oxetane.csv",
        [
            "compound",
            "class",
            "canonical_smiles",
            "heavy_atoms",
            "free_phenolic_OH_count",
            "rdkit_3d_max_span_A",
            "rdkit_3d_rg_A",
            "resorcinol_OH_unmasked_for_metal_chelation",
            "span_delta_vs_thiamidol_A",
        ],
        [
            {
                **rec,
                "rdkit_3d_max_span_A": f"{rec['rdkit_3d_max_span_A']:.4f}",
                "rdkit_3d_rg_A": f"{rec['rdkit_3d_rg_A']:.4f}",
                "span_delta_vs_thiamidol_A": f"{rec['span_delta_vs_thiamidol_A']:.4f}",
            }
            for rec in steric
        ],
    )
    write_csv(
        out / "comparison_deltas.csv",
        ["panel", "id", "metric", "archived_value", "recomputed_value", "delta", "changed"],
        deltas,
    )

    changed = [d for d in deltas if d["changed"] == "True"]
    summary = {
        "schema": "reversible-iris-color-change/chemistry-comparator-reconciliation/1",
        "generated_date": "2026-12-08",
        "status": "deterministic_recomputation_software_only",
        "audit_findings": [
            "docs/WAVE1_4_ADVERSARIAL_AUDIT.md#12-smiles--chemical-structure-consistency",
            "docs/WAVE1_4_ADVERSARIAL_AUDIT.md#16-prodrug-library-structural-modeling--explorer",
        ],
        "method": {
            "morgan_radius": RADIUS,
            "morgan_bits": BITS,
            "morgan_chirality": False,
            "conformer": "ETKDGv3+MMFF94s_heavy_atom_only",
            "mmff_max_iters": 400,
            "seed": SEED,
            "canonical_kt939_smiles": CANONICAL_KT939,
        },
        "reference_count": len(refs),
        "library_structure_count": len(library_rows),
        "followup_structure_count": len(followup_rows),
        "panel_structure_count": len(steric),
        "changed_metric_count": len(changed),
        "changed_rows": [
            {k: d[k] for k in ("panel", "id", "metric", "archived_value", "recomputed_value", "delta")}
            for d in changed
        ],
        "expected": expected,
        "max_abs_tanimoto_delta": round(
            max(abs(float(d["delta"])) for d in deltas if d["metric"] == "max_mst_morgan_tanimoto"), 6
        ),
        "max_abs_span_delta_A": round(
            max(abs(float(d["delta"])) for d in deltas if d["metric"] == "rdkit_3d_max_span_A"), 6
        ),
        "rdkit_version": rdkit.__version__,
        "numpy_version": np.__version__,
        "python_version": platform.python_version(),
        "affinity_predicted": False,
        "wet_lab_validation": False,
        "scientific_validity_established": False,
        "caveat": "2D similarity and single-conformer 3D descriptors only; not affinity, kinetics, safety, or clinical evidence.",
    }
    (out / "summary.json").write_text(
        json.dumps(summary, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    (out / "SUMMARY.md").write_text(render_summary(expected, mst, steric, deltas), encoding="utf-8")

    receipt = {
        "schema": "reversible-iris-color-change/chemistry-comparator-reconciliation-receipt/1",
        "activity": "wave7-corrected-chemistry-comparators",
        "script": "analysis/reconcile_chemistry_comparators.py",
        "script_sha256": digest(SCRIPT_PATH),
        "assumptions_file": "analysis/chemistry_comparator_reconciliation_assumptions.json",
        "assumptions_sha256": pins["assumptions_sha256"],
        "binding_reference_identities_sha256": pins["binding_reference_identities_sha256"],
        "binding_benchmark_inputs_sha256": pins["binding_benchmark_inputs_sha256"],
        "prodrug_library_csv_sha256": pins["prodrug_library_csv_sha256"],
        "chemistry_followup_descriptors_sha256": pins["chemistry_followup_descriptors_sha256"],
        "structural_modeling_steric_comparison_sha256": pins[
            "structural_modeling_steric_comparison_sha256"
        ],
        "pinned_kt939_structures_sha256": pins["pinned_kt939_structures_sha256"],
        "python": platform.python_version(),
        "rdkit_version": rdkit.__version__,
        "numpy_version": np.__version__,
        "seed": SEED,
        "affinity_predicted": False,
        "outputs": {},
    }
    for fname in (
        "SUMMARY.md",
        "mst_all11_tanimoto.csv",
        "structural_panel_oxetane.csv",
        "comparison_deltas.csv",
        "summary.json",
    ):
        fpath = out / fname
        receipt["outputs"][fname] = {"bytes": fpath.stat().st_size, "sha256": digest(fpath)}
    (out / "receipt.json").write_text(
        json.dumps(receipt, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    return summary


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Recompute corrected chemistry comparators.")
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args(argv)
    try:
        summary = run(args.out)
    except (FileExistsError, KeyError, ValueError, OSError, json.JSONDecodeError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2
    print(
        f"Wrote corrected comparators to {args.out}: "
        f"{summary['reference_count']} refs, {summary['library_structure_count']} library + "
        f"{summary['followup_structure_count']} follow-up structures, "
        f"{summary['changed_metric_count']} changed metrics."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
