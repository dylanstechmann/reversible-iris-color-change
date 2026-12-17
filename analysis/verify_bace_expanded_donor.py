#!/usr/bin/env python3
"""Independent offline verifier for the Wave 15 expanded-donor dossier.

This module never imports the generator. It reparses both target mmCIFs and all
eight expanded raw donor mmCIFs, independently rederives full-construct maps,
per-chain/per-altloc heavy-atom coverage, quality and flanks, verifies pinned
Wave 13/14 semantics and requires an external receipt SHA-256 on the CLI.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import re
import shlex
import subprocess
import sys
from functools import lru_cache
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_DOSSIER = REPO_ROOT / "analysis" / "bace-expanded-donor-run-2026-12-16"
WAVE11 = REPO_ROOT / "analysis" / "bace-pair-readiness-run-2026-12-15"
WAVE12 = REPO_ROOT / "analysis" / "bace-verubecestat-redocking-run-2026-12-15"
WAVE13 = REPO_ROOT / "analysis" / "bace-receptor-state-policy-run-2026-12-16"
WAVE14 = REPO_ROOT / "analysis" / "bace-template-feasibility-run-2026-12-16"
RAW_ROOT = REPO_ROOT / "analysis" / "bace-expanded-donor-raw-2026-12-16"
BASE_COMMIT = "ad691a189db3b41de5e232889cb6ba9983837065"
BRANCH = "wave15-expanded-donor-modeling-2026-12-16"  # SECRETS-GUARD-IGNORE: public wave branch label
STATUS = "EXPANDED_DONOR_MODELING_BLOCKED"
WAVE13_MANIFEST_SHA256 = "ebee50c05ae8a4a3cc28970372daf2d0d46e07bf8754aa19270b857937c0a43c"
WAVE13_RECEIPT_SHA256 = "c6c8476d725a6a58759f976311bcb72aec8d847411cc7889e7eb656ad9cad2fe"
WAVE14_MANIFEST_SHA256 = "f3ca7a31ea7c648ce2bfa38e2dfadde0337bb445c9d0d598453a171f27b05873"
WAVE14_RECEIPT_SHA256 = "1dd55035fcc2039378de45c08c77f0bd65d803433b95e664e9b5a8240b2dc6c5"
SEEDS = [20261215, 20261216, 20261217, 20261218]
HIGH_B = 80.0
HEX64 = re.compile(r"^[0-9a-f]{64}$")
PDBS = ["7MYI", "7MYR", "1FKN", "3ZKM", "3ZKN", "4BFB", "7N4N", "5HU1"]
BACE1 = ["7MYI", "7MYR", "1FKN", "5HU1"]
BACE2 = ["3ZKM", "3ZKN", "4BFB", "7N4N"]
TARGET_OF = {pdb: "BACE1" for pdb in BACE1} | {pdb: "BACE2" for pdb in BACE2}
UNIPROT = {"BACE1": "P56817", "BACE2": "Q9Y5Z0"}
TARGET_RAW_SHA256 = {"7D2V": "2ae0b06b2f2f787eb5e6e1c1daea7b858e239c47c68c5179e345d6b17ae9735c", "7D5B": "0e65b557e095a3b19adcee48d97f87897c329ea953090bcba555d30331098f6f"}
RAW_SHA256 = {
    "7MYI": "895988d9d0698a6465384011a40bdc3ded142f6a70b0b2a5a9239a60ad1530a3", "7MYR": "fbdf36109522637eff885a21e65d9128e96bf88b7284bdf5ad3c99c9e83d7c65",
    "1FKN": "1b80aa683a0bf2186996d2a8f571196edba5305015e7e57faed966b98da1f626", "3ZKM": "378f41516db31b995d8b9d89563e66bac2fa31978fea93215b5b0a10ee97cccf",
    "3ZKN": "10d1825da22428d61e4c42f7e167afdc62c80a7fd7722ff68d638636db57e24c", "4BFB": "435c6199c5e5a1c2fa402bc4a94d7cb14f317ef6686356793bcda543189bea54",
    "7N4N": "3e2a93e4bb5c621a720aa403630547a46b5c2d27b96b2cd2bf55d42e18ea1be0", "5HU1": "fc6d2c93f1ef3805ec4f079895f9e7cecce7efeab264614ab0d02033e1fdb066",
}
RETRIEVED_AT = {"7MYI": "2026-12-16T21:41:11Z", "7MYR": "2026-12-16T21:41:11Z", "1FKN": "2026-12-16T21:41:12Z", "3ZKM": "2026-12-16T21:41:13Z", "3ZKN": "2026-12-16T21:41:14Z", "4BFB": "2026-12-16T21:41:14Z", "7N4N": "2026-12-16T21:41:15Z", "5HU1": "2026-12-16T21:41:15Z"}
RAW_BYTES = {"7MYI": 1389352, "7MYR": 794050, "1FKN": 726747, "3ZKM": 1418009, "3ZKN": 1417006, "4BFB": 842429, "7N4N": 1577037, "5HU1": 778819}
HEAVY = {
    "ALA": {"N", "CA", "C", "O", "CB"}, "ARG": {"N", "CA", "C", "O", "CB", "CG", "CD", "NE", "CZ", "NH1", "NH2"}, "ASN": {"N", "CA", "C", "O", "CB", "CG", "OD1", "ND2"}, "ASP": {"N", "CA", "C", "O", "CB", "CG", "OD1", "OD2"}, "CYS": {"N", "CA", "C", "O", "CB", "SG"},
    "GLN": {"N", "CA", "C", "O", "CB", "CG", "CD", "OE1", "NE2"}, "GLU": {"N", "CA", "C", "O", "CB", "CG", "CD", "OE1", "OE2"}, "GLY": {"N", "CA", "C", "O"}, "HIS": {"N", "CA", "C", "O", "CB", "CG", "ND1", "CD2", "CE1", "NE2"},
    "ILE": {"N", "CA", "C", "O", "CB", "CG1", "CG2", "CD1"}, "LEU": {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2"}, "LYS": {"N", "CA", "C", "O", "CB", "CG", "CD", "CE", "NZ"}, "MET": {"N", "CA", "C", "O", "CB", "CG", "SD", "CE"},
    "PHE": {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ"}, "PRO": {"N", "CA", "C", "O", "CB", "CG", "CD"}, "SER": {"N", "CA", "C", "O", "CB", "OG"}, "THR": {"N", "CA", "C", "O", "CB", "OG1", "CG2"},
    "TRP": {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "NE1", "CE2", "CE3", "CZ2", "CZ3", "CH2"}, "TYR": {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ", "OH"}, "VAL": {"N", "CA", "C", "O", "CB", "CG1", "CG2"},
}
REGIONS = {
    "7D2V_A157-168": {"target_pdb_id": "7D2V", "target": "BACE1", "start": 157, "end": 168, "donors": BACE1},
    "7D5B_A176-182": {"target_pdb_id": "7D5B", "target": "BACE2", "start": 176, "end": 182, "donors": BACE2},
    "7D5B_A286-287": {"target_pdb_id": "7D5B", "target": "BACE2", "start": 286, "end": 287, "donors": BACE2},
    "7D5B_A323-329": {"target_pdb_id": "7D5B", "target": "BACE2", "start": 323, "end": 329, "donors": BACE2},
}
TAG = [{"seq_num": "1", "db_seq_num": "", "mon_id": "MET", "db_mon_id": "", "details": "expression tag"}]
SPECS = {
    "7MYI": {"chains": ["A", "B"], "polymer": {"A": "1", "B": "1"}, "sequence_length": 442, "title": "BACE-1 in complex with compound #6", "resolution": 1.25, "mutations": TAG * 2, "mutation_summary": "WT human BACE1; two struct_ref_seq_dif records identify only the N-terminal MET expression tag, not an engineered amino-acid substitution", "ligands": [{"ccd_id": "ZQS", "chains": ["A", "B"], "context": "compound #6 inhibitor"}], "helper": {"class": "none", "chains": []}},
    "7MYR": {"chains": ["A", "B"], "polymer": {"A": "1", "B": "1"}, "sequence_length": 442, "title": "BACE-1 in complex with compound #18", "resolution": 1.72, "mutations": TAG * 2, "mutation_summary": "WT human BACE1; two struct_ref_seq_dif records identify only the N-terminal MET expression tag, not an engineered amino-acid substitution", "ligands": [{"ccd_id": "ZRD", "chains": ["A", "B"], "context": "compound #18 inhibitor"}], "helper": {"class": "none", "chains": []}},
    "1FKN": {"chains": ["A", "B"], "polymer": {"A": "1", "B": "1", "C": "2", "D": "2"}, "sequence_length": 391, "title": "Structure of Beta-Secretase Complexed with Inhibitor", "resolution": 1.90, "mutations": [], "mutation_summary": "WT human BACE1; no struct_ref_seq_dif mutation or expression-tag record", "ligands": [{"ccd_id": "1OL", "chains": ["C", "D"], "context": "deposited peptide inhibitor chains"}], "helper": {"class": "none", "chains": []}},
    "3ZKM": {"chains": ["A", "B"], "polymer": {"A": "1", "B": "1", "C": "2", "D": "3", "H": "2", "L": "3"}, "sequence_length": 386, "title": "BACE2 FAB COMPLEX", "resolution": 1.85, "mutations": [], "mutation_summary": "WT human BACE2; no struct_ref_seq_dif mutation record", "ligands": [], "helper": {"class": "Fab", "chains": ["C", "D", "H", "L"]}},
    "3ZKN": {"chains": ["A", "B"], "polymer": {"A": "1", "B": "1", "C": "2", "D": "3", "H": "2", "L": "3"}, "sequence_length": 386, "title": "BACE2 FAB INHIBITOR COMPLEX", "resolution": 2.00, "mutations": [], "mutation_summary": "WT human BACE2; no struct_ref_seq_dif mutation record", "ligands": [{"ccd_id": "WZV", "chains": ["A", "B"], "context": "deposited inhibitor"}], "helper": {"class": "Fab", "chains": ["C", "D", "H", "L"]}},
    "4BFB": {"chains": ["A", "B"], "polymer": {"A": "1", "B": "1", "D": "2", "E": "2"}, "sequence_length": 386, "title": "BACE2 XAPERONE COMPLEX", "resolution": 2.21, "mutations": [], "mutation_summary": "WT human BACE2; no struct_ref_seq_dif mutation record", "ligands": [{"ccd_id": "B3P", "chains": ["B"], "context": "chain-B ligand; chain A has no B3P copy"}], "helper": {"class": "Xaperone; same helper class as 7D5B", "chains": ["D", "E"]}},
    "7N4N": {"chains": ["A"], "polymer": {"A": "1", "D": "2"}, "sequence_length": 386, "title": "BACE-2 in complex with ligand 36", "resolution": 1.41, "mutations": [], "mutation_summary": "WT human BACE2; no struct_ref_seq_dif mutation record", "ligands": [{"ccd_id": "0BK", "chains": ["A"], "context": "ligand 36"}], "helper": {"class": "Xaperone", "chains": ["D"]}},
    "5HU1": {"chains": ["A", "B"], "polymer": {"A": "1", "B": "1"}, "sequence_length": 412, "title": "BACE1 in complex with (R)-N-(3-(3-amino-2,5-dimethyl-1,1-dioxido-5,6-dihydro-2H-1,2,4-thiadiazin-5-yl)-4-fluorophenyl)-5-fluoropicolinamide", "resolution": 1.50, "mutations": [], "mutation_summary": "WT human BACE1; no struct_ref_seq_dif mutation record", "ligands": [{"ccd_id": "66F", "chains": ["A", "B"], "context": "verubecestat / MK-8931"}], "helper": {"class": "none", "chains": []}},
}
SOURCE_SCRIPTS = {"analysis/run_bace_expanded_donor.py", "analysis/verify_bace_expanded_donor.py", "analysis/test_bace_expanded_donor.py"}
GENERATED_FILES = {"BACE_EXPANDED_DONOR.md", "blockers.json", "expanded_donor_coverage.json", "historical-preservation.json", "model_uncertainty_policy.json", "provenance/commands.json", "provenance/environment.json", "provenance/scientific-driver-execution.log", "raw_outputs/no_models_or_docking.json", "run_manifest.json", "source_provenance.json", "target_template_mappings.json"}
SCHEMAS = {
    "target_template_mappings.json": ("reversible-iris-color-change/bace-expanded-target-template-mappings/1", {"schema", "mapping_policy", "targets", "structures", "mappings"}),
    "expanded_donor_coverage.json": ("reversible-iris-color-change/bace-expanded-donor-coverage/1", {"schema", "status", "completeness_policy", "B_factor_policy", "flank_policy", "regions"}),
    "model_uncertainty_policy.json": ("reversible-iris-color-change/bace-expanded-model-uncertainty-policy/1", {"schema", "status", "executed", "atom_origin_vocabulary", "atom_level_origin_ledger_required", "observed_atoms_fixed_unless_separately_labeled", "missing_native_distances", "template_coordinates_target_native_by_default", "modeled_contacts_native_contact_recovery", "conditional_future_model_contract", "serious_loop_and_sidechain_modeling_required", "independent_geometry_validation_required", "independent_MolProbity_or_PHENIX_class_validator_required", "package_installation_alone_activates_modeling", "activation_requirements", "generated_models", "generated_model_count", "eligible_state_count", "candidate_promotion_allowed", "wave14_policy_sha256", "atom_complete_donor_coordinates_are_validated_native_like_templates", "donor_atoms_copied_to_target_models", "native_contact_recovery_inferred"}),
    "historical-preservation.json": ("reversible-iris-color-change/bace-expanded-historical-preservation/1", {"schema", "wave11", "wave12", "wave13", "wave14", "wave13_manifest_sha256", "wave13_receipt_sha256", "wave14_manifest_sha256", "wave14_receipt_sha256", "pinned_semantic_verification", "historical_artifacts_modified", "wave13_independent_blocker_count", "wave13_blockers", "all_19_blockers_independently_unresolved", "wave14_sidechain_modeling_and_activation_policy_unchanged"}),
    "blockers.json": ("reversible-iris-color-change/bace-expanded-donor-blockers/1", {"schema", "status", "acceptance_passed", "wave13_independent_structural_blocker_count", "all_19_blockers_independently_unresolved", "wave13_blockers", "expanded_donor_findings", "limitations", "all_sidechain_modeling_requirements_retained", "altloc_water_and_state_blockers_retained", "validated_modeler_and_independent_validator_activation_gate_satisfied", "generated_model_count", "eligible_state_count", "candidate_promotion_allowed", "donor_atoms_copied_to_target_count", "native_contact_recovery_claimed"}),
    "run_manifest.json": ("reversible-iris-color-change/bace-expanded-donor-run-manifest/1", {"schema", "wave", "date", "base_commit", "branch", "status", "generated_model_count", "generated_models", "eligible_state_count", "conditional_future_model_cap", "conditional_future_model_counts", "executable_planned_docking_run_count", "planned_docking_runs", "actual_docking_run_count", "completed_docking_run_count", "failed_docking_run_count", "docking_executed", "docking_engine_invoked", "scores", "rmsd_values", "candidate_promotion_allowed", "donor_atoms_copied_to_target_count", "native_contact_recovery_claimed", "acceptance", "historical_wave13", "historical_wave14", "validated_modeler_and_independent_validator_activation_gate_satisfied", "next_scope_permitted"}),
    "raw_outputs/no_models_or_docking.json": ("reversible-iris-color-change/bace-expanded-no-models-or-docking/1", {"schema", "status", "generated_model_count", "eligible_state_count", "executable_planned_docking_run_count", "actual_docking_run_count", "docking_executed", "models", "scores", "rmsd_values", "candidate_promotion_allowed", "donor_atoms_copied_to_target_count", "native_contact_recovery_claimed", "reason"}),
    "source_provenance.json": ("reversible-iris-color-change/bace-expanded-source-provenance/1", {"schema", "raw_directory", "raw_file_count", "raw_tree", "structures", "source_revision_policy", "raw_acquisition", "wave13_manifest_sha256", "wave13_receipt_sha256", "wave14_manifest_sha256", "wave14_receipt_sha256", "historical_artifacts_modified", "raw_structure_modifications_after_retrieval", "generation_network_access", "software_installed", "coordinate_modeling_invoked", "donor_coordinate_transfer_invoked", "receptor_repair_or_conversion_invoked", "docking_engine_invoked"}),
    "provenance/environment.json": ("reversible-iris-color-change/bace-expanded-environment/1", {"schema", "runtime_contract", "third_party_packages_required", "raw_acquisition_network_access", "generation_network_access", "software_installed", "coordinate_modeling_invoked", "donor_coordinate_transfer_invoked", "receptor_repair_or_conversion_invoked", "docking_engine_invoked", "other_repositories_modified"}),
    "provenance/commands.json": ("reversible-iris-color-change/bace-expanded-commands/1", {"schema", "raw_acquisition", "scientific_driver", "receipt_regeneration", "standalone_verifier", "focused_tests", "historical_wave14_verifier", "historical_wave13_verifier", "unified_receipt_verifier", "external_pin", "mutation_test_pin_policy"}),
    "receipt.json": ("reversible-iris-color-change/bace-expanded-donor-receipt/1", {"schema", "wave", "date", "base_commit", "branch", "status", "generated_model_count", "eligible_state_count", "executable_planned_docking_run_count", "actual_docking_run_count", "docking_executed", "candidate_promotion_allowed", "acceptance_passed", "conditional_future_model_cap", "donor_atoms_copied_to_target_count", "native_contact_recovery_claimed", "historical_wave13", "historical_wave14", "structure_identity_pins", "raw_tree", "historical_preservation", "claim_flags", "unified_wave_accounting", "wave13_independent_structural_blocker_count", "analysis_sources", "expected_file_inventory", "outputs"}),
}


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def pairs_no_duplicates(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"duplicate JSON key: {key}")
        result[key] = value
    return result


def no_constant(token):
    raise ValueError(f"non-finite JSON constant: {token}")


def load_strict(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=pairs_no_duplicates, parse_constant=no_constant)


def load_schema(dossier: Path, relative: str) -> Any:
    value = load_strict(dossier / relative)
    schema, keys = SCHEMAS[relative]
    require(isinstance(value, dict) and value.get("schema") == schema and set(value) == keys, f"top-level keys/schema drift: {relative}")
    return value


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sha_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def meta(path: Path) -> dict[str, Any]:
    return {"bytes": path.stat().st_size, "sha256": sha(path)}


def valid_hash(value: Any) -> bool:
    return isinstance(value, str) and HEX64.fullmatch(value) is not None


def cif_rows(text: str, category: str) -> list[dict[str, str]]:
    lines = text.splitlines()
    prefix = "_" + category + "."
    for index, line in enumerate(lines):
        if line.strip() != "loop_":
            continue
        cursor = index + 1
        columns = []
        while cursor < len(lines) and lines[cursor].startswith(prefix):
            columns.append(lines[cursor].strip())
            cursor += 1
        if not columns:
            continue
        rows = []
        while cursor < len(lines) and lines[cursor].strip() and not lines[cursor].startswith(("_", "#", "loop_")):
            values = shlex.split(lines[cursor], posix=True)
            require(len(values) == len(columns), f"malformed mmCIF {category}")
            rows.append({column.split(".", 1)[1]: value for column, value in zip(columns, values)})
            cursor += 1
        return rows
    return []


def cif_scalar_rows(text: str, category: str) -> list[dict[str, str]]:
    values = {}
    for line in text.splitlines():
        if line.startswith("_" + category + "."):
            fields = shlex.split(line, posix=True)
            require(len(fields) == 2, f"malformed scalar mmCIF {category}")
            values[fields[0].split(".", 1)[1]] = fields[1]
    return [values] if values else []


def cif_scalar(text: str, key: str) -> str:
    lines = text.splitlines()
    for index, line in enumerate(lines):
        if not line.startswith(key):
            continue
        fields = shlex.split(line, posix=True)
        require(1 <= len(fields) <= 2, f"malformed mmCIF scalar {key}")
        if len(fields) == 2:
            return fields[1]
        require(index + 1 < len(lines) and lines[index + 1].startswith(";"), f"missing mmCIF scalar {key}")
        values = []
        for value in lines[index + 1:]:
            if value == ";":
                return "\n".join(values)
            values.append(value[1:] if value.startswith(";") else value)
    raise ValueError(f"missing mmCIF scalar: {key}")


def blank(value: str | None) -> str:
    return "" if value in {None, "", ".", "?"} else value


def parse_atom(row: dict[str, str]) -> dict[str, Any]:
    return {"chain": row["auth_asym_id"], "label_chain": row["label_asym_id"], "resname": row["auth_comp_id"], "resseq": row["auth_seq_id"], "label_seq": blank(row.get("label_seq_id")), "atom": row["auth_atom_id"], "element": row["type_symbol"].upper(), "altloc": blank(row.get("label_alt_id")), "occupancy": float(row["occupancy"]), "b_factor": float(row["B_iso_or_equiv"]), "xyz": [float(row["Cartn_x"]), float(row["Cartn_y"]), float(row["Cartn_z"])], "entity_id": row.get("label_entity_id", ""), "group": row.get("group_PDB", "")}


def dist(a: list[float], b: list[float]) -> float:
    return math.sqrt(sum((x - y) ** 2 for x, y in zip(a, b)))


def tree_record(root: Path) -> dict[str, Any]:
    files = sorted(path for path in root.rglob("*") if path.is_file())
    return {"file_count": len(files), "tree_sha256": sha_bytes("".join(f"{path.relative_to(root).as_posix()}\0{sha(path)}\n" for path in files).encode())}


def raw_root_record() -> dict[str, Any]:
    root_files = sorted(path.name for path in RAW_ROOT.iterdir() if path.is_file())
    require(root_files == sorted(f"{pdb}.cif" for pdb in PDBS), "raw root exact eight CIF file set drift")
    tree = tree_record(RAW_ROOT)
    require(tree["file_count"] == 8, "raw root tree file count drift")
    return tree


def diffs(text: str) -> list[dict[str, str]]:
    return [{"seq_num": row.get("seq_num", ""), "db_seq_num": blank(row.get("db_seq_num")), "mon_id": row.get("mon_id", ""), "db_mon_id": blank(row.get("db_mon_id")), "details": row.get("details", "")} for row in cif_rows(text, "struct_ref_seq_dif")]


def revision_rows(text: str) -> list[dict[str, str]]:
    return [{"ordinal": row.get("ordinal", ""), "data_content_type": row.get("data_content_type", ""), "major_revision": row.get("major_revision", ""), "minor_revision": row.get("minor_revision", ""), "revision_date": row.get("revision_date", "")} for row in cif_rows(text, "pdbx_audit_revision_history")]


@lru_cache(maxsize=None)
def read_target(pdb: str) -> dict[str, Any]:
    path = WAVE11 / "raw" / "structures" / f"{pdb}.cif"
    require(sha(path) == TARGET_RAW_SHA256[pdb], f"{pdb}: target raw hash drift")
    text = path.read_text(encoding="utf-8")
    sequence = [row["mon_id"] for row in cif_rows(text, "entity_poly_seq") if row.get("entity_id") == "1" and row.get("hetero", "n").lower() == "n"]
    require(len(sequence) == (416 if pdb == "7D2V" else 386) and all(name in HEAVY for name in sequence), f"{pdb}: target sequence drift")
    refs = [row for row in (cif_rows(text, "struct_ref_seq") or cif_scalar_rows(text, "struct_ref_seq")) if row.get("pdbx_strand_id") == "A"]
    require(len(refs) == 1 and refs[0].get("pdbx_db_accession") == UNIPROT["BACE1" if pdb == "7D2V" else "BACE2"], f"{pdb}: target UniProt drift")
    return {"pdb_id": pdb, "sequence": sequence, "sequence_sha256": sha_bytes(",".join(sequence).encode())}


@lru_cache(maxsize=None)
def read_raw(pdb: str) -> dict[str, Any]:
    spec = SPECS[pdb]
    path = RAW_ROOT / f"{pdb}.cif"
    require(path.stat().st_size == RAW_BYTES[pdb] and sha(path) == RAW_SHA256[pdb], f"{pdb}: raw donor byte/hash drift")
    text = path.read_text(encoding="utf-8")
    require(cif_scalar(text, "_entry.id") == pdb and cif_scalar(text, "_struct.entry_id") == pdb and cif_scalar(text, "_struct.title") == spec["title"], f"{pdb}: accession/title drift")
    require(float(cif_scalar(text, "_refine.ls_d_res_high")) == spec["resolution"] and cif_scalar(text, "_exptl.method") == "X-RAY DIFFRACTION", f"{pdb}: method/resolution drift")
    revisions = revision_rows(text)
    require(revisions and [int(row["ordinal"]) for row in revisions] == list(range(1, len(revisions) + 1)) and all(row["data_content_type"] == "Structure model" and row["revision_date"] for row in revisions), f"{pdb}: mmCIF revision history drift")
    deposition_date = cif_scalar(text, "_pdbx_database_status.recvd_initial_deposition_date")
    atoms = [parse_atom(row) for row in cif_rows(text, "atom_site") if row.get("pdbx_PDB_model_num", "1") == "1"]
    sequence = [row["mon_id"] for row in cif_rows(text, "entity_poly_seq") if row.get("entity_id") == "1" and row.get("hetero", "n").lower() == "n"]
    require(len(sequence) == spec["sequence_length"] and all(name in HEAVY for name in sequence), f"{pdb}: sequence identity/length drift")
    polymer = {}
    for atom in atoms:
        if atom["group"] == "ATOM":
            require(atom["chain"] not in polymer or polymer[atom["chain"]] == atom["entity_id"], f"{pdb}: polymer chain/entity substitution")
            polymer[atom["chain"]] = atom["entity_id"]
    require(polymer == spec["polymer"], f"{pdb}: polymer/helper inventory drift")
    refs = cif_rows(text, "struct_ref_seq")
    for chain in spec["chains"]:
        selected = [row for row in refs if row.get("pdbx_strand_id") == chain]
        require(len(selected) == 1 and selected[0].get("pdbx_db_accession") == UNIPROT[TARGET_OF[pdb]] and selected[0].get("pdbx_PDB_id_code", pdb).upper() == pdb, f"{pdb} {chain}: UniProt/accession drift")
    mutations = diffs(text)
    require(mutations == spec["mutations"], f"{pdb}: mutation/expression-tag drift")
    hetero = {}
    for atom in atoms:
        if atom["group"] != "HETATM" or atom["resname"] == "HOH" or atom["element"] == "H":
            continue
        key = (atom["chain"], atom["entity_id"], atom["resname"], atom["resseq"])
        hetero[key] = hetero.get(key, 0) + 1
    inventory = [{"chain": chain, "entity_id": entity, "ccd_id": resname, "resseq": resseq, "heavy_atom_record_count": count} for (chain, entity, resname, resseq), count in sorted(hetero.items())]
    return {"pdb_id": pdb, "entry_id": pdb, "deposition_date": deposition_date, "revision_history": revisions, "current_revision": revisions[-1], "atoms": atoms, "sequence": sequence, "sequence_sha256": sha_bytes(",".join(sequence).encode()), "polymer_chain_entities": polymer, "mutation_records": mutations, "hetero_inventory": inventory}


@lru_cache(maxsize=None)
def label_auth(pdb: str, chain: str) -> dict[int, set[int]]:
    result = {}
    for atom in read_raw(pdb)["atoms"]:
        if atom["chain"] == chain and atom["entity_id"] == "1" and atom["group"] == "ATOM" and atom["label_seq"]:
            result.setdefault(int(atom["label_seq"]), set()).add(int(atom["resseq"]))
    return result


def full_alignment(target: list[str], donor: list[str]) -> dict[int, int | None]:
    n, m = len(target), len(donor)
    score = [[0] * (m + 1) for _ in range(n + 1)]
    move = [[""] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        score[i][0], move[i][0] = -2 * i, "U"
    for j in range(1, m + 1):
        score[0][j], move[0][j] = -2 * j, "L"
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            options = [(score[i - 1][j - 1] + (2 if target[i - 1] == donor[j - 1] else -1), "D"), (score[i - 1][j] - 2, "U"), (score[i][j - 1] - 2, "L")]
            score[i][j], move[i][j] = max(options, key=lambda item: (item[0], {"D": 0, "U": 1, "L": 2}[item[1]]))
    result = {}
    i, j = n, m
    while i or j:
        action = move[i][j]
        if action == "D":
            result[i], i, j = j, i - 1, j - 1
        elif action == "U":
            result[i], i = None, i - 1
        else:
            j -= 1
    return result


@lru_cache(maxsize=None)
def alignment(target_pdb: str, pdb: str) -> dict[int, int | None]:
    return full_alignment(read_target(target_pdb)["sequence"], read_raw(pdb)["sequence"])


def target_label(target_pdb: str, number: int) -> int:
    if target_pdb == "7D2V":
        require(156 <= number <= 169, f"unmapped 7D2V residue {number}")
        return number + 23
    require(175 <= number <= 183 or 285 <= number <= 288 or 322 <= number <= 330, f"unmapped 7D5B residue {number}")
    return number - 12


def mapped_label(target_pdb: str, pdb: str, number: int) -> int:
    label = target_label(target_pdb, number)
    donor_label = alignment(target_pdb, pdb).get(label)
    require(donor_label is not None and read_target(target_pdb)["sequence"][label - 1] == read_raw(pdb)["sequence"][donor_label - 1], f"{target_pdb}->{pdb} {number}: full-sequence mapping failure")
    return donor_label


def donor_auth(pdb: str, number: int) -> int:
    return number + 61 if pdb == "5HU1" else number


def residue_atoms(data: dict[str, Any], chain: str, number: int) -> list[dict[str, Any]]:
    return [a for a in data["atoms"] if a["chain"] == chain and a["entity_id"] == "1" and a["group"] == "ATOM" and a["resname"] in HEAVY and a["element"] != "H" and int(a["resseq"]) == number]


def completeness(atoms: list[dict[str, Any]], resname: str) -> dict[str, Any]:
    result = {}
    for state in sorted({a["altloc"] for a in atoms}):
        selected = [a for a in atoms if a["altloc"] == state]
        positive = {a["atom"] for a in selected if a["occupancy"] > 0}
        result[state or "blank"] = {"deposited_atom_names": sorted({a["atom"] for a in selected}), "positive_occupancy_atom_names": sorted(positive), "zero_occupancy_atom_names": sorted({a["atom"] for a in selected if a["occupancy"] <= 0}), "missing_standard_heavy_atoms": sorted(HEAVY[resname] - positive), "occupancies": sorted({a["occupancy"] for a in selected}), "complete_standard_heavy_atoms": positive == HEAVY[resname] and len(selected) == len(HEAVY[resname])}
    return result


def quality(atoms: list[dict[str, Any]]) -> dict[str, Any]:
    positive = [a for a in atoms if a["occupancy"] > 0]
    factors = [a["b_factor"] for a in positive]
    return {"deposited_heavy_atom_record_count": len(atoms), "positive_occupancy_heavy_atom_count": len(positive), "zero_occupancy_heavy_atom_count": len(atoms) - len(positive), "altlocs": sorted({a["altloc"] for a in atoms if a["altloc"]}), "occupancy_min": min((a["occupancy"] for a in positive), default=None), "occupancy_max": max((a["occupancy"] for a in positive), default=None), "B_factor_min": min(factors) if factors else None, "B_factor_max": max(factors) if factors else None, "B_factor_mean": sum(factors) / len(factors) if factors else None, "atoms_with_B_ge_80": sum(value >= HIGH_B for value in factors), "very_high_B_factor_flag": any(value >= HIGH_B for value in factors), "B_factor_flag_is_not_a_validation_cutoff": True}


def expected_flank(data: dict[str, Any], pdb: str, chain: str, target_pdb: str, number: int, segment: list[dict[str, Any]]) -> dict[str, Any]:
    label = mapped_label(target_pdb, pdb, number)
    auth = donor_auth(pdb, number)
    atoms = residue_atoms(data, chain, auth)
    resname = read_target(target_pdb)["sequence"][target_label(target_pdb, number) - 1]
    require(data["sequence"][label - 1] == resname and (not atoms or all(a["resname"] == resname for a in atoms)), f"{pdb} {chain} {number}: flank identity drift")
    observed = label_auth(pdb, chain).get(label, set())
    require(not observed or observed == {auth}, f"{pdb} {chain} {number}: flank author/label drift")
    states = completeness(atoms, resname)
    distances = [dist(a["xyz"], b["xyz"]) for a in segment for b in atoms if a["occupancy"] > 0 and b["occupancy"] > 0]
    return {"target_resseq": number, "donor_label_seq": label, "donor_auth_seq": auth, "resname": resname, "deposited": bool(atoms), "complete_altloc_states": [state for state, row in states.items() if row["complete_standard_heavy_atoms"]], "per_altloc_completeness": states, "quality": quality(atoms), "minimum_segment_distance_angstrom": min(distances) if distances else None, "segment_contacts_4_5A": sum(value <= 4.5 for value in distances)}


def expected_coverage_row(raw: dict[str, Any], region_id: str, region: dict[str, Any], pdb: str, chain: str) -> dict[str, Any]:
    data = raw[pdb]
    target_pdb = region["target_pdb_id"]
    numbers = list(range(region["start"], region["end"] + 1))
    maps, states, qualities, all_atoms = {}, {}, {}, []
    for number in numbers:
        target_label_seq = target_label(target_pdb, number)
        label = mapped_label(target_pdb, pdb, number)
        auth = donor_auth(pdb, number)
        atoms = residue_atoms(data, chain, auth)
        resname = read_target(target_pdb)["sequence"][target_label_seq - 1]
        require(data["sequence"][label - 1] == resname and (not atoms or all(a["resname"] == resname for a in atoms)), f"{pdb} {chain} {number}: donor identity drift")
        observed = label_auth(pdb, chain).get(label, set())
        require(not observed or observed == {auth}, f"{pdb} {chain} {number}: author/label mapping drift")
        maps[str(number)] = {"target_label_seq": target_label_seq, "donor_label_seq": label, "donor_auth_seq": auth, "resname": resname}
        states[str(number)], qualities[str(number)] = completeness(atoms, resname), quality(atoms)
        all_atoms.extend(atoms)
    deposited = [n for n in numbers if states[str(n)]]
    positive = [n for n in numbers if any(s["positive_occupancy_atom_names"] for s in states[str(n)].values())]
    complete = [n for n in numbers if any(s["complete_standard_heavy_atoms"] for s in states[str(n)].values())]
    positive_atoms = [a for a in all_atoms if a["occupancy"] > 0]
    flanks = {label: expected_flank(data, pdb, chain, target_pdb, number, positive_atoms) for label, number in [("before", region["start"] - 1), ("after", region["end"] + 1)]}
    full = len(complete) == len(numbers)
    return {"pdb_id": pdb, "target": region["target"], "target_pdb_id": target_pdb, "target_range": f"A{region['start']}-{region['end']}", "target_residue_count": len(numbers), "target_entity_id": "1", "donor_entity_id": "1", "chain": chain, "target_template_residue_map": maps, "per_residue_altloc_completeness": states, "per_residue_quality": qualities, "deposited_fragment_residues": deposited, "positive_occupancy_fragment_residues": positive, "atom_complete_fragment_residues": complete, "deposited_fragment_count": len(deposited), "positive_occupancy_fragment_count": len(positive), "atom_complete_fragment_count": len(complete), "complete_local_donor_for_full_segment": full, "atom_complete_segment_coordinate_source": full, "validated_native_like_template": False, "native_loop_or_target_segment_claim_allowed": False, "template_coordinates_are_target_native": False, "donor_atoms_copied_to_target": False, "native_contact_recovery_inferred": False, "validation_status": "atom_complete_coordinates_require_modeling_and_independent_validation" if full else "partial_or_absent_fragment_not_a_native_segment", "observed_flanks": flanks, **quality(all_atoms)}


def expected_mappings(raw: dict[str, Any]) -> dict[str, Any]:
    structures = {pdb: {"target": TARGET_OF[pdb], "receptor_chains": SPECS[pdb]["chains"], "entity_id": "1", "uniprot": UNIPROT[TARGET_OF[pdb]], "entity_sequence_length": len(raw[pdb]["sequence"]), "entity_sequence_sha256": raw[pdb]["sequence_sha256"], "raw_mmcif_sha256": RAW_SHA256[pdb], "polymer_chain_entities": raw[pdb]["polymer_chain_entities"]} for pdb in PDBS}
    mappings = []
    for target_pdb, donors in [("7D2V", BACE1), ("7D5B", BACE2)]:
        target = read_target(target_pdb)
        for pdb in donors:
            aligned = alignment(target_pdb, pdb)
            pairs = sum(value is not None for value in aligned.values())
            identical = sum(value is not None and target["sequence"][label - 1] == raw[pdb]["sequence"][value - 1] for label, value in aligned.items())
            chain_maps = {}
            for chain in SPECS[pdb]["chains"]:
                numbers = range(156, 170) if target_pdb == "7D2V" else list(range(175, 184)) + list(range(285, 289)) + list(range(322, 331))
                chain_maps[chain] = {str(number): {"target_label_seq": target_label(target_pdb, number), "donor_label_seq": mapped_label(target_pdb, pdb, number), "donor_auth_seq": donor_auth(pdb, number), "resname": target["sequence"][target_label(target_pdb, number) - 1]} for number in numbers}
            mappings.append({"target_pdb_id": target_pdb, "donor_pdb_id": pdb, "target": TARGET_OF[pdb], "full_construct_alignment": "Needleman-Wunsch; match=2 mismatch=-1 gap=-2; deterministic diagonal/up/left tie order; label and author identifiers separately checked per chain", "aligned_label_pair_count": pairs, "identical_label_pair_count": identical, "full_label_map_sha256": sha_bytes(json.dumps(aligned, sort_keys=True, separators=(",", ":")).encode()), "explicit_chain_residue_mappings": chain_maps, "author_number_or_short_motif_alone_sufficient": False})
    return {"schema": "reversible-iris-color-change/bace-expanded-target-template-mappings/1", "mapping_policy": "full entity-1 construct sequence alignment plus explicit target-label/donor-label/donor-author residue maps for every deposited receptor chain; never author number or short motif alone", "targets": {pdb: {"entity_id": "1", "chain": "A", "entity_sequence_length": len(read_target(pdb)["sequence"]), "entity_sequence_sha256": read_target(pdb)["sequence_sha256"], "raw_mmcif_sha256": TARGET_RAW_SHA256[pdb]} for pdb in ["7D2V", "7D5B"]}, "structures": structures, "mappings": mappings}


def expected_complete(region_id: str, pdb: str, chain: str) -> list[int]:
    if region_id == "7D2V_A157-168":
        return list(range(157, 169)) if pdb != "5HU1" else [157, 158, 159, 160, 161, 162, 164, 165, 166, 167, 168]
    if region_id == "7D5B_A176-182":
        return [176, 177, 178] if pdb == "4BFB" else []
    if region_id == "7D5B_A286-287":
        return [286, 287] if pdb != "7N4N" else []
    if region_id == "7D5B_A323-329":
        return [329] if pdb == "7N4N" else list(range(323, 330))
    raise AssertionError(region_id)


def expected_deposited(region_id: str, pdb: str, chain: str) -> list[int]:
    if region_id == "7D2V_A157-168" and pdb == "5HU1":
        return list(range(157, 169))
    return expected_complete(region_id, pdb, chain)


def assert_findings(coverage: dict[str, Any]) -> None:
    rows = {(region["region_id"], row["pdb_id"], row["chain"]): row for region in coverage["regions"] for row in region["donors"]}
    require(len(rows) == 29, "expanded donor chain-row inventory drift")
    for (region_id, pdb, chain), row in rows.items():
        require(row["atom_complete_fragment_residues"] == expected_complete(region_id, pdb, chain), f"atom-complete partition drift: {region_id} {pdb} {chain}")
        require(row["deposited_fragment_residues"] == expected_deposited(region_id, pdb, chain), f"deposited partition drift: {region_id} {pdb} {chain}")
        require(not row["validated_native_like_template"] and not row["template_coordinates_are_target_native"] and not row["donor_atoms_copied_to_target"] and not row["native_contact_recovery_inferred"], "donor/native claim boundary drift")
    for pdb in BACE2:
        for chain in SPECS[pdb]["chains"]:
            require(all(n not in rows[("7D5B_A176-182", pdb, chain)]["deposited_fragment_residues"] for n in range(179, 183)), f"BACE2 A179-182 unexpectedly observed: {pdb} {chain}")
    for chain in ["A", "B"]:
        state = rows[("7D2V_A157-168", "5HU1", chain)]["per_residue_altloc_completeness"]["163"]["blank"]
        require(state["missing_standard_heavy_atoms"] == ["CD", "CG", "NE2", "OE1"] and not state["complete_standard_heavy_atoms"], f"5HU1 {chain} GLN163 sidechain drift")
        glu = rows[("7D5B_A286-287", "3ZKM", chain)]["per_residue_altloc_completeness"]["287"]
        require(set(glu) == {"A", "B"} and all(glu[s]["complete_standard_heavy_atoms"] and glu[s]["occupancies"] == [0.5] for s in ["A", "B"]), f"3ZKM {chain} GLU287 altloc drift")
    require(all(rows[("7D2V_A157-168", pdb, chain)]["complete_local_donor_for_full_segment"] for pdb in ["7MYI", "7MYR", "1FKN"] for chain in ["A", "B"]), "complete BACE1 partition drift")
    require(not rows[("7D2V_A157-168", "5HU1", "A")]["complete_local_donor_for_full_segment"] and not rows[("7D2V_A157-168", "5HU1", "B")]["complete_local_donor_for_full_segment"], "5HU1 promoted to complete")
    high_b = rows[("7D5B_A286-287", "4BFB", "B")]
    require(high_b["B_factor_max"] == 86.34 and high_b["atoms_with_B_ge_80"] == 5
            and high_b["per_residue_quality"]["286"]["B_factor_max"] == 86.34
            and high_b["per_residue_quality"]["287"]["B_factor_max"] == 79.40,
            "4BFB chain-B high-B donor-quality limitation drift")


def expected_provenance(raw: dict[str, Any]) -> dict[str, Any]:
    structures = {}
    for pdb in PDBS:
        spec, data = SPECS[pdb], raw[pdb]
        structures[pdb] = {"target": TARGET_OF[pdb], "accession_title": spec["title"], "experimental_method": "X-RAY DIFFRACTION", "resolution_angstrom": spec["resolution"], "uniprot": UNIPROT[TARGET_OF[pdb]], "receptor_entity_id": "1", "receptor_chains": spec["chains"], "polymer_chain_entities": data["polymer_chain_entities"], "mutation_context": spec["mutation_summary"], "struct_ref_seq_dif": data["mutation_records"], "ligand_context": spec["ligands"], "helper_context": spec["helper"], "receptor_chain_nonwater_hetero_inventory": data["hetero_inventory"], "entry_id": data["entry_id"], "deposition_date": data["deposition_date"], "current_mmcif_revision": data["current_revision"], "mmcif_revision_history": data["revision_history"], "raw_mmcif": f"analysis/bace-expanded-donor-raw-2026-12-16/{pdb}.cif", "download_url": f"https://files.rcsb.org/download/{pdb}.cif", "retrieved_at_utc": RETRIEVED_AT[pdb], "retrieval_method": "HTTPS GET with curl --fail --location from files.rcsb.org", "retrieval_succeeded": True, "retrieval_failure": None, "raw_mmcif_bytes": RAW_BYTES[pdb], "raw_mmcif_sha256": RAW_SHA256[pdb], "entity_sequence_sha256": data["sequence_sha256"], "coordinates_modeled": False, "donor_atoms_copied_to_target": False, "validated_native_like_template": False}
    return {"schema": "reversible-iris-color-change/bace-expanded-source-provenance/1", "raw_directory": "analysis/bace-expanded-donor-raw-2026-12-16", "raw_file_count": 8, "raw_tree": raw_root_record(), "structures": structures, "source_revision_policy": "per-structure current mmCIF major/minor revision, revision date and full history parsed from raw _pdbx_audit_revision_history; exact download URL, byte count and SHA-256 are pinned", "raw_acquisition": {"attempted_file_count": 8, "successful_file_count": 8, "failed_file_count": 0, "failed_retrievals": [], "failure_retention_policy": "every failed or partial retrieval is retained in failed_retrievals; no failed or substituted source may be silently omitted"}, "wave13_manifest_sha256": WAVE13_MANIFEST_SHA256, "wave13_receipt_sha256": WAVE13_RECEIPT_SHA256, "wave14_manifest_sha256": WAVE14_MANIFEST_SHA256, "wave14_receipt_sha256": WAVE14_RECEIPT_SHA256, "historical_artifacts_modified": False, "raw_structure_modifications_after_retrieval": False, "generation_network_access": False, "software_installed": False, "coordinate_modeling_invoked": False, "donor_coordinate_transfer_invoked": False, "receptor_repair_or_conversion_invoked": False, "docking_engine_invoked": False}


@lru_cache(maxsize=1)
def verify_historical_semantics() -> dict[str, Any]:
    require(sha(WAVE13 / "run_manifest.json") == WAVE13_MANIFEST_SHA256 and sha(WAVE13 / "receipt.json") == WAVE13_RECEIPT_SHA256, "Wave 13 historical pins drift")
    require(sha(WAVE14 / "run_manifest.json") == WAVE14_MANIFEST_SHA256 and sha(WAVE14 / "receipt.json") == WAVE14_RECEIPT_SHA256, "Wave 14 historical pins drift")
    commands = [("wave13", "verify_bace_receptor_state_policy.py", WAVE13, WAVE13_RECEIPT_SHA256, {"status": "PREPARATION_BLOCKED", "candidate_states": 4, "eligible_states": 0, "executable_planned_runs": 0, "actual_runs": 0, "blockers_verified": 19}), ("wave14", "verify_bace_template_feasibility.py", WAVE14, WAVE14_RECEIPT_SHA256, {"status": "TEMPLATE_FEASIBILITY_BLOCKED", "generated_models": 0, "eligible_states": 0, "executable_planned_docking_runs": 0, "actual_docking_runs": 0, "wave13_blockers_verified": 19, "raw_structures_reparsed": 11})]
    results = {}
    for wave, script, dossier, pin, expected in commands:
        command = [sys.executable, "-B", "-S", str(REPO_ROOT / "analysis" / script), "--dossier", str(dossier), "--receipt-sha256", pin, "--json"]
        completed = subprocess.run(command, capture_output=True, text=True, check=False)
        require(completed.returncode == 0, f"pinned {wave} semantic verification failed: {completed.stderr.strip()}")
        result = json.loads(completed.stdout)
        require(result.get("ok") is True and all(result.get(key) == value for key, value in expected.items()), f"pinned {wave} verifier semantics drift")
        results[wave] = {"verifier": f"analysis/{script}", "receipt_sha256": pin, "status": expected["status"], "semantics": expected}
    return results


def expected_historical() -> dict[str, Any]:
    blockers = load_strict(WAVE13 / "blockers.json")
    manifest13 = load_strict(WAVE13 / "run_manifest.json")
    manifest14 = load_strict(WAVE14 / "run_manifest.json")
    require(blockers["independent_structural_blocker_count"] == len(blockers["blockers"]) == 19 and manifest13["status"] == "PREPARATION_BLOCKED" and manifest13["actual_run_count"] == 0, "Wave 13 blocker/no-run semantics drift")
    require(manifest14["status"] == "TEMPLATE_FEASIBILITY_BLOCKED" and manifest14["generated_model_count"] == manifest14["actual_docking_run_count"] == 0, "Wave 14 blocked/no-model semantics drift")
    return {"schema": "reversible-iris-color-change/bace-expanded-historical-preservation/1", "wave11": tree_record(WAVE11), "wave12": tree_record(WAVE12), "wave13": tree_record(WAVE13), "wave14": tree_record(WAVE14), "wave13_manifest_sha256": WAVE13_MANIFEST_SHA256, "wave13_receipt_sha256": WAVE13_RECEIPT_SHA256, "wave14_manifest_sha256": WAVE14_MANIFEST_SHA256, "wave14_receipt_sha256": WAVE14_RECEIPT_SHA256, "pinned_semantic_verification": verify_historical_semantics(), "historical_artifacts_modified": False, "wave13_independent_blocker_count": 19, "wave13_blockers": blockers["blockers"], "all_19_blockers_independently_unresolved": True, "wave14_sidechain_modeling_and_activation_policy_unchanged": True}


def expected_model_policy() -> dict[str, Any]:
    policy = load_strict(WAVE14 / "model_uncertainty_policy.json")
    require(policy["status"] == "TEMPLATE_FEASIBILITY_BLOCKED" and not policy["executed"] and policy["generated_model_count"] == 0 and policy["eligible_state_count"] == 0, "Wave 14 modeling policy drift")
    return dict(policy, schema="reversible-iris-color-change/bace-expanded-model-uncertainty-policy/1", status=STATUS, wave14_policy_sha256=sha(WAVE14 / "model_uncertainty_policy.json"), atom_complete_donor_coordinates_are_validated_native_like_templates=False, donor_atoms_copied_to_target_models=False, native_contact_recovery_inferred=False)


def expected_gates() -> dict[str, Any]:
    return {"same_frame_symmetry_aware_exact_mapped_native_heavy_atom_RMSD_max_angstrom": 2.0, "alignment_allowed": False, "reference_substitution_allowed": False, "seed_relaxation_allowed": False, "all_required_native_catalytic_contacts_both_targets": True, "every_seed": SEEDS, "affinity_score_is_pose_validation": False}


def expected_manifest() -> dict[str, Any]:
    model = expected_model_policy()
    return {"schema": "reversible-iris-color-change/bace-expanded-donor-run-manifest/1", "wave": 15, "date": "2026-12-16", "base_commit": BASE_COMMIT, "branch": BRANCH, "status": STATUS, "generated_model_count": 0, "generated_models": [], "eligible_state_count": 0, "conditional_future_model_cap": 30, "conditional_future_model_counts": model["conditional_future_model_contract"]["model_counts"], "executable_planned_docking_run_count": 0, "planned_docking_runs": [], "actual_docking_run_count": 0, "completed_docking_run_count": 0, "failed_docking_run_count": 0, "docking_executed": False, "docking_engine_invoked": False, "scores": [], "rmsd_values": [], "candidate_promotion_allowed": False, "donor_atoms_copied_to_target_count": 0, "native_contact_recovery_claimed": False, "acceptance": expected_gates() | {"passed": False}, "historical_wave13": {"manifest_sha256": WAVE13_MANIFEST_SHA256, "receipt_sha256": WAVE13_RECEIPT_SHA256, "independent_structural_blocker_count": 19, "manifest_unchanged": True}, "historical_wave14": {"manifest_sha256": WAVE14_MANIFEST_SHA256, "receipt_sha256": WAVE14_RECEIPT_SHA256, "generated_model_count": 0, "actual_docking_run_count": 0, "manifest_unchanged": True}, "validated_modeler_and_independent_validator_activation_gate_satisfied": False, "next_scope_permitted": False}


def expected_commands() -> dict[str, Any]:
    return {"schema": "reversible-iris-color-change/bace-expanded-commands/1", "raw_acquisition": "One-time 2026-12-16 HTTPS retrieval of eight files.rcsb.org mmCIFs; immutable bytes and retrieval metadata are pinned in source_provenance.json; generation never downloads", "scientific_driver": "PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B -S analysis/run_bace_expanded_donor.py --execute", "receipt_regeneration": "PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B -S analysis/run_bace_expanded_donor.py --finalize", "standalone_verifier": "PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B analysis/verify_bace_expanded_donor.py --receipt-sha256 <release-receipt-sha256> --json", "focused_tests": "PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B -m unittest analysis.test_bace_expanded_donor -v", "historical_wave14_verifier": f"python -B -S analysis/verify_bace_template_feasibility.py --receipt-sha256 {WAVE14_RECEIPT_SHA256} --json", "historical_wave13_verifier": f"python -B -S analysis/verify_bace_receptor_state_policy.py --receipt-sha256 {WAVE13_RECEIPT_SHA256} --json", "unified_receipt_verifier": "python -B analysis/verify_wave_receipts.py --check-explorer --json", "external_pin": ".github/workflows/bace-expanded-donor.yml contains the final literal receipt SHA-256", "mutation_test_pin_policy": "in-process no-pin calls are temporary mutation tests only; production CLI always requires --receipt-sha256"}


def expected_environment() -> dict[str, Any]:
    return {"schema": "reversible-iris-color-change/bace-expanded-environment/1", "runtime_contract": "Python standard library with site-packages disabled; host packages and Python patch versions are non-semantic", "third_party_packages_required": False, "raw_acquisition_network_access": True, "generation_network_access": False, "software_installed": False, "coordinate_modeling_invoked": False, "donor_coordinate_transfer_invoked": False, "receptor_repair_or_conversion_invoked": False, "docking_engine_invoked": False, "other_repositories_modified": False}


def expected_claim_flags() -> dict[str, Any]:
    return {"expanded_donor_evidence_inventory_defined": True, "validated_native_like_templates": False, "models": False, "generated_models": False, "eligible_states": False, "candidate_promotion": False, "model_geometry_validation": False, "donor_atoms_copied_to_target": False, "native_contact_recovery": False, "docking": False, "executable_planned_docking_runs": False, "actual_docking_runs": False, "pose_recovery": False, "affinity": False, "selectivity": False, "iris_efficacy": False, "safety": False, "reversibility": False, "pharmacokinetics": False, "clinical_readiness": False, "dose_or_regimen": False, "human_or_animal_use_recommendation": False}


def derive_documents() -> dict[str, Any]:
    raw = {pdb: read_raw(pdb) for pdb in PDBS}
    coverage = {"schema": "reversible-iris-color-change/bace-expanded-donor-coverage/1", "status": STATUS, "completeness_policy": "model 1; standard deposited amino-acid heavy atoms; hydrogens excluded; zero occupancy unobserved; each altloc separate; no altloc union, averaging or occupancy promotion", "B_factor_policy": f"record exact positive-occupancy heavy-atom values and flag any B >= {HIGH_B:.1f}; flag is contextual and not a validation cutoff", "flank_policy": "immediate mapped before/after residues on the same donor chain; deposited identity, per-altloc completeness, B factors and positive-occupancy segment distances are recorded without inferring target geometry", "regions": []}
    for region_id, region in REGIONS.items():
        coverage["regions"].append({"region_id": region_id, "target_range": f"A{region['start']}-{region['end']}", "target_pdb_id": region["target_pdb_id"], "target": region["target"], "donors": [expected_coverage_row(raw, region_id, region, pdb, chain) for pdb in region["donors"] for chain in SPECS[pdb]["chains"]]})
    assert_findings(coverage)
    historical = expected_historical()
    model = expected_model_policy()
    documents = {"target_template_mappings.json": expected_mappings(raw), "expanded_donor_coverage.json": coverage, "model_uncertainty_policy.json": model, "historical-preservation.json": historical, "source_provenance.json": expected_provenance(raw), "provenance/environment.json": expected_environment(), "provenance/commands.json": expected_commands(), "run_manifest.json": expected_manifest()}
    documents["blockers.json"] = {"schema": "reversible-iris-color-change/bace-expanded-donor-blockers/1", "status": STATUS, "acceptance_passed": False, "wave13_independent_structural_blocker_count": 19, "all_19_blockers_independently_unresolved": True, "wave13_blockers": historical["wave13_blockers"], "expanded_donor_findings": ["ATOM_COMPLETE_COORDINATES_ARE_NOT_VALIDATED_NATIVE_LIKE_TEMPLATES", "BACE2_A179_182_UNOBSERVED_ACROSS_ALL_INSPECTED_EXPANDED_DONOR_CHAINS", "5HU1_GLN163_EQUIVALENT_SIDECHAIN_INCOMPLETE", "3ZKM_GLU287_HALF_OCCUPANCY_A_B_ALTLOCS_REQUIRE_EXPLICIT_HANDLING", "LIGAND_WATER_HELPER_AND_ALTERNATE_STATE_CONTEXT_REMAINS_UNRESOLVED", "NO_VALIDATED_MODELER_AND_INDEPENDENT_VALIDATOR_ACTIVATION", "NO_DONOR_ATOM_TRANSFER_OR_NATIVE_CONTACT_RECOVERY"], "limitations": ["BACE2 A179-182 remain unobserved across every inspected expanded donor chain", "5HU1 GLN163-equivalent sidechain lacks CD/CG/OE1/NE2 and is not a complete 66F/verubecestat loop donor", "3ZKM GLU287 A/B alternate conformers are 0.50 occupancy each and require explicit state handling without union or promotion", "4BFB chain-A S286/E287 coordinates are deposited at 0.50 occupancy", "4BFB chain-B A286-287 coordinates are high-B quality-limited (SER286 Bmax 86.34 A^2, GLU287 Bmax 79.40 A^2, five atoms with B >= 80 A^2) and remain unvalidated donor coordinates", "7N4N lacks mapped A176-182 and A286-287 residues and has only complete Y329 in A323-329", "atom-complete coordinates are not validated native-like templates and no donor atoms were copied", "waters, ligand poses and helper-induced conformations remain unresolved", "no validated modeler and independent validator activation gate is satisfied"], "all_sidechain_modeling_requirements_retained": True, "altloc_water_and_state_blockers_retained": True, "validated_modeler_and_independent_validator_activation_gate_satisfied": False, "generated_model_count": 0, "eligible_state_count": 0, "candidate_promotion_allowed": False, "donor_atoms_copied_to_target_count": 0, "native_contact_recovery_claimed": False}
    documents["raw_outputs/no_models_or_docking.json"] = {"schema": "reversible-iris-color-change/bace-expanded-no-models-or-docking/1", "status": STATUS, "generated_model_count": 0, "eligible_state_count": 0, "executable_planned_docking_run_count": 0, "actual_docking_run_count": 0, "docking_executed": False, "models": [], "scores": [], "rmsd_values": [], "candidate_promotion_allowed": False, "donor_atoms_copied_to_target_count": 0, "native_contact_recovery_claimed": False, "reason": "atom coverage does not validate native-like templates; all 19 Wave 13 blockers, sidechain/altloc/water/state requirements and the missing modeler+independent-validator activation gate remain unresolved"}
    return documents


def expected_report(coverage: dict[str, Any], historical: dict[str, Any]) -> str:
    rows = {(region["region_id"], row["pdb_id"], row["chain"]): row for region in coverage["regions"] for row in region["donors"]}
    gln_b = max(rows[("7D2V_A157-168", "5HU1", chain)]["per_residue_quality"]["163"]["B_factor_max"] for chain in ["A", "B"])
    return f"""# Wave 15 — Expanded BACE donor evidence

## Status: {STATUS}

This additive AI-assisted hobby-research packet inventories eight additional public raw mmCIF deposits outside the prior 11-structure corpus. **Generated models: 0; eligible states: 0; executable planned docking runs: 0; actual docking runs: 0; candidate promotion: false; donor atoms copied into target models: 0.** No coordinate generation, receptor repair, donor-coordinate transfer, native-contact recovery inference, or docking occurred.

All **{historical['wave13_independent_blocker_count']} Wave 13 blockers remain independently unresolved**. Wave 13/14 manifests, receipts, artifact trees and modeling gates are pinned and unchanged. Atom-complete deposited coordinates are evidence of local atom coverage only, **not validated native-like templates**.

## 7D2V A157-168 expanded coverage

- **7MYI (1.25 A, ZQS/compound #6):** A/B157-168 each contain all standard heavy atoms for all 12 residues, including complete GLN163, at unit occupancy and with observed immediate flanks. This does not validate loop geometry in 7D2V.
- **7MYR (1.72 A, ZRD/compound #18) and 1FKN (1.90 A, 1OL inhibitor):** each independently contains complete A/B157-168 copies. Exact label/author maps, occupancies, altlocs, B factors and flanks are recomputed in `expanded_donor_coverage.json`.
- **5HU1 (1.50 A, 66F/verubecestat):** A/B author-numbered 218-229 map to target A157-168 by full-construct alignment. Both copies retain 11 atom-complete residues but GLN163-equivalent author GLN224 contains only N/CA/C/O/CB; **CD, CG, OE1 and NE2 remain unobserved**. Its GLN maximum deposited-heavy-atom B factor is {gln_b:.2f} A^2. It is not a complete 66F-complex loop donor and no newer complete 66F complex is claimed.

## 7D5B expanded coverage

- **A176-182:** 4BFB A/B contain complete P176/V177/A178 only; G179/S180/G181/T182 are absent. 3ZKM, 3ZKN and 7N4N have no mapped segment residues. **A179-182 remain unobserved across every inspected expanded donor chain.**
- **A286-287:** 3ZKM and 3ZKN each contain complete A/B S286-E287. In 3ZKM, GLU287 has complete A and B alternate states at 0.50 occupancy each; no cross-altloc union is used. 4BFB also contains complete A/B copies (chain A deposited at 0.50 occupancy); 7N4N has neither residue. Half occupancy is recorded exactly and is neither promoted nor interpreted as validation. 4BFB chain-B S286/E287 are high-B donor-quality limited (SER286 Bmax 86.34 A^2, GLU287 Bmax 79.40 A^2; five atoms with B >= 80 A^2), which does not change the atom-completeness inventory.
- **A323-329:** 3ZKM, 3ZKN and 4BFB each contain complete A/B323-329. 7N4N contains only complete A Y329; M323/G324/A325/G326/L327/N328 remain absent. These coordinates remain donor-state-specific.

## Metadata, helper and state context

The eight hash-pinned RCSB files, exact URLs, UTC retrieval records, current mmCIF revision histories, accession titles, resolutions, mutation/expression-tag records, ligand inventories, helper chains and raw hashes are in `source_provenance.json`; no retrieval failed and the failure-retention policy records any future failed or partial retrieval rather than omitting it. Fab contexts (3ZKM/3ZKN), Xaperone contexts (4BFB/7N4N), inhibitor/apo and chain asymmetry are retained rather than normalized away. Waters, ligand poses, helper-induced conformational effects and alternate states remain unresolved blockers; no donor water or contact is target-native.

## Modeling and activation remain blocked

The Wave 14 atom-origin ledger and conditional contract are retained without expansion: serious loop and sidechain modeling plus independent MolProbity/PHENIX-class validation remain mandatory for topology, continuity, closure, anchors, bonds, angles, chirality, cis-trans, Ramachandran, rotamer, Cbeta, all-atom clashes, ligand, water and observed-displacement checks. **The validated modeler + independent-validator activation gate is not satisfied.** Package availability alone cannot activate modeling. The conditional cap remains 30 models, with all failures and model spread retained and no docking Cartesian expansion.

## Dossier and verification

`target_template_mappings.json` records full-construct Needleman-Wunsch maps and per-chain label/author identities. `expanded_donor_coverage.json` independently enumerates 29 donor-chain/region records with per-residue altloc completeness, zero occupancy, exact B-factor summaries and observed flanks. `model_uncertainty_policy.json`, `blockers.json`, `run_manifest.json` and `raw_outputs/no_models_or_docking.json` preserve every modeling, water/state and no-run boundary. `historical-preservation.json` carries Wave 11-14 tree pins and pinned Wave 13/14 semantic verification.

The standard-library generator is offline and deterministic; the standalone verifier independently reparses every target and expanded raw mmCIF, recomputes all mappings and coverage, requires an external receipt SHA-256, and rejects accession/hash/context/coverage substitutions, raw or metadata tampering, truncated outputs and contradictory success/model/docking claims. Focused adversarial tests include clean no-site-packages regeneration and immutable-history checks.

**Claim boundary:** expanded donor modeling is blocked. No donor atoms were copied, no native contacts were recovered, and no models, eligible states, docking, pose recovery, affinity, selectivity, iris efficacy, safety, reversibility, PK, clinical readiness, dose/regimen or human/animal-use recommendation is established.
"""


def assert_no_unsupported_claims(text: str, label: str) -> None:
    normalized = re.sub(r"\s+", " ", text.lower())
    clauses = re.split(r"[.!?;\n]+|\b(?:but|however|nevertheless|nonetheless|yet)\b", normalized)
    micro = [piece for clause in clauses for piece in clause.split(",")]
    item = r"(?:pose\s+recovery|affinity|selectivity|iris\s+efficacy|safety|reversibility|pharmacokinetics|pk|tissue\s+distribution)"
    combined = item + r"(?:\s*,\s*" + item + r")*(?:\s*,?\s*(?:and|or)\s*" + item + r")?\s+(?:established|validated|achieved|confirmed|demonstrated|passed|successful)\b"
    count = r"(?:\d+|zero|one|two|three|four|five|six|seven|eight|nine|ten|eleven|twelve|thirteen|fourteen|fifteen|sixteen|seventeen|eighteen|nineteen|twenty|thirty|forty|fifty|hundred)"
    patterns = [r"\b(?:docking|redocking|modeling|modelling)(?:\s+\w+){0,2}\s+(?:has|have)\s+(?:succeeded|completed|validated|passed|generated)\b", r"\b(?:docking|redocking|modeling|modelling)\s+(?:succeeded|successful|completed|validated|passed)\b", r"\b(?:docking|redocking|modeling|modelling)\s+(?:was|is|were|are)\s+(?:succeeded|successful|completed|validated|passed)\b", r"\b" + count + r"\s+(?:\w+\s+){0,2}models?\s+(?:were|was|are|is|has|have)?\s*(?:generated|completed|produced|built)\b", r"\bmodels?\s+(?:(?:were|was|are|is)\s+)?(?:generated|completed|produced|built)\b", r"\b(?:a|an|" + count + r")\s+(?:\w+\s+){0,2}candidates?\s+(?:were|was|are|is|has|have)?\s*(?:promoted|advanced|selected)\b", r"\bcandidates?\s+(?:(?:were|was|are|is)\s+)?(?:promoted|advanced|selected)\b", combined, r"\b(?:safe|harmless)\s+(?:for|in)\s+(?:humans?|animals?)\b", r"\brecommended\s+(?:dose|doses|dosing|regimen|regimens)\b", r"\bclinically\s+ready\b"]
    def check(clause: str, pattern: str) -> None:
        for match in re.finditer(pattern, clause):
            if re.search(r"(?:^|\s)(?:no|not|never|without)$", clause[:match.start()].strip()):
                continue
            raise ValueError(f"unsupported affirmative claim in {label}: {match.group(0)}")
    for clause in clauses:
        check(clause, combined)
    for clause in micro:
        for pattern in patterns:
            check(clause, pattern)


def validate_public_documentation(repo_root: Path, expected_receipt_sha256: str | None = None) -> None:
    root = repo_root.resolve()
    root_readme, analysis_readme = root / "README.md", root / "analysis" / "README.md"
    workflow = root / ".github" / "workflows" / "bace-expanded-donor.yml"
    report = root / "analysis" / "bace-expanded-donor-run-2026-12-16" / "BACE_EXPANDED_DONOR.md"
    for path in [root_readme, analysis_readme, workflow, report]:
        require(path.is_file() and path.stat().st_size > 0, f"required public documentation/link target missing: {path}")
    root_text, analysis_text, workflow_text = root_readme.read_text(), analysis_readme.read_text(), workflow.read_text()
    require("(analysis/bace-expanded-donor-run-2026-12-16/BACE_EXPANDED_DONOR.md)" in root_text, "root README Wave 15 report link drift")
    require("(bace-expanded-donor-run-2026-12-16/BACE_EXPANDED_DONOR.md)" in analysis_text, "analysis README Wave 15 report link drift")
    require(all(text in root_text for text in ["Wave 15", STATUS, "0 generated models", "0 eligible states", "0 executable planned docking runs", "0 actual docking runs", "19 Wave 13 blockers", "14/85/21"]), "root README Wave 15 claim boundaries drift")
    require(all(text in analysis_text for text in ["Wave 15", STATUS, "`0` generated models", "`0` eligible states", "`0` executable planned docking runs", "`0` actual docking runs", "`19` Wave 13 blockers", "14/85/21"]), "analysis README Wave 15 claim boundaries drift")
    analysis_pins = re.findall(r"analysis/verify_bace_expanded_donor\.py\s*\\?\s*--receipt-sha256 ([0-9a-f]{64})", analysis_text)
    commands = re.findall(r"(?m)^[ \t]*run:[ \t]*(python -B analysis/verify_bace_expanded_donor\.py --receipt-sha256 ([0-9a-f]{64}) --json)[ \t]*$", workflow_text)
    tests = re.findall(r"(?m)^[ \t]*run:[ \t]*(python -B -m unittest analysis\.test_bace_expanded_donor -v)[ \t]*$", workflow_text)
    dependency = "python -m pip install --only-binary=:all: numpy scipy matplotlib rdkit pypdf==7.3.1"
    require(workflow_text.count("name: Install offline scientific dependencies") == 1 and workflow_text.count(dependency) == 1, "CI dependency provisioning drift")
    wave14_commands = re.findall(r"(?m)^[ \t]*run:[ \t]*python -B analysis/verify_bace_template_feasibility\.py --receipt-sha256 1dd55035fcc2039378de45c08c77f0bd65d803433b95e664e9b5a8240b2dc6c5 --json[ \t]*$", workflow_text)
    wave14_tests = re.findall(r"(?m)^[ \t]*run:[ \t]*python -B -m unittest analysis\.test_bace_template_feasibility -v[ \t]*$", workflow_text)
    wave13_commands = re.findall(r"(?m)^[ \t]*run:[ \t]*python -B analysis/verify_bace_receptor_state_policy\.py --receipt-sha256 c6c8476d725a6a58759f976311bcb72aec8d847411cc7889e7eb656ad9cad2fe --json[ \t]*$", workflow_text)
    wave13_tests = re.findall(r"(?m)^[ \t]*run:[ \t]*python -B -m unittest analysis\.test_bace_receptor_state_policy -v[ \t]*$", workflow_text)
    unified_commands = re.findall(r"(?m)^[ \t]*run:[ \t]*python -B analysis/verify_wave_receipts\.py --check-explorer --json[ \t]*$", workflow_text)
    unified_tests = re.findall(r"(?m)^[ \t]*run:[ \t]*python -B -m unittest analysis\.test_verify_wave_receipts -v[ \t]*$", workflow_text)
    require(len(commands) == len(tests) == len(wave14_commands) == len(wave14_tests) == len(wave13_commands) == len(wave13_tests) == len(unified_commands) == len(unified_tests) == 1, "CI must contain unique Wave 15, pinned Wave 14/13 and unified verification/test lanes")
    require(len(analysis_pins) == 1 and analysis_pins[0] == commands[0][1], "analysis README/CI receipt pin agreement drift")
    if expected_receipt_sha256 is not None:
        require(analysis_pins[0] == expected_receipt_sha256, "external receipt SHA does not match analysis README/CI pin")
    require("analysis.test_bace_expanded_donor" in analysis_text and "branches: [main, wave15-expanded-donor-modeling-2026-12-16]" in workflow_text and "PENDING" not in workflow_text, "public test/CI branch/pin drift")
    assert_no_unsupported_claims(root_text, "root README")
    assert_no_unsupported_claims(analysis_text, "analysis README")


def verify_dossier(dossier: Path = DEFAULT_DOSSIER, repo_root: Path = REPO_ROOT, expected_receipt_sha256: str | None = None) -> dict[str, Any]:
    dossier = dossier.resolve()
    receipt_path = dossier / "receipt.json"
    receipt_sha = sha(receipt_path)
    if expected_receipt_sha256 is not None:
        require(valid_hash(expected_receipt_sha256), "expected receipt SHA-256 must be 64 lowercase hexadecimal characters")
        require(receipt_sha == expected_receipt_sha256, "receipt SHA-256 mismatch")
    receipt = load_schema(dossier, "receipt.json")
    require(receipt["wave"] == 15 and receipt["date"] == "2026-12-16" and receipt["base_commit"] == BASE_COMMIT and receipt["branch"] == BRANCH and receipt["status"] == STATUS, "receipt wave/date/identity/status drift")
    require(receipt["acceptance_passed"] is False and receipt["claim_flags"] == expected_claim_flags(), "receipt acceptance/complete claim-flag mapping drift")
    require([receipt[key] for key in ["generated_model_count", "eligible_state_count", "executable_planned_docking_run_count", "actual_docking_run_count", "donor_atoms_copied_to_target_count"]] == [0, 0, 0, 0, 0] and not receipt["docking_executed"] and not receipt["candidate_promotion_allowed"] and not receipt["native_contact_recovery_claimed"] and receipt["conditional_future_model_cap"] == 30, "receipt model/state/run/transfer accounting drift")
    require(receipt["historical_wave13"] == {"manifest_sha256": WAVE13_MANIFEST_SHA256, "receipt_sha256": WAVE13_RECEIPT_SHA256, "independent_structural_blocker_count": 19, "manifest_unchanged": True} and receipt["historical_wave14"] == {"manifest_sha256": WAVE14_MANIFEST_SHA256, "receipt_sha256": WAVE14_RECEIPT_SHA256, "generated_model_count": 0, "actual_docking_run_count": 0, "manifest_unchanged": True}, "Wave 13/14 receipt accounting drift")
    require(receipt["unified_wave_accounting"] == {"additive_expanded_donor_receipt": True, "included_in_unified_numerical_wave_count": False, "existing_unified_counts_expected": {"runs": 14, "outputs": 85, "tracked_input_pins": 21}, "unified_wave_receipt_counts_modified": False}, "unified accounting drift")
    actual_files = {p.relative_to(dossier).as_posix() for p in dossier.rglob("*") if p.is_file() and p != receipt_path}
    actual_dirs = {p.relative_to(dossier).as_posix() for p in dossier.rglob("*") if p.is_dir()}
    require(actual_files == GENERATED_FILES and actual_dirs == {"provenance", "raw_outputs"}, "verifier-owned file/directory inventory drift")
    require(receipt["expected_file_inventory"] == sorted(actual_files) and set(receipt["outputs"]) == actual_files, "receipt inventory drift")
    for relative, expected in receipt["outputs"].items():
        path = (dossier / relative).resolve()
        require(relative and not relative.startswith("/") and ".." not in Path(relative).parts and path.is_relative_to(dossier) and path.is_file() and path.stat().st_size > 0 and expected == meta(path), f"missing/empty/hash-drift output: {relative}")
    require(set(receipt["analysis_sources"]) == SOURCE_SCRIPTS, "analysis source inventory drift")
    for relative, digest in receipt["analysis_sources"].items():
        path = (repo_root / relative).resolve()
        require(path.is_file() and valid_hash(digest) and sha(path) == digest, f"analysis source hash drift: {relative}")
    validate_public_documentation(repo_root, expected_receipt_sha256)
    for relative in SCHEMAS:
        if relative != "receipt.json":
            load_schema(dossier, relative)
    require(load_strict(dossier / "provenance" / "scientific-driver-execution.log") == {"actual_docking_runs": 0, "candidate_promotion": False, "coordinate_modeling_invoked": False, "docking_executed": False, "donor_atoms_copied_to_target": 0, "eligible_states": 0, "executable_planned_docking_runs": 0, "generated_models": 0, "generation_network_access": False, "native_contact_recovery_claimed": False, "receptor_repair_or_conversion_invoked": False, "software_installed": False, "status": STATUS, "wave13_blockers_retained": 19}, "scientific-driver execution semantics drift")
    raw_tree = raw_root_record()
    derived = derive_documents()
    for relative, expected in derived.items():
        require(load_schema(dossier, relative) == expected, f"independently rederived document drift: {relative}")
    require(receipt["raw_tree"] == raw_tree, "receipt raw tree drift")
    derived_blockers = derived["blockers.json"]
    require(receipt["wave13_independent_structural_blocker_count"] == derived_blockers["wave13_independent_structural_blocker_count"] == len(derived_blockers["wave13_blockers"]) == len(derived["historical-preservation.json"]["wave13_blockers"]) == 19, "receipt/derived Wave13 independent structural blocker count drift")
    require(receipt["historical_preservation"] == {wave: derived["historical-preservation.json"][wave] for wave in ["wave11", "wave12", "wave13", "wave14"]}, "historical tree preservation drift")
    require(receipt["structure_identity_pins"] == {pdb: {"raw_mmcif_sha256": RAW_SHA256[pdb]} for pdb in PDBS} and receipt["raw_tree"] == raw_tree, "receipt raw structure/tree pins drift")
    report = (dossier / "BACE_EXPANDED_DONOR.md").read_text()
    require(report == expected_report(derived["expanded_donor_coverage.json"], derived["historical-preservation.json"]), "independently rendered canonical report drift")
    require(f"Status: {STATUS}" in report and "Generated models: 0" in report and "actual docking runs: 0" in report and "19 Wave 13 blockers" in report and "donor atoms copied into target models: 0" in report, "report required-boundary text drift")
    assert_no_unsupported_claims(report, "generated report")
    return {"ok": True, "receipt_sha256": receipt_sha, "status": STATUS, "generated_models": 0, "eligible_states": 0, "executable_planned_docking_runs": 0, "actual_docking_runs": 0, "candidate_promotion_allowed": False, "donor_atoms_copied_to_target": 0, "wave13_blockers_verified": 19, "raw_structures_reparsed": 10, "expanded_donor_chain_records": 29, "files_verified": len(receipt["outputs"]) + 1}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dossier", type=Path, default=DEFAULT_DOSSIER)
    parser.add_argument("--receipt-sha256", required=True)
    parser.add_argument("--json", action="store_true")
    args = parser.parse_args()
    print(json.dumps(verify_dossier(args.dossier, expected_receipt_sha256=args.receipt_sha256), indent=2))


if __name__ == "__main__":
    main()
