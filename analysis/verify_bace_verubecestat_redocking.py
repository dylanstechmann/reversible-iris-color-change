#!/usr/bin/env python3
"""Independent offline verifier for the Wave 12 fail-closed docking dossier."""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import re
import shlex
from pathlib import Path
from typing import Any

from rdkit import Chem

REPO_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_DOSSIER = REPO_ROOT / "analysis" / "bace-verubecestat-redocking-run-2026-12-15"
SOURCE = REPO_ROOT / "analysis" / "bace-pair-readiness-run-2026-12-15"
BASE_COMMIT = "2bdbf2f3a0036b13d4ad35f5271b355325e8a868"
BRANCH = "wave12-verubecestat-redocking-2026-12-15"  # SECRETS-GUARD-IGNORE: public wave branch label
INCHIKEY = "YHYKUSGACIYRML-KRWDZBQOSA-N"  # SECRETS-GUARD-IGNORE: public CCD isomeric InChIKey
SEEDS = [20261215, 20261216, 20261217, 20261218]
EXPECTED_FILE_SET_SHA256 = "9ed64a0407f2154e673093095c501091df4288072c515af76c1c6e58a8b108de"
EXPECTED_DIRECTORY_SET_SHA256 = "d21f376df237c654b1892570ff00cdeb49391c14b8b8b089a2ca67bd0309cd11"
HEX64 = re.compile(r"^[0-9a-f]{64}$")
TARGETS = {
    "7D2V": {"target": "BACE1", "entity": "4", "ligand_resseq": "506", "asps": [32, 228], "flap": list(range(67, 78)), "raw_sha256": "2ae0b06b2f2f787eb5e6e1c1daea7b858e239c47c68c5179e345d6b17ae9735c", "pose_sha256": "ff026450faa07cba75e3541347a2061e70ca757ec009939c1e5ed33dee3dc946", "coordinate_sha256": "ccb76b72647a403120a8f5ed3266d7599ad3588bdbeef8da36557e7848cdbd88"},
    "7D5B": {"target": "BACE2", "entity": "3", "ligand_resseq": "401", "asps": [48, 241], "flap": list(range(83, 94)), "raw_sha256": "0e65b557e095a3b19adcee48d97f87897c329ea953090bcba555d30331098f6f", "pose_sha256": "43670fc866441d40e64bc415c68ebfb4837d641dedd8c2b23652b537115dc037", "coordinate_sha256": "448c9e6ab823bd38d022e1440ad9656b7440a7fabc712bb4e00d3c314ef1a4e0"},
}
HEAVY = {
    "ALA": {"N", "CA", "C", "O", "CB"}, "ARG": {"N", "CA", "C", "O", "CB", "CG", "CD", "NE", "CZ", "NH1", "NH2"},
    "ASN": {"N", "CA", "C", "O", "CB", "CG", "OD1", "ND2"}, "ASP": {"N", "CA", "C", "O", "CB", "CG", "OD1", "OD2"},
    "CYS": {"N", "CA", "C", "O", "CB", "SG"}, "GLN": {"N", "CA", "C", "O", "CB", "CG", "CD", "OE1", "NE2"},
    "GLU": {"N", "CA", "C", "O", "CB", "CG", "CD", "OE1", "OE2"}, "GLY": {"N", "CA", "C", "O"},
    "HIS": {"N", "CA", "C", "O", "CB", "CG", "ND1", "CD2", "CE1", "NE2"}, "ILE": {"N", "CA", "C", "O", "CB", "CG1", "CG2", "CD1"},
    "LEU": {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2"}, "LYS": {"N", "CA", "C", "O", "CB", "CG", "CD", "CE", "NZ"},
    "MET": {"N", "CA", "C", "O", "CB", "CG", "SD", "CE"}, "PHE": {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ"},
    "PRO": {"N", "CA", "C", "O", "CB", "CG", "CD"}, "SER": {"N", "CA", "C", "O", "CB", "OG"},
    "THR": {"N", "CA", "C", "O", "CB", "OG1", "CG2"}, "TRP": {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "NE1", "CE2", "CE3", "CZ2", "CZ3", "CH2"},
    "TYR": {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ", "OH"}, "VAL": {"N", "CA", "C", "O", "CB", "CG1", "CG2"},
}
SOURCE_SCRIPTS = {"analysis/run_bace_verubecestat_redocking.py", "analysis/verify_bace_verubecestat_redocking.py", "analysis/test_bace_verubecestat_redocking.py"}


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def _pairs(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"duplicate JSON key: {key}")
        result[key] = value
    return result


def _constant(token):
    raise ValueError(f"non-finite JSON constant: {token}")


def load_strict(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=_pairs, parse_constant=_constant)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def text_sha(text: str) -> str:
    return hashlib.sha256(text.encode()).hexdigest()


def meta(path: Path) -> dict[str, Any]:
    return {"bytes": path.stat().st_size, "sha256": sha(path)}


def valid_hash(value: Any) -> bool:
    return isinstance(value, str) and HEX64.fullmatch(value) is not None


def loop_rows(text: str, category: str) -> list[dict[str, str]]:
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


def altloc(value: str | None) -> str:
    return "" if value in {None, "", ".", "?"} else value


def atoms_for(pdb: str) -> tuple[list[dict[str, Any]], list[str]]:
    text = (SOURCE / "raw" / "structures" / f"{pdb}.cif").read_text(encoding="utf-8")
    atoms = []
    for row in loop_rows(text, "atom_site"):
        if row.get("pdbx_PDB_model_num", "1") != "1":
            continue
        atoms.append({"chain": row["auth_asym_id"], "resname": row["auth_comp_id"], "resseq": row["auth_seq_id"], "atom": row["auth_atom_id"], "element": row["type_symbol"].upper(), "altloc": altloc(row.get("label_alt_id")), "occupancy": float(row["occupancy"]), "xyz": [float(row["Cartn_x"]), float(row["Cartn_y"]), float(row["Cartn_z"])], "entity_id": row.get("label_entity_id", ""), "group": row.get("group_PDB", "")})
    missing = sorted({f"{row.get('auth_comp_id', row.get('label_comp_id'))}:{row.get('auth_seq_id', row.get('label_seq_id'))}" for row in loop_rows(text, "pdbx_unobs_or_zero_occ_residues") if row.get("auth_asym_id") == "A" or row.get("label_asym_id") == "A"})
    return atoms, missing


def distance(a: list[float], b: list[float]) -> float:
    return math.sqrt(sum((x - y) ** 2 for x, y in zip(a, b)))


def native_ligand(atoms: list[dict[str, Any]], pdb: str) -> list[dict[str, Any]]:
    spec = TARGETS[pdb]
    ligand = [a for a in atoms if a["chain"] == "A" and a["resname"] == "66F" and a["resseq"] == spec["ligand_resseq"] and a["entity_id"] == spec["entity"] and a["group"] == "HETATM"]
    require(len(ligand) == 28 and not any(a["altloc"] for a in ligand) and all(a["occupancy"] == 1.0 for a in ligand), f"{pdb}: native ligand selection drift")
    return ligand


def coordinate_digest(atoms: list[dict[str, Any]]) -> str:
    canonical = [{"atom": a["atom"], "element": a["element"], "xyz": a["xyz"]} for a in atoms]
    return text_sha(json.dumps(sorted(canonical, key=lambda item: item["atom"]), separators=(",", ":")))


def chosen(atoms: list[dict[str, Any]]) -> list[dict[str, Any]]:
    return [a for a in atoms if a["chain"] == "A" and a["resname"] in HEAVY and a["altloc"] in {"", "A"}]


def compare_atom_pair_lists(actual: list[dict[str, Any]], expected: list[dict[str, Any]], native: bool) -> None:
    require(len(actual) == len(expected), "native contact count drift/truncation")
    distance_key = "distance_angstrom" if native else "native_distance_angstrom"
    for left, right in zip(actual, expected):
        require(left["receptor"] == right["receptor"] and left["ligand_atom"] == right["ligand_atom"], "native contact atom/residue mapping drift")
        require(math.isfinite(left[distance_key]) and abs(left[distance_key] - right[distance_key]) < 1e-9, "native contact distance drift")
        if not native:
            require(left["recovery_cutoff_angstrom"] == 4.0, "catalytic contact recovery cutoff drift")


def expected_contacts(atoms: list[dict[str, Any]], pdb: str) -> tuple[list[dict[str, Any]], list[dict[str, Any]], set[tuple[str, str]]]:
    ligand = native_ligand(atoms, pdb)
    target = [a for a in atoms if a["chain"] == "A" and a["resname"] in HEAVY]
    selected = chosen(atoms)
    contacts = []
    contact_keys = set()
    for key in sorted({(a["resname"], a["resseq"]) for a in target}):
        pairs = []
        for receptor in [a for a in selected if (a["resname"], a["resseq"]) == key and a["element"] != "H"]:
            for ligand_atom in ligand:
                d = distance(receptor["xyz"], ligand_atom["xyz"])
                if d <= 4.5:
                    pairs.append({"receptor": {k: receptor[k] for k in ["chain", "resname", "resseq", "atom", "altloc"]}, "ligand_atom": ligand_atom["atom"], "distance_angstrom": d})
        if pairs:
            contact_keys.add(key)
            contacts.extend(sorted(pairs, key=lambda p: (p["receptor"]["resseq"], p["receptor"]["atom"], p["ligand_atom"])))
    catalytic = []
    for asp in TARGETS[pdb]["asps"]:
        for receptor in [a for a in selected if a["resname"] == "ASP" and a["resseq"] == str(asp) and a["atom"] in {"OD1", "OD2"}]:
            for ligand_atom in ligand:
                d = distance(receptor["xyz"], ligand_atom["xyz"])
                if ligand_atom["atom"] in {"N8", "N9"} and d <= 4.0:
                    catalytic.append({"receptor": {k: receptor[k] for k in ["chain", "resname", "resseq", "atom", "altloc"]}, "ligand_atom": ligand_atom["atom"], "native_distance_angstrom": d, "recovery_cutoff_angstrom": 4.0})
    catalytic.sort(key=lambda p: (p["receptor"]["resseq"], p["receptor"]["atom"], p["ligand_atom"]))
    require(len(catalytic) >= 4 and len({(p["receptor"]["resseq"], p["receptor"]["atom"]) for p in catalytic}) == 4, f"{pdb}: catalytic reference coverage drift")
    return contacts, catalytic, contact_keys


def expected_unresolved(atoms: list[dict[str, Any]], pdb: str, contact_keys: set[tuple[str, str]]) -> list[dict[str, Any]]:
    spec = TARGETS[pdb]
    target = [a for a in atoms if a["chain"] == "A" and a["resname"] in HEAVY]
    selected = chosen(atoms)
    required = set(contact_keys) | {("ASP", str(n)) for n in spec["asps"]} | {(a["resname"], a["resseq"]) for a in target if a["resseq"].isdigit() and int(a["resseq"]) in spec["flap"]}
    unresolved = []
    for resname, resseq in sorted(required):
        observed = {a["atom"] for a in selected if a["resname"] == resname and a["resseq"] == resseq and a["element"] != "H"}
        missing = sorted(HEAVY[resname] - observed)
        if missing:
            unresolved.append({"chain": "A", "resname": resname, "resseq": resseq, "missing_heavy_atoms": missing, "role": "catalytic" if resname == "ASP" and resseq.isdigit() and int(resseq) in spec["asps"] else "flap" if resseq.isdigit() and int(resseq) in spec["flap"] else "native_contact"})
    return unresolved


def expected_waters(atoms: list[dict[str, Any]], pdb: str) -> list[dict[str, Any]]:
    ligand = native_ligand(atoms, pdb)
    rows = []
    for water in [a for a in atoms if a["chain"] == "A" and a["resname"] == "HOH" and a["atom"] == "O"]:
        d = min(distance(water["xyz"], ligand_atom["xyz"]) for ligand_atom in ligand)
        rows.append({"chain": "A", "resname": "HOH", "resseq": water["resseq"], "native_ligand_min_distance_angstrom": d, "retention_variant": "retained", "displacement_variant": "displaced" if d <= 5.0 else "retained"})
    return sorted(rows, key=lambda row: int(row["resseq"]))


def expected_protonation(pdb: str) -> list[dict[str, Any]]:
    first, second = TARGETS[pdb]["asps"]
    rows = [{"variant": "deprotonated_reference", "protonated": [], "deprotonated": [f"ASP A {first}", f"ASP A {second}"]}]
    for residue in [first, second]:
        other = second if residue == first else first
        for oxygen in ["OD1", "OD2"]:
            rows.append({"variant": f"ASP_{residue}_{oxygen}_monoprotonated", "protonated": [f"ASP A {residue} {oxygen}"], "deprotonated": [f"ASP A {other}"]})
    return rows


def assert_close_list(actual: list[float], expected: list[float], message: str) -> None:
    require(len(actual) == len(expected) and all(math.isfinite(a) and abs(a - e) < 1e-9 for a, e in zip(actual, expected)), message)


def verify_dossier(dossier: Path = DEFAULT_DOSSIER, repo_root: Path = REPO_ROOT, expected_receipt_sha256: str | None = None) -> dict[str, Any]:
    dossier = dossier.resolve()
    receipt_path = dossier / "receipt.json"
    receipt_sha = sha(receipt_path)
    if expected_receipt_sha256 is not None:
        require(valid_hash(expected_receipt_sha256), "expected receipt SHA-256 must be 64 lowercase hexadecimal characters")
        require(receipt_sha == expected_receipt_sha256, "receipt SHA-256 mismatch")
    receipt = load_strict(receipt_path)
    require(receipt.get("schema") == "reversible-iris-color-change/bace-verubecestat-redocking-receipt/1", "receipt schema drift")
    require(receipt.get("base_commit") == BASE_COMMIT and receipt.get("branch") == BRANCH, "base/branch drift")
    require(receipt.get("status") == "blocked_before_docking" and receipt.get("docking_executed") is False and receipt.get("run_count") == 0 and receipt.get("planned_run_count") == 80, "receipt execution/count drift")
    require(receipt.get("acceptance_passed") is False and receipt.get("candidate_promotion_allowed") is False and receipt.get("mechanism_pair_docking_allowed") is False, "unsupported acceptance/promotion claim")
    require(receipt.get("unified_wave_accounting") == {"additive_structural_redocking_receipt": True, "included_in_unified_numerical_wave_count": False, "existing_unified_counts_expected": {"runs": 14, "outputs": 85, "tracked_input_pins": 21}, "unified_wave_receipt_counts_modified": False}, "unified 14/85/21 additive accounting drift")
    expected_claims = {"docking_score_claim", "rmsd_claim", "affinity_claim", "bace_selectivity_claim", "pmel_claim", "pigmentation_claim", "iris_claim", "safety_claim", "oral_activity_claim", "dose_or_regimen_claim", "human_or_animal_use_claim", "clinical_claim", "owner_approved_rmsd_threshold"}
    require(set(receipt.get("claim_flags", {})) == expected_claims and not any(receipt["claim_flags"].values()), "claim flags must all be false")
    actual_files = {p.relative_to(dossier).as_posix() for p in dossier.rglob("*") if p.is_file() and p.name != "receipt.json"}
    actual_dirs = {p.relative_to(dossier).as_posix() for p in dossier.rglob("*") if p.is_dir()}
    require(text_sha("\n".join(sorted(actual_files))) == EXPECTED_FILE_SET_SHA256, "verifier-owned exact file-set digest drift")
    require(text_sha("\n".join(sorted(actual_dirs))) == EXPECTED_DIRECTORY_SET_SHA256, "verifier-owned exact directory-set digest drift")
    require(receipt.get("expected_file_inventory") == sorted(actual_files), "expected file/path inventory drift")
    outputs = receipt.get("outputs")
    require(isinstance(outputs, dict) and set(outputs) == actual_files, "receipt outputs do not match exact dossier files")
    for relative, expected in outputs.items():
        require(relative and not relative.startswith("/") and ".." not in Path(relative).parts, f"invalid output path: {relative}")
        path = (dossier / relative).resolve()
        require(path.is_relative_to(dossier) and path.is_file() and path.stat().st_size > 0, f"missing/empty output: {relative}")
        require(expected == meta(path), f"output bytes/SHA256 drift: {relative}")
    for path in dossier.rglob("*.json"):
        load_strict(path)
    sources = receipt.get("analysis_sources")
    require(isinstance(sources, dict) and set(sources) == SOURCE_SCRIPTS, "analysis source set drift")
    for relative, digest in sources.items():
        path = (repo_root / relative).resolve()
        require(path.is_file() and valid_hash(digest) and sha(path) == digest, f"analysis source hash drift: {relative}")

    environment = load_strict(dossier / "provenance" / "environment.json")
    require(environment["primary_tools"] == {"AutoDock Vina": "1.2.7", "Meeko": "0.8.0", "RDKit": "2026.09.3", "PDB2PQR": "3.8.0", "Gemmi": "0.7.5", "ProDy": "2.6.1", "SciPy": "1.18.1"}, "primary tool version drift")
    require(environment["docking_engine_executed"] is False and environment["network_credentials_used"] is False and environment["global_services_installed"] is False, "environment execution/service claims drift")
    package_versions = {row["name"].lower(): row["version"] for row in environment["installed_packages"]}
    for name, version in {"vina": "1.2.7", "meeko": "0.8.0", "rdkit": "2026.9.3", "pdb2pqr": "3.8.0", "gemmi": "0.7.5", "prody": "2.6.1", "scipy": "1.18.1"}.items():
        require(package_versions.get(name) == version, f"installed package pin missing/drift: {name}")
    wheels = load_strict(dossier / "provenance" / "tool-wheel-hashes.json")["wheels"]
    require(len(wheels) == 7 and {row["filename"].split("-")[0] for row in wheels} == {"vina", "meeko", "rdkit", "gemmi", "pdb2pqr", "prody", "scipy"}, "primary wheel hash inventory drift")
    require(all(type(row["bytes"]) is int and row["bytes"] > 0 and valid_hash(row["sha256"]) for row in wheels), "invalid wheel hash record")
    for required_log in ["tool-install-unpinned.log", "rdkit-install-unpinned.log", "receptor-dependencies-install-unpinned.log", "pdb2pqr-install-unpinned.log", "pinned-wheel-download.log", "vina-python-api.txt", "mk_prepare_receptor-help.txt", "mk_prepare_ligand-help.txt", "mk_export-help.txt"]:
        text = (dossier / "provenance" / required_log).read_text(encoding="utf-8")
        require(len(text) > 20, f"truncated tool provenance: {required_log}")
    require("(sf_name='vina', cpu=0, seed=0" in (dossier / "provenance" / "vina-python-api.txt").read_text(), "Vina CPU/seed interface evidence missing")

    manifest = load_strict(dossier / "run_manifest.json")
    require(manifest["schema"] == "reversible-iris-color-change/bace-verubecestat-redocking-manifest/1" and manifest["base_commit"] == BASE_COMMIT and manifest["branch"] == BRANCH, "manifest identity drift")
    require(manifest["scope"] == {"ligand_name": "verubecestat", "ccd_id": "66F", "isomeric_inchikey": INCHIKEY, "targets": {"BACE1": "7D2V", "BACE2": "7D5B"}, "other_ligands_docked": False, "candidate_promotion_allowed": False}, "manifest scope drift")
    require(manifest["status"] == "blocked_before_docking" and manifest["docking_executed"] is False and [manifest[k] for k in ["run_count", "completed_run_count", "failed_run_count", "retained_mode_count"]] == [0, 0, 0, 0], "unsupported docking execution/result counts")
    require(manifest["planned_run_count"] == 80 and len(manifest["planned_runs"]) == 80, "planned run matrix count drift")
    expected_settings = {"seeds": SEEDS, "exhaustiveness": 32, "num_modes": 40, "cpu_per_run": 1, "min_rmsd": 1.0, "energy_range_angstrom_note": "Vina energy_range is kcal/mol, not an RMSD setting; default 3.0 would be used only if execution were eligible", "all_modes_retained_required": True}
    require(manifest["settings"] == expected_settings, "seeds/settings/all-mode contract drift")
    expected_runs = []
    for pdb in TARGETS:
        for protonation in expected_protonation(pdb):
            for water in ["deposited_water_retention", "target_defined_displacement_sensitivity"]:
                for seed in SEEDS:
                    expected_runs.append({"pdb_id": pdb, "target": TARGETS[pdb]["target"], "protonation_variant": protonation["variant"], "water_variant": water, "seed": seed, "status": "not_run_preparation_gate_failed"})
    require(manifest["planned_runs"] == expected_runs, "planned target/protonation/water/seed matrix drift")
    require(manifest["rmsd"] == {"computed": False, "values": [], "reference_substitution_allowed": False, "alignment_allowed": False}, "RMSD/reference/alignment claim drift")
    require(manifest["results"] == {"scores": [], "contacts_recovered": [], "passing_modes": []}, "fabricated scores/contacts/passing modes")
    require(manifest["acceptance"]["owner_approved"] is False and manifest["acceptance"]["passed"] is False and manifest["next_scope_permitted"] is False, "acceptance/stop-rule drift")
    no_runs = load_strict(dossier / "raw_outputs" / "no_docking_runs.json")
    require(no_runs["docking_executed"] is False and no_runs["run_count"] == 0 and no_runs["modes"] == no_runs["scores"] == no_runs["rmsd_values"] == [], "raw no-run declaration drift")

    native = load_strict(dossier / "native_contacts.json")
    boxes = load_strict(dossier / "box_definitions.json")
    receptor = load_strict(dossier / "receptor_preparation.json")
    ligand_records = load_strict(dossier / "ligand_preparation.json")
    blockers = load_strict(dossier / "blockers.json")
    require(blockers["acceptance_passed"] is False, "blocker dossier acceptance drift")
    for pdb, spec in TARGETS.items():
        raw_path = SOURCE / "raw" / "structures" / f"{pdb}.cif"
        pose_path = SOURCE / "reference-poses" / f"{pdb}_66F.sdf"
        require(sha(raw_path) == spec["raw_sha256"] and sha(pose_path) == spec["pose_sha256"], f"{pdb}: source frame/hash drift")
        atoms, missing_residues = atoms_for(pdb)
        ligand = native_ligand(atoms, pdb)
        require(coordinate_digest(ligand) == spec["coordinate_sha256"], f"{pdb}: native coordinate digest drift")
        pose = Chem.MolFromMolFile(str(pose_path), removeHs=False, sanitize=True)
        require(pose is not None and pose.GetNumConformers() == 1 and pose.GetNumAtoms() == 28 and Chem.MolToInchiKey(pose) == INCHIKEY, f"{pdb}: reference identity/conformer drift")
        for index, atom in enumerate(ligand):
            xyz = list(pose.GetConformer().GetAtomPosition(index))
            assert_close_list(xyz, atom["xyz"], f"{pdb}: reference frame substitution/drift")
        require(receipt["structure_identity_pins"][pdb] == {"raw_mmcif_sha256": spec["raw_sha256"], "reference_pose_sha256": spec["pose_sha256"], "native_coordinate_sha256": spec["coordinate_sha256"]}, f"{pdb}: receipt identity pins drift")
        contacts, catalytic, contact_keys = expected_contacts(atoms, pdb)
        require(native["targets"][pdb]["native_coordinate_sha256"] == spec["coordinate_sha256"] and native["targets"][pdb]["contact_definition_cutoff_angstrom"] == 4.5, f"{pdb}: contact reference/cutoff drift")
        compare_atom_pair_lists(native["targets"][pdb]["native_contacts"], contacts, True)
        compare_atom_pair_lists(native["targets"][pdb]["required_catalytic_contacts"], catalytic, False)
        rmsd = native["targets"][pdb]["rmsd_contract"]
        require(rmsd["maximum_angstrom"] == 2.0 and rmsd["alignment_allowed"] is False and rmsd["affinity_score_is_pose_validation"] is False and rmsd["reference_coordinate_sha256"] == spec["coordinate_sha256"], f"{pdb}: RMSD/reference contract drift")
        require(rmsd["reference_sdf"] == f"analysis/bace-pair-readiness-run-2026-12-15/reference-poses/{pdb}_66F.sdf", f"{pdb}: RMSD reference substitution")
        center = [sum(a["xyz"][axis] for a in ligand) / 28 for axis in range(3)]
        require(boxes["equivalent_rule"] is True and boxes["targets"][pdb]["size_angstrom"] == [26.0, 26.0, 26.0] and boxes["targets"][pdb]["native_coordinate_sha256"] == spec["coordinate_sha256"], f"{pdb}: box size/reference drift")
        assert_close_list(boxes["targets"][pdb]["center_angstrom"], center, f"{pdb}: box center drift")
        record = receptor["targets"][pdb]
        require(record["target"] == spec["target"] and record["chain"] == "A" and record["raw_mmcif_sha256"] == spec["raw_sha256"], f"{pdb}: receptor identity/frame drift")
        require(record["missing_residues_from_deposit"] == missing_residues, f"{pdb}: missing-residue audit drift")
        unresolved = expected_unresolved(atoms, pdb, contact_keys)
        require(record["required_residue_audit"]["unresolved"] == unresolved and unresolved, f"{pdb}: unresolved catalytic/flap/contact audit drift")
        require(record["protonation_variants"] == expected_protonation(pdb), f"{pdb}: catalytic protonation variant drift")
        waters = expected_waters(atoms, pdb)
        require(record["waters"] == waters, f"{pdb}: water identities/distances/variants drift")
        require(record["water_summary"] == {"chain_A_total": len(waters), "retention_variant_retained": len(waters), "displacement_variant_displaced": sum(w["displacement_variant"] == "displaced" for w in waters), "displacement_cutoff_angstrom": 5.0}, f"{pdb}: water summary drift")
        retention, displacement = record["water_variants"]
        require(retention["retained_water_ids"] == [w["resseq"] for w in waters] and retention["displaced_water_ids"] == [], f"{pdb}: deposited-water retention IDs drift")
        require(displacement["displaced_water_ids"] == [w["resseq"] for w in waters if w["displacement_variant"] == "displaced"] and displacement["retained_water_ids"] == [w["resseq"] for w in waters if w["displacement_variant"] == "retained"], f"{pdb}: water displacement IDs drift")
        require(record["accepted_receptor_pdbqt"] is None and record["docking_run_count"] == 0, f"{pdb}: unsupported receptor/docking readiness")
        if pdb == "7D5B":
            require(record["xaperone_audit"]["present"] is True and record["xaperone_audit"]["chain"] == "D" and record["xaperone_audit"]["polymer_residue_count"] == 112 and record["xaperone_audit"]["chain_D_water_count"] == 180, "7D5B Xaperone/target-only audit drift")
        else:
            require(record["xaperone_audit"]["present"] is False, "7D2V unexpected Xaperone")
        ligand_record = ligand_records["targets"][pdb]
        require(ligand_record["isomeric_inchikey"] == INCHIKEY and ligand_record["input_conformer_count"] == 1 and ligand_record["native_coordinate_sha256"] == spec["coordinate_sha256"] and ligand_record["status"] == "prepared_not_docked", f"{pdb}: ligand identity/conformer/status drift")
        require(ligand_record["source_sdf_sha256"] == spec["pose_sha256"] and ligand_record["heavy_atom_coordinates_preserved"] and ligand_record["coordinate_frame_preserved"] and ligand_record["pdbqt_native_heavy_coordinates_present"], f"{pdb}: ligand coordinate preservation claim drift")
        hydrogenated = Chem.MolFromMolFile(str(dossier / ligand_record["hydrogenated_sdf"]), removeHs=False, sanitize=True)
        require(hydrogenated is not None and hydrogenated.GetNumConformers() == 1 and Chem.MolToInchiKey(Chem.RemoveHs(hydrogenated)) == INCHIKEY, f"{pdb}: hydrogenated ligand identity/conformer drift")
        for index, atom in enumerate(ligand):
            assert_close_list(list(hydrogenated.GetConformer().GetAtomPosition(index)), atom["xyz"], f"{pdb}: hydrogenation moved native heavy atoms")
        pdbqt = dossier / ligand_record["pdbqt"]
        pdbqt_xyz = [[float(line[30:38]), float(line[38:46]), float(line[46:54])] for line in pdbqt.read_text().splitlines() if line.startswith(("ATOM", "HETATM"))]
        require(pdbqt_xyz and "MODEL" not in pdbqt.read_text(), f"{pdb}: PDBQT is not a single native input")
        for atom in ligand:
            require(any(distance(atom["xyz"], xyz) < 1e-4 for xyz in pdbqt_xyz), f"{pdb}: PDBQT native heavy coordinate missing")
        require("RETURN_CODE: 0" in (dossier / ligand_record["log"]).read_text(), f"{pdb}: ligand preparation success log missing")

    unresolved_blockers = [b for b in blockers["blockers"] if b["code"] == "UNRESOLVED_REQUIRED_DEPOSITED_HEAVY_ATOMS"]
    expected_blockers = [receptor["targets"][pdb]["required_residue_audit"]["unresolved"] for pdb in TARGETS]
    expected_blockers = [item for group in expected_blockers for item in group]
    require(len(unresolved_blockers) == len(expected_blockers) == 4, "blocker inventory drift")
    diagnostic = receptor["targets"]["7D2V"]["diagnostic_attempt"]
    require(diagnostic["accepted_for_docking"] is False and diagnostic["receptor_pdbqt_created"] is False and diagnostic["docking_attempted_with_this_receptor"] is False and diagnostic["tool_added_heavy_atom_count"] == 53, "diagnostic receptor incorrectly accepted")
    require([r["atom"] for r in diagnostic["tool_added_heavy_atoms"] if r["resname"] == "GLN" and r["resseq"] == "73"] == ["CB", "CG", "CD", "OE1", "NE2"], "GLN73 modelled-repair evidence drift")
    diagnostic_log = (dossier / diagnostic["log"]).read_text()
    require("Added atom CB to residue GLN A 73" in diagnostic_log and "RETURN_CODE: 0" in diagnostic_log, "diagnostic repair log missing/truncated")
    require(receptor["targets"]["7D5B"]["diagnostic_attempt"] is None, "BACE2 diagnostic should not be advanced after gate failure")
    report = (dossier / "VERUBECESTAT_REDOCKING.md").read_text()
    for phrase in ["Actual Vina docking runs: 0", "GLN A73", "ARG A28", "LYS A86", "GLN A89", "0 were executed", "No RMSD", "no candidate was promoted", "Xaperone", "80"]:
        require(phrase in report, f"report blocker/claim boundary missing: {phrase}")
    return {"ok": True, "receipt_sha256": receipt_sha, "status": "blocked_before_docking", "docking_executed": False, "planned_runs": 80, "actual_runs": 0, "native_targets_verified": 2, "blockers_verified": len(blockers["blockers"]), "files_verified": len(outputs) + 1, "candidate_promotion_allowed": False}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dossier", type=Path, default=DEFAULT_DOSSIER)
    parser.add_argument("--receipt-sha256")
    parser.add_argument("--json", action="store_true")
    args = parser.parse_args()
    result = verify_dossier(args.dossier, expected_receipt_sha256=args.receipt_sha256)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
