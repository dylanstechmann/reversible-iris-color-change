#!/usr/bin/env python3
"""Strict standalone verifier for the additive ESMFold2 BACE hypotheses dossier.

Never imports the generator. It verifies immutable raw-evidence pins, reparses
all five preserved coordinate CIFs (four validated successes plus the retained
complete-but-unvalidated failure), recomputes receptor sequence/atom inventory,
ligand 66F inherited-CCD topology/chirality (RDKit InChIKey when available),
O11/O12-symmetry primary and same-name auxiliary structural metrics, native
contact recovery, cross-seed spreads, ligand-conformer leakage, geometry
outliers/denominators, failure retention, unobserved terminal ranges,
directional ipTM, preflight correction, no-clobber reproduction and claim
boundaries, and requires an external receipt SHA-256 on the CLI.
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
import time
from pathlib import Path
from typing import Any

import numpy as np

REPO_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_RAW = REPO_ROOT / "analysis" / "bace-esmfold2-hypotheses-raw-2026-12-17"
DEFAULT_DOSSIER = REPO_ROOT / "analysis" / "bace-esmfold2-hypotheses-run-2026-12-17"
WORKFLOW = ".github/workflows/bace-esmfold2-hypotheses.yml"
BASE_COMMIT = "ad691a189db3b41de5e232889cb6ba9983837065"
BRANCH = "wave15-expanded-donor-modeling-2026-12-16"
PACKET = "bace-esmfold2-hypotheses-2026-12-17"
STATUS = "ESMFOLD2_PARTIAL_HYPOTHESES_NO_ELIGIBLE_STATES"
DATE = "2026-12-17"
EXTERNAL_ROOT = "/tmp/bace-esmfold2-bace-run-2026-12-17"
EXTERNAL_PROVISION_ROOT = "/tmp/bace-esmfold2-provision-2026-12-17"
EXPECTED_RUN_RECEIPT_SHA256 = "b6884fe83d0613bd677e8f64961e2a57165b4dc48e4468054f697ba813837120"
EXPECTED_PROVISION_RECEIPT_SHA256 = "b63bce8d704eead6cb7b96325e92eb111202c1d81b7073400db31d64e90da9ac"
EXPECTED_SOURCE_COMMIT = "0e49787c701f63416d39b0007a2ee4269e740620"
EXPECTED_WEIGHTS_REVISION = "af73f4eb996c88c0ffdfab1e20a7e7488fc53ec2"
EXPECTED_CCD_REVISION = "8f063b19d1884c0d6ab5906426b0a4134892bafb"
EXPECTED_CCD_SHA256 = "9ff44b1927c6b9198e38ffe0928706827a09a350c15530beeeabebfa88038fc5"
EXPECTED_ISOMERIC_INCHIKEY = "YHYKUSGACIYRML-KRWDZBQOSA-N"
EXPECTED_RUN_REPORT_SHA256 = "6b1aa468c9e2688bd9e55fba050e528f2e0289a7dca7d8062bdc0949e713e6bd"
EXPECTED_PROVISION_RECEIPT_MD_SHA256 = "19226202620719c5d2ac7639308b1730983553b4545550318133deed3acd20b6"
EXPECTED_INFERENCE_SETTINGS = {'builder': 'ESMFold2InputBuilder(ccd_cache=/tmp/bace-esmfold2-provision-2026-12-17/artifacts/ESMFold2-ccd)',
 'device': 'cpu',
 'dtype': 'torch.bfloat16',
 'fold_call': 'builder.fold(model, spi, num_loops=1, num_sampling_steps=20, num_diffusion_samples=1, seed=<slot_seed>, '
              'lm_dropout=0.0, complex_id=<slot_id>)',
 'include_embeddings': False,
 'lm_dropout': 0.0,
 'loader': 'transformers EsmFold2Model.from_pretrained(model_dir, device_map={"": "cpu"}, dtype=torch.bfloat16, '
           'low_cpu_mem_usage=True, local_files_only=True).eval() wrapped by official esm '
           'EsmFold2HFAdapter(hf_model).eval()',
 'max_inference_sigma': None,
 'msa_column_mask_rate': 0.1,
 'msa_max_depth': 1024,
 'noise_scale': None,
 'num_diffusion_samples': 1,
 'num_loops': 1,
 'num_sampling_steps': 20,
 'offline_env': {'HF_HOME': '/tmp/bace-esmfold2-bace-run-2026-12-17/cache/hf-home',
                 'HF_HUB_OFFLINE': '1',
                 'PYTHONDONTWRITEBYTECODE': '1',
                 'TRANSFORMERS_OFFLINE': '1'},
 'reduced_setting_note': 'Reduced relative to model defaults (num_loops=20, num_sampling_steps=200, 32 diffusion '
                         'samples) and model-card example (3 loops, 50 steps); fixed before BACE runs; preflight tiny '
                         'non-BACE tests found 1/10 steps gave broken local geometry while 20/50 steps gave 3.7-3.8 A '
                         'CA-CA distances; preflights are not BACE target hypotheses.',
 'software': 'provisioned /tmp/bace-esmfold2-provision-2026-12-17/env/esmfold2/bin/python (Python 3.12.16, torch '
             '2.11.0+cu130 CPU, transformers 5.16.1, esm 3.5.1)',
 'step_scale': None,
 'threads': {'MKL_NUM_THREADS': 16, 'OMP_NUM_THREADS': 16}}
EXPECTED_RESOURCE_LIMITS = {'hardware': 'Linux x86_64, 16 logical CPUs, 31 GiB RAM, 8 GiB swap, no NVIDIA GPU',
 'memory_termination': 'watchdog polls /proc/<pid>/status every 0.25 s; SIGTERM on anon RSS >26 GiB or VmRSS >34 GiB, '
                       'SIGKILL after 15 s grace; limit events retained as technical failures',
 'per_run_memory_limit_rss_anon_bytes': 27917287424,
 'per_run_memory_limit_total_rss_bytes': 36507222016,
 'per_run_wall_limit_seconds': 1800,
 'preflight_note': 'Load-only RssAnon=12.2 GiB with ~16 GiB reclaimable file-backed mmap pages; preflights excluded '
                   'from 6 BACE slots',
 'rlimit_as_bytes': 68719476736,
 'total_budget_policy': 'before launching a slot, if elapsed since first BACE launch >=10800 s, unrun slots marked '
                        'NOT_ATTEMPTED_TOTAL_BUDGET; no extrapolation',
 'total_evaluation_wall_budget_seconds': 10800,
 'wall_termination': 'SIGTERM at limit, SIGKILL after 30 s grace'}
EXPECTED_EXTERNAL_RECEIPT_PINS = {'contract': {'bytes': 12123,
              'path': '/tmp/bace-esmfold2-bace-run-2026-12-17/contract.json',
              'sha256': 'b876d99883a7639dcc115a572433ed3b874e6f7cb5d47206376fd55789d599fc'},
 'contract_md': {'bytes': 5598,
                 'path': '/tmp/bace-esmfold2-bace-run-2026-12-17/CONTRACT.md',
                 'sha256': 'df5f6aeeeb8420db32ed805839830285b33371d499efd8fb5ba11e05dc21b3e8'},
 'provisioning_receipt': {'bytes': 21970,
                          'path': '/tmp/bace-esmfold2-provision-2026-12-17/receipts/esmfold2-provisioning-receipt.json',
                          'sha256': 'b63bce8d704eead6cb7b96325e92eb111202c1d81b7073400db31d64e90da9ac'},
 'provisioning_receipt_md': {'bytes': 8597,
                             'path': '/tmp/bace-esmfold2-provision-2026-12-17/receipts/RECEIPT.md',
                             'sha256': '19226202620719c5d2ac7639308b1730983553b4545550318133deed3acd20b6'},
 'run_receipt': {'bytes': 1043848,
                 'path': '/tmp/bace-esmfold2-bace-run-2026-12-17/report/receipt.json',
                 'sha256': 'b6884fe83d0613bd677e8f64961e2a57165b4dc48e4468054f697ba813837120'},
 'run_report': {'bytes': 14990,
                'path': '/tmp/bace-esmfold2-bace-run-2026-12-17/report/REPORT.md',
                'sha256': '6b1aa468c9e2688bd9e55fba050e528f2e0289a7dca7d8062bdc0949e713e6bd'},
 'runs_index': {'bytes': 62211,
                'path': '/tmp/bace-esmfold2-bace-run-2026-12-17/runs-index.json',
                'sha256': '328b555c6b4b809afba5cc6278026ee272ca050e9d6e8f5dc1e47f03fde2089d'}}
EXPECTED_CONFIDENCE_NPZ_PATHS = {'failed_partial': {'7D2V_seed20261220': '/tmp/bace-esmfold2-bace-run-2026-12-17/runs/7D2V_seed20261220/confidence-arrays.npz'},
 'successful': {'7D2V_seed20261221': '/tmp/bace-esmfold2-bace-run-2026-12-17/runs/7D2V_seed20261221/confidence-arrays.npz',
                '7D5B_seed20261219': '/tmp/bace-esmfold2-bace-run-2026-12-17/runs/7D5B_seed20261219/confidence-arrays.npz',
                '7D5B_seed20261220': '/tmp/bace-esmfold2-bace-run-2026-12-17/runs/7D5B_seed20261220/confidence-arrays.npz',
                '7D5B_seed20261221': '/tmp/bace-esmfold2-bace-run-2026-12-17/runs/7D5B_seed20261221/confidence-arrays.npz'}}
EXPECTED_LIGAND_66F_RESTRAINT_PROFILE = {'7D2V_seed20261221': {'bond_outliers': 1,
                       'dihedral_outliers': 5,
                       'max_bond_deviation_angstrom': 0.11208547292370685,
                       'planarity_outliers': 0},
 '7D5B_seed20261219': {'bond_outliers': 0,
                       'dihedral_outliers': 0,
                       'max_bond_deviation_angstrom': 0.07941773961721599,
                       'planarity_outliers': 1},
 '7D5B_seed20261220': {'bond_outliers': 2,
                       'dihedral_outliers': 6,
                       'max_bond_deviation_angstrom': 0.11457443482130203,
                       'planarity_outliers': 1},
 '7D5B_seed20261221': {'bond_outliers': 1,
                       'dihedral_outliers': 6,
                       'max_bond_deviation_angstrom': 0.1397822867278551,
                       'planarity_outliers': 1}}
EXPECTED_5HU1_BOTH_CHAIN_RANGE = {"min": 0.08390554228672782, "max": 0.2110044065297028}
WAVE11 = "analysis/bace-pair-readiness-run-2026-12-15"
WAVE12 = "analysis/bace-verubecestat-redocking-run-2026-12-15"
WAVE13 = "analysis/bace-receptor-state-policy-run-2026-12-16"
WAVE14 = "analysis/bace-template-feasibility-run-2026-12-16"
EXPANDED_RAW = "analysis/bace-expanded-donor-raw-2026-12-16"
EXPANDED_RUN = "analysis/bace-expanded-donor-run-2026-12-16"
HUMAN_RAW = "analysis/bace-human-iris-expression-raw-2026-12-17"
HUMAN_RUN = "analysis/bace-human-iris-expression-run-2026-12-17"
EXPECTED_HISTORICAL = {
    "wave11": {"file_count": 203, "tree_sha256": "9d7ba9a30a2ad352303cc697260fed1ea346148ab54f8f4b847f8c73c0c9c913"},
    "wave12": {"file_count": 43, "tree_sha256": "d85345f9dcb16218aba04dc0763ec58ee8ab16db0f7fcd1263ae841c5f3a2843"},
    "wave13": {"file_count": 20, "tree_sha256": "b9637b5a7d992fc6fe394facc45674fedb531e72a6d01f7fd4d481718f95073c"},
    "wave14": {"file_count": 16, "tree_sha256": "4716777fab79a4ddca3b5fa58c8a175f5ee9d635d1134f31d37d6109b6afed29"},
    "expanded_donor_raw": {"file_count": 8, "tree_sha256": "ab916dd5899630591deb8a09ca30ba95437bf0e3423ffec7066d1130140a9679"},
    "expanded_donor_run": {"file_count": 13, "tree_sha256": "724ab8a5e669151f9722aa2261754f56e1a5bdc27d458e344d8519c17ae77ba3"},
    "human_iris_raw": {"file_count": 32, "tree_sha256": "2657c944ee2a0bdc6c23c085e48e49ffad9c89605d9aad7429aaef1e1e77afd1"},
    "human_iris_run": {"file_count": 3, "tree_sha256": "379a60f51785d32c6eff2af598aad98e440effe9ba6da5c3acd1656859b77722"},
}
EXPECTED_HISTORICAL_RECEIPTS = {
    "wave13": "c6c8476d725a6a58759f976311bcb72aec8d847411cc7889e7eb656ad9cad2fe",
    "wave14": "1dd55035fcc2039378de45c08c77f0bd65d803433b95e664e9b5a8240b2dc6c5",
    "expanded_donor": "5f747f44c789636ffbd2c8b930d38d6f1bdc9918ff0844413e4a67d052eabfd5",
    "human_iris": "95b357d190561deee7625a24cd004072c393445e6472ac3aa9521e94290e6432",
}
EXPECTED_REFERENCE_PINS = {
    "native_contact_inventory_sha256": "e920b4bc264bbbf6f0bd7c0cd40fd3ee920481ab60d794ea945ff9b2fb062433",
    "7D2V_native_contact_report_sha256": "ce8e2fd3cd701287c0ba513ea813a48e9dfba94561589aa1442fb7de2087ccdb",
    "7D5B_native_contact_report_sha256": "3a9640fadd53692c04955b7e01edaff00a658a0ac28c418f9299a46aaa18ff8a",
}
REFERENCE_PINS = EXPECTED_REFERENCE_PINS
EXPECTED_SLOTS = [
    ("7D2V_seed20261219", "7D2V", "BACE1", 20261219, "technical_failure", "wall_timeout", 1846.6197609740193, 17692979200, 28980887552),
    ("7D2V_seed20261220", "7D2V", "BACE1", 20261220, "technical_failure", "wall_timeout", 1804.0012880709837, 17242587136, 29032583168),
    ("7D2V_seed20261221", "7D2V", "BACE1", 20261221, "success", None, 1406.413504244003, 17588707328, 29146398720),
    ("7D5B_seed20261219", "7D5B", "BACE2", 20261219, "success", None, 1648.5116651920252, 17096634368, 28733710336),
    ("7D5B_seed20261220", "7D5B", "BACE2", 20261220, "success", None, 1197.8934856979758, 17454759936, 29059686400),
    ("7D5B_seed20261221", "7D5B", "BACE2", 20261221, "success", None, 1279.251741820015, 17174937600, 29076545536),
]
SUCCESS_SLOTS = [row[0] for row in EXPECTED_SLOTS if row[4] == "success"]
FAILED_SLOTS = [row[0] for row in EXPECTED_SLOTS if row[4] == "technical_failure"]
EXPECTED_CONFIDENCE_PINS = {
    "successful": {
        "7D2V_seed20261221": {"bytes": 21613973, "sha256": "dda8f22575a7829102be74b014d1f981d85162d5dfabb866786879ce786e839f"},
        "7D5B_seed20261219": {"bytes": 18583797, "sha256": "6a58aefee32d8ab493d6682d55a961ad08940b0e838b0a0de154a93edb817dc5"},
        "7D5B_seed20261220": {"bytes": 18582005, "sha256": "ff6218fb6c80006fc49412abb5016cfaca4d00b59d9977fd5094daac341b162a"},
        "7D5B_seed20261221": {"bytes": 18582463, "sha256": "4ea9fcd27846f9cf92d1d54d467097319b47b1bcd6dc253801ee93797e20c960"},
    },
    "failed_partial": {
        "7D2V_seed20261220": {"bytes": 14543006, "sha256": "1a90758fe7dbd69e4705f1c9de4a20fd9cb0a654b2e1d4c44491c86622cfe265"},
    },
}
EXPECTED_PARTIAL_ARTIFACTS = {
    "7D2V_seed20261219": {},
    "7D2V_seed20261220": {
        "confidence-arrays.npz": {"bytes": 14543006, "sha256": "1a90758fe7dbd69e4705f1c9de4a20fd9cb0a654b2e1d4c44491c86622cfe265"},
        "inference.json": {"bytes": 359, "sha256": "109bc4d1e652efa2bc63e0d399a1721a375d643d0097bd0ae41b82593b2e3f32"},
        "prediction.cif": {"bytes": 282103, "sha256": "5e2a73414f0c6bceba5be030b2091e8e2affff55640ac9458c63a8169b971e6c"},
    },
}
EXPECTED_CLAIM_FLAGS = {
    "esmfold2_structural_hypotheses_generated": True, "generated_hypothesis_count": 4,
    "planned_model_slot_count": 6, "successful_model_count": 4, "successful_validated_models": 4,
    "models_eligible_external_label": 4, "technical_failed_attempt_count": 2, "not_attempted_count": 0,
    "no_oom": True, "retries_performed": 0, "eligible_receptor_state_count": 0, "eligible_states": 0,
    "docking_eligible": False, "docking_ready_model_count": 0, "docking_run_count": 0,
    "candidate_promotion_count": 0, "candidate_promotion_allowed": False, "docking_executed": False,
    "native_redocking_gates_relaxed": False, "all_19_wave13_blockers_unresolved": True,
    "unresolved_donor_modeling_limitations_retained": True, "coordinate_cif_count": 5,
    "complete_but_unvalidated_coordinate_cif_count": 1, "confidence_is_not_accuracy": True,
    "static_structural_hypotheses_only": True, "no_affinity_claim": True, "no_dynamics_claim": True,
    "no_protonation_claim": True, "no_tautomer_claim": True, "no_selectivity_claim": True,
    "no_experimental_pose_confirmation": True, "o11_o12_primary_mapping": True,
    "same_name_ligand_auxiliary_only": True, "ligand_conformer_leakage_exposed": True,
    "chemistry_flags_inherited_ccd_graph_only": True, "neutral_ccd_protomer_only": True,
    "severe_geometry_remains_docking_blocker": True, "leakage_prone_not_blind_validation": True,
    "same_ligand_66f_homolog_leakage_prone": True, "blind_validation": False, "affinity": False,
    "dynamics": False, "protonation": False, "protonation_claim": False, "tautomer_claim": False,
    "selectivity": False, "experimental_pose_confirmation": False, "iris_efficacy": False,
    "safety": False, "reversibility": False, "pharmacokinetics": False, "clinical_readiness": False,
    "dose_or_regimen": False, "human_or_animal_use_recommendation": False,
}
CLAIM_BOUNDARY = (
    "Four static ESMFold2 BACE structural hypotheses and four successful validated models only "
    "(external models_eligible=4 label is not docking eligibility; docking_eligible=false, eligible_states=0, "
    "BACE1 has one successful seed, no model is docking-ready); confidence is not accuracy; both 7D2V and 7D5B "
    "and same-ligand 66F BACE homologs including 5HU1 predate the September 2021 ESMFold2.1 training cutoff and "
    "are leakage-prone, not blind validation; predicted 66F conformer matching CCD Model/5HU1 and native rather "
    "than the input Computed conformer is leakage-exposed evidence, not independent generation; chemistry flags "
    "prove expected atom-name pairs under the inherited CCD graph only, not independently perceived connectivity "
    "or bond orders, with neutral CCD protomer and no protonation or tautomer claim; severe geometry remains a "
    "docking blocker; five coordinate CIFs exist (four contract-successful validated plus one complete-but-unvalidated "
    "technical-failure CIF); no affinity, dynamics, protonation, selectivity, experimental pose confirmation, docking, "
    "eligible receptor state, candidate promotion, iris efficacy, safety, reversibility, pharmacokinetics or "
    "clinical-readiness claim; all 19 Wave13 blockers and unresolved donor/modeling limitations remain; "
    "native redocking gates are not relaxed."
)
RUN_FILES = [
    "BACE_ESMFOLD2_HYPOTHESES.md", "source_provenance.json", "slot_inventory.json",
    "model_validation.json", "historical_preservation.json", "independent_revalidation.json",
]
SOURCE_SCRIPTS = [
    "analysis/run_bace_esmfold2_hypotheses.py",
    "analysis/verify_bace_esmfold2_hypotheses.py",
    "analysis/test_bace_esmfold2_hypotheses.py",
]
RECEIPT_KEYS = {
    "schema", "packet", "date", "base_commit", "branch", "status", "external_run_root",
    "external_provision_root", "external_pins", "settings", "resource_limits", "seeds", "global_model_cap",
    "slots_reserved_or_consumed", "remaining_global_cap", "planned_model_slots", "successful_model_count",
    "successful_validated_models", "models_eligible_external_label", "models_eligible_meaning",
    "docking_eligible", "eligible_states", "docking_ready_model_count", "BACE1_successful_seed_count",
    "BACE2_successful_seed_count", "coordinate_cif_count", "contract_successful_coordinate_cif_count",
    "validated_coordinate_cif_count", "complete_but_unvalidated_coordinate_cif_count",
    "unvalidated_failed_slot_coordinate_cif", "technical_failed_attempt_count", "not_attempted_count",
    "no_oom", "oom_count", "retry_count", "retries_allowed", "attempts_per_slot", "generated_hypothesis_count",
    "eligible_receptor_state_count", "docking_run_count", "candidate_promotion_count", "candidate_promotion_allowed",
    "docking_executed", "native_redocking_gates_relaxed", "wave13_independent_structural_blocker_count",
    "wave13_blockers_resolved_count", "all_19_wave13_blockers_unresolved",
    "unresolved_donor_modeling_limitations_retained", "target_inputs", "unobserved_ranges", "training_leakage",
    "ligand_primary_symmetry", "ligand_conformer_leakage_ranges", "chemistry_caveat", "bond_outlier_summary",
    "directional_iptm", "preflight", "reporting_corrections", "alignment_frame", "confidence_interpretation",
    "slots", "failure_retention", "ranges", "cross_seed", "claim_flags", "claim_boundary",
    "unified_wave_accounting", "historical_preservation", "raw_tree", "raw_artifacts", "analysis_sources",
    "expected_file_inventory", "outputs",
}
THREE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G",
    "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S",
    "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}
ONE = {v: k for k, v in THREE.items()}
HEAVY = {
    "ALA": {"N", "CA", "C", "O", "CB"}, "ARG": {"N", "CA", "C", "O", "CB", "CG", "CD", "NE", "CZ", "NH1", "NH2"},
    "ASN": {"N", "CA", "C", "O", "CB", "CG", "OD1", "ND2"}, "ASP": {"N", "CA", "C", "O", "CB", "CG", "OD1", "OD2"},
    "CYS": {"N", "CA", "C", "O", "CB", "SG"}, "GLN": {"N", "CA", "C", "O", "CB", "CG", "CD", "OE1", "NE2"},
    "GLU": {"N", "CA", "C", "O", "CB", "CG", "CD", "OE1", "OE2"}, "GLY": {"N", "CA", "C", "O"},
    "HIS": {"N", "CA", "C", "O", "CB", "CG", "ND1", "CD2", "CE1", "NE2"},
    "ILE": {"N", "CA", "C", "O", "CB", "CG1", "CG2", "CD1"}, "LEU": {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2"},
    "LYS": {"N", "CA", "C", "O", "CB", "CG", "CD", "CE", "NZ"}, "MET": {"N", "CA", "C", "O", "CB", "CG", "SD", "CE"},
    "PHE": {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ"}, "PRO": {"N", "CA", "C", "O", "CB", "CG", "CD"},
    "SER": {"N", "CA", "C", "O", "CB", "OG"}, "THR": {"N", "CA", "C", "O", "CB", "OG1", "CG2"},
    "TRP": {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "NE1", "CE2", "CE3", "CZ2", "CZ3", "CH2"},
    "TYR": {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ", "OH"},
    "VAL": {"N", "CA", "C", "O", "CB", "CG1", "CG2"},
}
HEX64 = re.compile(r"^[0-9a-f]{64}$")
RAW_TREE = {'file_count': 59, 'tree_sha256': '2b58d166c687ce199890336b94e671d50a7b90b8e8b0d6374a82f422118cc92a'}
RAW_FILE_PINS = {'failures/7D2V_seed20261219/bounded-run.json': {'bytes': 1456, 'sha256': '727ef515e8e6d26e7fb000df6e379417151c78b0cdefd5069874b79dea465deb'}, 'failures/7D2V_seed20261219/run.log': {'bytes': 7288, 'sha256': '76d13df4db0f0875f7d3e626bf71c4d8d3773d9554859c6e988e395516077292'}, 'failures/7D2V_seed20261219/slot-status.json': {'bytes': 2005, 'sha256': 'f82d3b74399352503f8991cf8e8b83f6b5df304dc014d2de715e51f1b458b0fb'}, 'failures/7D2V_seed20261220/bounded-run.json': {'bytes': 1458, 'sha256': '28763d9debe305441830fb8b6f39a5734785b4dc73b61bd931298cf690c1f070'}, 'failures/7D2V_seed20261220/inference.json': {'bytes': 359, 'sha256': '109bc4d1e652efa2bc63e0d399a1721a375d643d0097bd0ae41b82593b2e3f32'}, 'failures/7D2V_seed20261220/prediction.cif': {'bytes': 282103, 'sha256': '5e2a73414f0c6bceba5be030b2091e8e2affff55640ac9458c63a8169b971e6c'}, 'failures/7D2V_seed20261220/run.log': {'bytes': 11312, 'sha256': 'a686fea7963d5f3c8d00a433263ab605e676e72b31cc74d847a74dc6f4c7fe4a'}, 'failures/7D2V_seed20261220/slot-status.json': {'bytes': 2007, 'sha256': '03f3af74c7a2ad69a0aca7c16b766d3bef5e6434019ede000ffef54d4144453e'}, 'inputs/66F_conformer_references.json': {'bytes': 15833, 'sha256': '440b1e60f2843f6108ab63bce7ded618522813881242afc164e3f1540eb3038d'}, 'inputs/66F_ideal.sdf': {'bytes': 3176, 'sha256': '4614289193213b63d06d31ccc99dfb17162622f5c3b27ea00b2e7208801fcd89'}, 'inputs/66F_stereo_check.json': {'bytes': 2339, 'sha256': '94f6ca4f74a3701011b9f4b008c6522ac7ae2dfefb315728b3934be8606393ba'}, 'inputs/7D2V.cif': {'bytes': 393421, 'sha256': '2ae0b06b2f2f787eb5e6e1c1daea7b858e239c47c68c5179e345d6b17ae9735c'}, 'inputs/7D2V_66F_reference.json': {'bytes': 4935, 'sha256': '94bb2707673801b032aaed94fb67c883447cec22537771a822584f30ec0a0f55'}, 'inputs/7D2V_66F_reference.sdf': {'bytes': 2447, 'sha256': 'ff026450faa07cba75e3541347a2061e70ca757ec009939c1e5ed33dee3dc946'}, 'inputs/7D5B.cif': {'bytes': 522054, 'sha256': '0e65b557e095a3b19adcee48d97f87897c329ea953090bcba555d30331098f6f'}, 'inputs/7D5B_66F_reference.json': {'bytes': 4973, 'sha256': '044c13e7b9824f8deb0217b3b2d683e4bf60b5e502a6d0bf7c04f2ca3d3f49bd'}, 'inputs/7D5B_66F_reference.sdf': {'bytes': 2447, 'sha256': '43670fc866441d40e64bc415c68ebfb4837d641dedd8c2b23652b537115dc037'}, 'inputs/targets.json': {'bytes': 8583, 'sha256': '3591b1f1e8651c7e6c0a46f5cc2f869eedfdd7ecfe05526bc14b6cafdec88090'}, 'predictions/7D2V_seed20261221/prediction.cif': {'bytes': 282103, 'sha256': 'b8bdf68abac70379d2b905fc4b5df0ca0718478c246c16126bc071a7c10644a3'}, 'predictions/7D5B_seed20261219/prediction.cif': {'bytes': 256597, 'sha256': '29ce77edc0fd34ee870c89b088b43e7ba9665d0471453c390a70e1b8facfcfad'}, 'predictions/7D5B_seed20261220/prediction.cif': {'bytes': 256597, 'sha256': 'b4a58c3a0fa6c9dab69eef4c1ceb5f0a0588a4079ea8b9674f99d4e5573c238c'}, 'predictions/7D5B_seed20261221/prediction.cif': {'bytes': 256597, 'sha256': '8294656072da2ada3b3535fadacdf944d9b7729b66c0d9eb6bb7a902c415b939'}, 'provenance/CONTRACT.md': {'bytes': 5598, 'sha256': 'df5f6aeeeb8420db32ed805839830285b33371d499efd8fb5ba11e05dc21b3e8'}, 'provenance/confidence_arrays.json': {'bytes': 9591, 'sha256': '03b945c8a0dbd6202273097636808655c2bd64b9a0c64c661a0ca34c6a94bac2'}, 'provenance/contract.json': {'bytes': 12123, 'sha256': 'b876d99883a7639dcc115a572433ed3b874e6f7cb5d47206376fd55789d599fc'}, 'provenance/esmfold2-provisioning-receipt.json': {'bytes': 21970, 'sha256': 'b63bce8d704eead6cb7b96325e92eb111202c1d81b7073400db31d64e90da9ac'}, 'provenance/external_receipts.json': {'bytes': 1631, 'sha256': '3fb12e929d23bcc070c0780d1a56c93a811cd3d42bc3369be34c9fb187621712'}, 'provenance/failure_retention.json': {'bytes': 3662, 'sha256': '5c4bdd7157af0aa797940a86271ccc6f661e2605148717e414ffe2ce15fa2cc0'}, 'provenance/independent_revalidation.json': {'bytes': 76614, 'sha256': '508a1405a8199a8ea270bb7d79d0ee190be2a3ac0a4c008301241d03d00c0e9b'}, 'provenance/preflight-load-rss.json': {'bytes': 782, 'sha256': 'c4835ed2bbe36832244135c96f72554a1b5f84dc2525464b58adaca2b709a8d7'}, 'provenance/runs-index.json': {'bytes': 62211, 'sha256': '328b555c6b4b809afba5cc6278026ee272ca050e9d6e8f5dc1e47f03fde2089d'}, 'validation/7D2V_seed20261221/cctbx-rama_z.log': {'bytes': 1532, 'sha256': 'a3465861d7f3a2ef8209e5adab2063f88039ab511ff7b95db85fe69a938bed15'}, 'validation/7D2V_seed20261221/cctbx-restraints.log': {'bytes': 199696, 'sha256': 'a83700dc64560d55c9510092f194ebaac7448d4551a019bbfc7150d529734285'}, 'validation/7D2V_seed20261221/cctbx-summary.json': {'bytes': 32039, 'sha256': '2eeffa1911c536d5a05c7b1941a2a61b8d162663bae6a68b7df6b5d9cd6a7077'}, 'validation/7D2V_seed20261221/ligand-cctbx.json': {'bytes': 9678, 'sha256': 'ad1c8794125ea6343786a1dd19cf839ecb770d8a874d527e7d674e47212c39ef'}, 'validation/7D2V_seed20261221/ligand-rdkit.json': {'bytes': 737, 'sha256': 'babf1ba487c3478c4d2a664defcb016e35b98a5a42f5a3cd49684f42db9b362e'}, 'validation/7D2V_seed20261221/output-inspection.json': {'bytes': 1770, 'sha256': 'b346128208da2cbeaf5f2c006e1388d280dec7a6a0a12ceb1557300b40fe559d'}, 'validation/7D2V_seed20261221/slot-status.json': {'bytes': 12393, 'sha256': '121fc605d11fc2be2ba297df1e819821c0fa9435f5540c1878fbd1b52ab62f73'}, 'validation/7D5B_seed20261219/cctbx-rama_z.log': {'bytes': 1532, 'sha256': '4f4bf918c35c7a12cb511a7f7042fa340c8363cac786bcf1463555ee83c076d2'}, 'validation/7D5B_seed20261219/cctbx-restraints.log': {'bytes': 217477, 'sha256': '7e1acb9227330c7491f857aa63225691f5e0fab5eadc87e8095128bab420ddf3'}, 'validation/7D5B_seed20261219/cctbx-summary.json': {'bytes': 19937, 'sha256': 'dddb37e62ca3d423ec84731a3733436d9b03e9a295648dab91f3b73fb25e7b51'}, 'validation/7D5B_seed20261219/ligand-cctbx.json': {'bytes': 9676, 'sha256': 'e102b33dbde55480d770502e5b87493ff85d3071a8eb9ca217ee6711504674e2'}, 'validation/7D5B_seed20261219/ligand-rdkit.json': {'bytes': 737, 'sha256': '92328450f2ca1299a6e1569c3862289135b38884e9679e98342fa4052b8de67e'}, 'validation/7D5B_seed20261219/output-inspection.json': {'bytes': 1766, 'sha256': 'a33f885de873c32f12f8db6d1ba5921aeab5568d95e98ca02e0a2daa607fd932'}, 'validation/7D5B_seed20261219/slot-status.json': {'bytes': 12390, 'sha256': '3e397372693510c2c8cae7a6acd87a26c97154916ef787e2a3c8541b03dc5da0'}, 'validation/7D5B_seed20261220/cctbx-rama_z.log': {'bytes': 1532, 'sha256': 'fa0876a1a1c97244a1b232832bf82e88f47ecb85347c8386268e4f40534d54cd'}, 'validation/7D5B_seed20261220/cctbx-restraints.log': {'bytes': 205205, 'sha256': 'e553b790362a62f2ae3f6bdb7c8349061b8c73e5fd810ceb3d62a325a30f8aae'}, 'validation/7D5B_seed20261220/cctbx-summary.json': {'bytes': 40530, 'sha256': '72cb6e9ac52da0ab60d592edf059e28de1e2a0fb4a2c290876583f15c8d18f1d'}, 'validation/7D5B_seed20261220/ligand-cctbx.json': {'bytes': 9659, 'sha256': '03fce226a0c0e6ae55381466e5c139c6114359beba60c3128f230ab280b44f17'}, 'validation/7D5B_seed20261220/ligand-rdkit.json': {'bytes': 737, 'sha256': 'b1e70cf9129db716e94829af9725d7b5c27ded8a3f19ae1d0976891951a81f2f'}, 'validation/7D5B_seed20261220/output-inspection.json': {'bytes': 1766, 'sha256': '9e1b714b596318040d528aa818ec7de7b2fc4c5d140765edfe2e60b58fcbbef2'}, 'validation/7D5B_seed20261220/slot-status.json': {'bytes': 12399, 'sha256': '274fe621339a1b3f70f88038e5a0db6cc32978ef88396ba709e3a7d5b10433c2'}, 'validation/7D5B_seed20261221/cctbx-rama_z.log': {'bytes': 1532, 'sha256': '970e6c6fab6e176341d1a8d04609728a40516b9c2ba45b2122d90b822115e7dd'}, 'validation/7D5B_seed20261221/cctbx-restraints.log': {'bytes': 191162, 'sha256': 'd9c9782cda8c9277c2a6d2c40161e6ead357812c34109f1c26525c6789b3c4ed'}, 'validation/7D5B_seed20261221/cctbx-summary.json': {'bytes': 40656, 'sha256': '8ce7ff71a7364e988d377ad39d0f24ce2e52ee5a50f0c41eb0ca365046d58bd5'}, 'validation/7D5B_seed20261221/ligand-cctbx.json': {'bytes': 9675, 'sha256': 'dcefad8786c583eb0eb979fbebf5ec7f01852d87098448e1706f63bac9f64ffb'}, 'validation/7D5B_seed20261221/ligand-rdkit.json': {'bytes': 737, 'sha256': '317daa277b34a702722642b115547048acb5ff15036d10d5a9cd9fcbd2256a5f'}, 'validation/7D5B_seed20261221/output-inspection.json': {'bytes': 1770, 'sha256': '527c5e8fc717451045547199baae6529d222e2842d55cf8144999a4a6253c8cd'}, 'validation/7D5B_seed20261221/slot-status.json': {'bytes': 12391, 'sha256': 'fc6d7aa43b40d850777cf9c534f7315d68fc445de2551804631682d87d49b4e0'}}
EXPECTED_MODELS = {'7D2V_seed20261221': {'angle_outliers': 63,
                       'angle_total': 4607,
                       'bond_outliers': 160,
                       'bond_percent': 4.729530002955956,
                       'bond_total': 3383,
                       'cablam_outliers': 6,
                       'cablam_residues': 412,
                       'cbeta_outliers': 0,
                       'chiral_centers': 431,
                       'chiral_outliers': 0,
                       'chiral_total': 495,
                       'clashscore2': 4.478072884496603,
                       'common_ca_count': 379,
                       'confidence_complex_mean': 0.9045747814418601,
                       'confidence_complex_shape': [417],
                       'confidence_iptm': 0.9926708340644836,
                       'confidence_pae_mean': 4.949439308333743,
                       'confidence_plddt_mean': 0.9074879912911235,
                       'confidence_plddt_shape': [444],
                       'confidence_ptm': 0.9390917420387268,
                       'conformer_leakage': {'5HU1_A': [0.2110044065297028, 0.5516591245383159, True],
                                             '5HU1_B': [0.19502285541669515, 0.5511464292273351, True],
                                             'ccd_Computed': [2.0152436914726684, 4.3541886289568215, True],
                                             'ccd_Ideal': [1.4117338378076358, 4.454096110862924, False],
                                             'ccd_Model': [0.2110045568243346, 0.5516594566487797, True],
                                             'other_native': [0.29052121530958874, 0.6317487677203343, False],
                                             'own_native': [0.19924195638851797, 0.49350210842769077, True]},
                       'contacting_residues': 19,
                       'directional_iptm_matrix': [[0.9359734058380127, 0.9039582014083862], [0.9926708340644836, 0.9951794743537903]],
                       'dyad_ca_ca_dep': 6.642332496947143,
                       'dyad_ca_ca_pred': 6.695966621780608,
                       'dyad_cg_cg_dep': 5.360462480047776,
                       'dyad_cg_cg_pred': 5.411556245665381,
                       'dyad_max_abs_diff': 0.05109376561760559,
                       'dyad_min_coo_dep': 3.0401965396993686,
                       'dyad_min_coo_pred': 3.0785457605824216,
                       'expected_protein_heavy_atom_count': 3267,
                       'expected_residue_count': 416,
                       'global_ca_rmsd_angstrom': 1.2513223972799419,
                       'ligand_aux_max': 2.664814851261613,
                       'ligand_aux_rmsd': 0.8380821862998782,
                       'ligand_bond_max': 0.11208547292370685,
                       'ligand_bond_mean': 0.03292849131483032,
                       'ligand_bonds_over_0_10A': 1,
                       'ligand_bonds_over_4esd': 1,
                       'ligand_centroid': 0.47807263155183827,
                       'ligand_primary_max': 0.8230983023318323,
                       'ligand_primary_rmsd': 0.5406604891154162,
                       'ligand_primary_swap': True,
                       'min_distance': 2.7005492034028924,
                       'mp_geo_outlier_line_count': 99,
                       'native_recovery': {'blank': {'aux_fraction': 0.9069767441860465,
                                                     'aux_recovered': 156,
                                                     'changed_count': 1,
                                                     'native': 172,
                                                     'primary_fraction': 0.9127906976744186,
                                                     'primary_recovered': 157}},
                       'num_clashes': 29,
                       'omega': {'num_cis_general': 1,
                                 'num_cis_proline': 3,
                                 'num_general': 392,
                                 'num_proline': 23,
                                 'num_twisted_general': 0,
                                 'num_twisted_proline': 0},
                       'pdb_id': '7D2V',
                       'pocket_clashes': 0,
                       'pocket_pairs': 174,
                       'pred_atom_count_total': 3295,
                       'pred_ligand_atom_count': 28,
                       'pred_protein_atom_count': 3267,
                       'protein_residue_count': 416,
                       'rama_favored': 98.30917874396135,
                       'rama_outliers': 1,
                       'rama_residues': 414,
                       'rama_z_residues': 414,
                       'rama_z_whole': 0.11,
                       'required_catalytic': (6, 6),
                       'restraints_outliers': {'angles': 63, 'bonds': 160, 'chiralities': 0, 'dihedrals': 7, 'planarities': 1},
                       'rotamer_favored': 96.62921348314607,
                       'rotamer_outliers': 3,
                       'rotamer_residues': 356,
                       'seed': 20261221,
                       'target': 'BACE1',
                       'worst_bond_atoms': [('PRO', '6', 'C'), ('PRO', '6', 'O')],
                       'worst_bond_model': 1.074555256838849,
                       'worst_bond_score': 12.329147209178112,
                       'worst_bond_target': 1.2373},
 '7D5B_seed20261219': {'angle_outliers': 81,
                       'angle_total': 4195,
                       'bond_outliers': 168,
                       'bond_percent': 5.461638491547465,
                       'bond_total': 3076,
                       'cablam_outliers': 7,
                       'cablam_residues': 382,
                       'cbeta_outliers': 0,
                       'chiral_centers': 404,
                       'chiral_outliers': 0,
                       'chiral_total': 460,
                       'clashscore2': 4.577046957111375,
                       'common_ca_count': 369,
                       'confidence_complex_mean': 0.8960069122240525,
                       'confidence_complex_shape': [387],
                       'confidence_iptm': 0.9916998147964478,
                       'confidence_pae_mean': 4.480601153732759,
                       'confidence_plddt_mean': 0.8996115151234871,
                       'confidence_plddt_shape': [414],
                       'confidence_ptm': 0.9550520777702332,
                       'conformer_leakage': {'5HU1_A': [0.0982004347448384, 0.19479998403511353, False],
                                             '5HU1_B': [0.08390554228672782, 0.14650318891789427, False],
                                             'ccd_Computed': [2.051469827670015, 4.445431681253269, False],
                                             'ccd_Ideal': [1.3835312774742599, 4.262373618910672, True],
                                             'ccd_Model': [0.09820050338830152, 0.1948001231726344, False],
                                             'other_native': [0.11110804286697137, 0.23096423851372336, False],
                                             'own_native': [0.1809270060357813, 0.32438800879347673, True]},
                       'contacting_residues': 19,
                       'directional_iptm_matrix': [[0.9524596929550171, 0.9128187894821167], [0.9916998147964478, 0.995154082775116]],
                       'dyad_ca_ca_dep': 6.776738596109486,
                       'dyad_ca_ca_pred': 6.729844574728304,
                       'dyad_cg_cg_dep': 5.436327620738103,
                       'dyad_cg_cg_pred': 5.4299283604850626,
                       'dyad_max_abs_diff': 0.015121012640815223,
                       'dyad_min_coo_dep': 3.1025155922251213,
                       'dyad_min_coo_pred': 3.1176366048659365,
                       'expected_protein_heavy_atom_count': 2968,
                       'expected_residue_count': 386,
                       'global_ca_rmsd_angstrom': 0.7353930184385098,
                       'ligand_aux_max': 2.5234819233901877,
                       'ligand_aux_rmsd': 0.7404405209351957,
                       'ligand_bond_max': 0.07941773961721599,
                       'ligand_bond_mean': 0.03623359905511071,
                       'ligand_bonds_over_0_10A': 0,
                       'ligand_bonds_over_4esd': 0,
                       'ligand_centroid': 0.26965368805501533,
                       'ligand_primary_max': 0.584968736313985,
                       'ligand_primary_rmsd': 0.3280171852362503,
                       'ligand_primary_swap': True,
                       'min_distance': 2.754866784438042,
                       'mp_geo_outlier_line_count': 92,
                       'native_recovery': {'A': {'aux_fraction': 0.8440860215053764,
                                                 'aux_recovered': 157,
                                                 'changed_count': 3,
                                                 'native': 186,
                                                 'primary_fraction': 0.8602150537634409,
                                                 'primary_recovered': 160},
                                           'B': {'aux_fraction': 0.88268156424581,
                                                 'aux_recovered': 158,
                                                 'changed_count': 3,
                                                 'native': 179,
                                                 'primary_fraction': 0.8994413407821229,
                                                 'primary_recovered': 161}},
                       'num_clashes': 27,
                       'omega': {'num_cis_general': 1,
                                 'num_cis_proline': 3,
                                 'num_general': 365,
                                 'num_proline': 20,
                                 'num_twisted_general': 0,
                                 'num_twisted_proline': 0},
                       'pdb_id': '7D5B',
                       'pocket_clashes': 0,
                       'pocket_pairs': 182,
                       'pred_atom_count_total': 2996,
                       'pred_ligand_atom_count': 28,
                       'pred_protein_atom_count': 2968,
                       'protein_residue_count': 386,
                       'rama_favored': 98.17708333333334,
                       'rama_outliers': 1,
                       'rama_residues': 384,
                       'rama_z_residues': 384,
                       'rama_z_whole': 0.3,
                       'required_catalytic': (6, 6),
                       'restraints_outliers': {'angles': 81, 'bonds': 168, 'chiralities': 0, 'dihedrals': 1, 'planarities': 1},
                       'rotamer_favored': 99.0625,
                       'rotamer_outliers': 0,
                       'rotamer_residues': 320,
                       'seed': 20261219,
                       'target': 'BACE2',
                       'worst_bond_atoms': [('PRO', '27', 'C'), ('PRO', '28', 'N')],
                       'worst_bond_model': 1.4417007317748023,
                       'worst_bond_score': 9.208394314566862,
                       'worst_bond_target': 1.3312},
 '7D5B_seed20261220': {'angle_outliers': 51,
                       'angle_total': 4195,
                       'bond_outliers': 176,
                       'bond_percent': 5.721716514954486,
                       'bond_total': 3076,
                       'cablam_outliers': 7,
                       'cablam_residues': 382,
                       'cbeta_outliers': 1,
                       'chiral_centers': 404,
                       'chiral_outliers': 0,
                       'chiral_total': 460,
                       'clashscore2': 4.4075266994405835,
                       'common_ca_count': 369,
                       'confidence_complex_mean': 0.8956697791891812,
                       'confidence_complex_shape': [387],
                       'confidence_iptm': 0.9918723702430725,
                       'confidence_pae_mean': 4.496562536241889,
                       'confidence_plddt_mean': 0.8993228779754777,
                       'confidence_plddt_shape': [414],
                       'confidence_ptm': 0.9551451206207275,
                       'conformer_leakage': {'5HU1_A': [0.12812520973700509, 0.32529386243441855, True],
                                             '5HU1_B': [0.11110772153520217, 0.24729147670217563, True],
                                             'ccd_Computed': [2.034556158247841, 4.44659102137761, True],
                                             'ccd_Ideal': [1.3794983905143747, 4.306047314039804, False],
                                             'ccd_Model': [0.12812528309243804, 0.3252941378088248, True],
                                             'other_native': [0.11923887790637488, 0.20040740506907812, True],
                                             'own_native': [0.20544504011630674, 0.3771579136748495, False]},
                       'contacting_residues': 19,
                       'directional_iptm_matrix': [[0.9525496959686279, 0.913105309009552], [0.9918723702430725, 0.9952065348625183]],
                       'dyad_ca_ca_dep': 6.776738596109486,
                       'dyad_ca_ca_pred': 6.722001636417534,
                       'dyad_cg_cg_dep': 5.436327620738103,
                       'dyad_cg_cg_pred': 5.422805915759848,
                       'dyad_max_abs_diff': 0.013521704978255222,
                       'dyad_min_coo_dep': 3.1025155922251213,
                       'dyad_min_coo_pred': 3.1108167737750168,
                       'expected_protein_heavy_atom_count': 2968,
                       'expected_residue_count': 386,
                       'global_ca_rmsd_angstrom': 0.7549538564687477,
                       'ligand_aux_max': 0.5697905918107226,
                       'ligand_aux_rmsd': 0.3127657272382092,
                       'ligand_bond_max': 0.11457443482130203,
                       'ligand_bond_mean': 0.03410219955088453,
                       'ligand_bonds_over_0_10A': 1,
                       'ligand_bonds_over_4esd': 2,
                       'ligand_centroid': 0.23503827821690151,
                       'ligand_primary_max': 0.5697905918107226,
                       'ligand_primary_rmsd': 0.3127657272382092,
                       'ligand_primary_swap': False,
                       'min_distance': 2.768610481812131,
                       'mp_geo_outlier_line_count': 86,
                       'native_recovery': {'A': {'aux_fraction': 0.8548387096774194,
                                                 'aux_recovered': 159,
                                                 'changed_count': 0,
                                                 'native': 186,
                                                 'primary_fraction': 0.8548387096774194,
                                                 'primary_recovered': 159},
                                           'B': {'aux_fraction': 0.8938547486033519,
                                                 'aux_recovered': 160,
                                                 'changed_count': 0,
                                                 'native': 179,
                                                 'primary_fraction': 0.8938547486033519,
                                                 'primary_recovered': 160}},
                       'num_clashes': 26,
                       'omega': {'num_cis_general': 1,
                                 'num_cis_proline': 3,
                                 'num_general': 365,
                                 'num_proline': 20,
                                 'num_twisted_general': 0,
                                 'num_twisted_proline': 0},
                       'pdb_id': '7D5B',
                       'pocket_clashes': 0,
                       'pocket_pairs': 183,
                       'pred_atom_count_total': 2996,
                       'pred_ligand_atom_count': 28,
                       'pred_protein_atom_count': 2968,
                       'protein_residue_count': 386,
                       'rama_favored': 97.91666666666666,
                       'rama_outliers': 0,
                       'rama_residues': 384,
                       'rama_z_residues': 384,
                       'rama_z_whole': 0.17,
                       'required_catalytic': (6, 6),
                       'restraints_outliers': {'angles': 51, 'bonds': 176, 'chiralities': 0, 'dihedrals': 10, 'planarities': 1},
                       'rotamer_favored': 99.0625,
                       'rotamer_outliers': 0,
                       'rotamer_residues': 320,
                       'seed': 20261220,
                       'target': 'BACE2',
                       'worst_bond_atoms': [('GLY', '68', 'C'), ('PHE', '69', 'N')],
                       'worst_bond_model': 1.2026146514989755,
                       'worst_bond_score': 9.891180653924955,
                       'worst_bond_target': 1.3312},
 '7D5B_seed20261221': {'angle_outliers': 63,
                       'angle_total': 4195,
                       'bond_outliers': 139,
                       'bond_percent': 4.518855656697009,
                       'bond_total': 3076,
                       'cablam_outliers': 8,
                       'cablam_residues': 382,
                       'cbeta_outliers': 2,
                       'chiral_centers': 404,
                       'chiral_outliers': 0,
                       'chiral_total': 460,
                       'clashscore2': 4.916087472452958,
                       'common_ca_count': 369,
                       'confidence_complex_mean': 0.8954279646854992,
                       'confidence_complex_shape': [387],
                       'confidence_iptm': 0.9917997717857361,
                       'confidence_pae_mean': 4.498624037188159,
                       'confidence_plddt_mean': 0.8990702029443594,
                       'confidence_plddt_shape': [414],
                       'confidence_ptm': 0.9550036191940308,
                       'conformer_leakage': {'5HU1_A': [0.10662891856460352, 0.2210629008767972, True],
                                             '5HU1_B': [0.0935302708057791, 0.23848684167968925, True],
                                             'ccd_Computed': [2.04072279712425, 4.415246966177181, True],
                                             'ccd_Ideal': [1.3931094408880456, 4.309283498525634, False],
                                             'ccd_Model': [0.10662902387520871, 0.22106385220460809, True],
                                             'other_native': [0.12255405357861342, 0.24597748183189092, True],
                                             'own_native': [0.18620642778460025, 0.35049754287336915, False]},
                       'contacting_residues': 19,
                       'directional_iptm_matrix': [[0.952397346496582, 0.9127122759819031], [0.9917997717857361, 0.9951747059822083]],
                       'dyad_ca_ca_dep': 6.776738596109486,
                       'dyad_ca_ca_pred': 6.728758800848786,
                       'dyad_cg_cg_dep': 5.436327620738103,
                       'dyad_cg_cg_pred': 5.484427135079835,
                       'dyad_max_abs_diff': 0.04809951434173154,
                       'dyad_min_coo_dep': 3.1025155922251213,
                       'dyad_min_coo_pred': 3.1467534062903626,
                       'expected_protein_heavy_atom_count': 2968,
                       'expected_residue_count': 386,
                       'global_ca_rmsd_angstrom': 0.8185412300174465,
                       'ligand_aux_max': 0.542545063250998,
                       'ligand_aux_rmsd': 0.26115330389330643,
                       'ligand_bond_max': 0.1397822867278551,
                       'ligand_bond_mean': 0.029419970058083774,
                       'ligand_bonds_over_0_10A': 1,
                       'ligand_bonds_over_4esd': 1,
                       'ligand_centroid': 0.1808841532773338,
                       'ligand_primary_max': 0.542545063250998,
                       'ligand_primary_rmsd': 0.26115330389330643,
                       'ligand_primary_swap': False,
                       'min_distance': 2.66284115185266,
                       'mp_geo_outlier_line_count': 111,
                       'native_recovery': {'A': {'aux_fraction': 0.8548387096774194,
                                                 'aux_recovered': 159,
                                                 'changed_count': 0,
                                                 'native': 186,
                                                 'primary_fraction': 0.8548387096774194,
                                                 'primary_recovered': 159},
                                           'B': {'aux_fraction': 0.888268156424581,
                                                 'aux_recovered': 159,
                                                 'changed_count': 0,
                                                 'native': 179,
                                                 'primary_fraction': 0.888268156424581,
                                                 'primary_recovered': 159}},
                       'num_clashes': 29,
                       'omega': {'num_cis_general': 1,
                                 'num_cis_proline': 3,
                                 'num_general': 365,
                                 'num_proline': 20,
                                 'num_twisted_general': 0,
                                 'num_twisted_proline': 0},
                       'pdb_id': '7D5B',
                       'pocket_clashes': 0,
                       'pocket_pairs': 182,
                       'pred_atom_count_total': 2996,
                       'pred_ligand_atom_count': 28,
                       'pred_protein_atom_count': 2968,
                       'protein_residue_count': 386,
                       'rama_favored': 97.65625,
                       'rama_outliers': 3,
                       'rama_residues': 384,
                       'rama_z_residues': 384,
                       'rama_z_whole': -0.12,
                       'required_catalytic': (6, 6),
                       'restraints_outliers': {'angles': 63, 'bonds': 139, 'chiralities': 0, 'dihedrals': 7, 'planarities': 3},
                       'rotamer_favored': 97.8125,
                       'rotamer_outliers': 1,
                       'rotamer_residues': 320,
                       'seed': 20261221,
                       'target': 'BACE2',
                       'worst_bond_atoms': [('LEU', '315', 'C'), ('LEU', '315', 'O')],
                       'worst_bond_model': 0.5901152429822547,
                       'worst_bond_score': 40.97355140240416,
                       'worst_bond_target': 1.2334}}

EXPECTED_CROSS_SEED = {'7D2V': {'pairwise': [], 'seeds': [20261221], 'successful_seed_count': 1},
 '7D5B': {'pairwise': [{'global_ca_rmsd_after_pair_superposition': 0.2864934975284977,
                        'ligand_primary_method': 'pairwise receptor CA Kabsch; optimal O11/O12 mapping by minimum ligand heavy-atom RMSD; primary',
                        'ligand_primary_optimal_sulfone_max_deviation': 0.22671083574533815,
                        'ligand_primary_optimal_sulfone_rmsd': 0.1264978617076919,
                        'ligand_same_name_auxiliary_max_deviation': 2.5448179996525297,
                        'ligand_same_name_auxiliary_rmsd': 0.6768553745813943,
                        'missing_loop_ca_rmsd': {'[164, 170]': 0.9794386663714053, '[274, 275]': 1.478210504260469, '[311, 317]': 0.5055954926509937},
                        'seed_a': 20261219,
                        'seed_b': 20261220,
                        'swap_O11_O12': True},
                       {'global_ca_rmsd_after_pair_superposition': 0.472917398765456,
                        'ligand_primary_method': 'pairwise receptor CA Kabsch; optimal O11/O12 mapping by minimum ligand heavy-atom RMSD; primary',
                        'ligand_primary_optimal_sulfone_max_deviation': 0.2790840830825251,
                        'ligand_primary_optimal_sulfone_rmsd': 0.18444388289800204,
                        'ligand_same_name_auxiliary_max_deviation': 2.6401062358110052,
                        'ligand_same_name_auxiliary_rmsd': 0.6919480404810808,
                        'missing_loop_ca_rmsd': {'[164, 170]': 1.0965168427766063, '[274, 275]': 1.20790863017217, '[311, 317]': 1.1400656225947288},
                        'seed_a': 20261219,
                        'seed_b': 20261221,
                        'swap_O11_O12': True},
                       {'global_ca_rmsd_after_pair_superposition': 0.4710370661671781,
                        'ligand_primary_method': 'pairwise receptor CA Kabsch; optimal O11/O12 mapping by minimum ligand heavy-atom RMSD; primary',
                        'ligand_primary_optimal_sulfone_max_deviation': 0.28165836748775913,
                        'ligand_primary_optimal_sulfone_rmsd': 0.13251580503336696,
                        'ligand_same_name_auxiliary_max_deviation': 0.28165836748775913,
                        'ligand_same_name_auxiliary_rmsd': 0.13251580503336696,
                        'missing_loop_ca_rmsd': {'[164, 170]': 0.5907466896260994, '[274, 275]': 1.0906831944382331, '[311, 317]': 1.054236272102302},
                        'seed_a': 20261220,
                        'seed_b': 20261221,
                        'swap_O11_O12': False}],
          'seeds': [20261219, 20261220, 20261221],
          'successful_seed_count': 3}}

EXPECTED_RANGES = {'BACE2_cross_seed_ca_rmsd_angstrom': {'max': 0.472917398765456, 'min': 0.2864934975284977},
 'BACE2_cross_seed_ligand_primary_max_deviation_angstrom': {'max': 0.28165836748775913, 'min': 0.22671083574533815},
 'BACE2_cross_seed_ligand_primary_rmsd_angstrom': {'max': 0.18444388289800204, 'min': 0.1264978617076919},
 'BACE2_cross_seed_ligand_same_name_auxiliary_rmsd_angstrom': {'max': 0.6919480404810808, 'min': 0.13251580503336696},
 'cablam_outliers': {'max': 8.0, 'min': 6.0},
 'cbeta_outliers': {'max': 2.0, 'min': 0.0},
 'chiral_centers_by_target': {'7D2V': [431], '7D5B': [404]},
 'chiral_outliers': {'max': 0.0, 'min': 0.0},
 'clashscore2': {'max': 4.916087472452958, 'min': 4.4075266994405835},
 'clashscore2_clash_count': {'max': 29.0, 'min': 26.0},
 'combined_restraint_angles_outliers': {'max': 81.0, 'min': 51.0},
 'combined_restraint_bonds_outlier_percent': {'max': 5.721716514954486, 'min': 4.518855656697009},
 'combined_restraint_bonds_outliers': {'max': 176.0, 'min': 139.0},
 'combined_restraint_bonds_totals': {'7D2V': 3383, '7D5B': 3076},
 'combined_restraint_dihedrals_outliers': {'max': 10.0, 'min': 1.0},
 'combined_restraint_planarities_outliers': {'max': 3.0, 'min': 1.0},
 'complete_but_unvalidated_coordinate_cif_count': 1,
 'coordinate_cif_count': 5,
 'directional_iptm_ranges': {'pair_chains_iptm_0_0': {'max': 0.9525496959686279, 'min': 0.9359734058380127},
                             'pair_chains_iptm_0_1': {'max': 0.913105309009552, 'min': 0.9039582014083862},
                             'pair_chains_iptm_1_0': {'max': 0.9926708340644836, 'min': 0.9916998147964478},
                             'pair_chains_iptm_1_1': {'max': 0.9952065348625183, 'min': 0.995154082775116}},
 'dyad_max_abs_distance_difference_angstrom': {'max': 0.05109376561760559, 'min': 0.013521704978255222},
 'global_ca_rmsd_angstrom': {'max': 1.2513223972799419, 'min': 0.7353930184385098},
 'ligand_centroid_distance_angstrom': {'max': 0.47807263155183827, 'min': 0.1808841532773338},
 'ligand_conformer_leakage_rmsd_angstrom': {'5HU1_A': {'max': 0.2110044065297028, 'min': 0.0982004347448384},
                                            '5HU1_B': {'max': 0.19502285541669515, 'min': 0.08390554228672782},
                                            'ccd_Computed': {'max': 2.051469827670015, 'min': 2.0152436914726684},
                                            'ccd_Ideal': {'max': 1.4117338378076358, 'min': 1.3794983905143747},
                                            'ccd_Model': {'max': 0.2110045568243346, 'min': 0.09820050338830152},
                                            'other_native': {'max': 0.29052121530958874, 'min': 0.11110804286697137},
                                            'own_native': {'max': 0.20544504011630674, 'min': 0.1809270060357813}},
 'ligand_primary_optimal_sulfone_max_deviation_angstrom': {'max': 0.8230983023318323, 'min': 0.542545063250998},
 'ligand_primary_optimal_sulfone_rmsd_angstrom': {'max': 0.5406604891154162, 'min': 0.26115330389330643},
 'ligand_same_name_auxiliary_max_deviation_angstrom': {'max': 2.664814851261613, 'min': 0.542545063250998},
 'ligand_same_name_auxiliary_rmsd_angstrom': {'max': 0.8380821862998782, 'min': 0.26115330389330643},
 'mp_geo_outlier_lines': {'max': 111.0, 'min': 86.0},
 'native_4_5A_contact_recovery_fraction_primary': {'max': 0.9127906976744186, 'min': 0.8548387096774194},
 'native_4_5A_contact_recovery_fraction_same_name_auxiliary': {'max': 0.9069767441860465, 'min': 0.8440860215053764},
 'rama_favored_percentage': {'max': 98.30917874396135, 'min': 97.65625},
 'rama_outliers': {'max': 3.0, 'min': 0.0},
 'ramaz_whole': {'max': 0.3, 'min': -0.12},
 'required_catalytic_contacts_recovered_total': 24,
 'required_catalytic_contacts_total': 24,
 'rotamer_favored_percentage': {'max': 99.0625, 'min': 96.62921348314607},
 'rotamer_outliers': {'max': 3.0, 'min': 0.0},
 'successful_validated_models': 4,
 'unvalidated_failed_slot_coordinate_cif_sha256': '5e2a73414f0c6bceba5be030b2091e8e2affff55640ac9458c63a8169b971e6c'}

EXPECTED_DIRECTIONAL_IPTM = {'chain_order': ['0=receptor entity 0', '1=ligand 66F entity 1'],
 'definition': 'ESMFold2 pair_chains_iptm[c1,c2] = max over rows in chain c2 of mean over columns in chain c1; scalar iptm equals max off-diagonal entry [1,0]',
 'not_accuracy': True,
 'per_slot': {'7D2V_seed20261221': {'entry_0_0': 0.9359734058380127,
                                    'entry_0_1': 0.9039582014083862,
                                    'entry_1_0': 0.9926708340644836,
                                    'entry_1_1': 0.9951794743537903,
                                    'matrix': [[0.9359734058380127, 0.9039582014083862], [0.9926708340644836, 0.9951794743537903]]},
              '7D5B_seed20261219': {'entry_0_0': 0.9524596929550171,
                                    'entry_0_1': 0.9128187894821167,
                                    'entry_1_0': 0.9916998147964478,
                                    'entry_1_1': 0.995154082775116,
                                    'matrix': [[0.9524596929550171, 0.9128187894821167], [0.9916998147964478, 0.995154082775116]]},
              '7D5B_seed20261220': {'entry_0_0': 0.9525496959686279,
                                    'entry_0_1': 0.913105309009552,
                                    'entry_1_0': 0.9918723702430725,
                                    'entry_1_1': 0.9952065348625183,
                                    'matrix': [[0.9525496959686279, 0.913105309009552], [0.9918723702430725, 0.9952065348625183]]},
              '7D5B_seed20261221': {'entry_0_0': 0.952397346496582,
                                    'entry_0_1': 0.9127122759819031,
                                    'entry_1_0': 0.9917997717857361,
                                    'entry_1_1': 0.9951747059822083,
                                    'matrix': [[0.952397346496582, 0.9127122759819031], [0.9917997717857361, 0.9951747059822083]]}},
 'ranges': {'pair_chains_iptm_0_0': {'max': 0.9525496959686279, 'min': 0.9359734058380127},
            'pair_chains_iptm_0_1': {'max': 0.913105309009552, 'min': 0.9039582014083862},
            'pair_chains_iptm_1_0': {'max': 0.9926708340644836, 'min': 0.9916998147964478},
            'pair_chains_iptm_1_1': {'max': 0.9952065348625183, 'min': 0.995154082775116}}}

EXPECTED_FAILED_CIF = {'all_coordinates_finite': True,
 'atom_count_total': 3295,
 'confidence_array_bytes': 14543006,
 'confidence_array_error': 'BadZipFile: File is not a zip file',
 'confidence_array_sha256': '1a90758fe7dbd69e4705f1c9de4a20fd9cb0a654b2e1d4c44491c86622cfe265',
 'confidence_array_truncated': True,
 'contract_successful': False,
 'coordinate_cif_bytes': 282103,
 'coordinate_cif_sha256': '5e2a73414f0c6bceba5be030b2091e8e2affff55640ac9458c63a8169b971e6c',
 'eligible': False,
 'expected_protein_heavy_atom_count': 3267,
 'expected_residue_count': 416,
 'inference_stage_passed': True,
 'ligand_atom_count': 28,
 'ligand_atom_names_match_reference': True,
 'ligand_chirality_matches_deposited': True,
 'ligand_elements_match_reference': True,
 'missing_residue_count': 0,
 'note': 'Complete finite full-inventory coordinate CIF from a contract technical failure; unvalidated and ineligible; not counted among the 4 successful '
         'validated models.',
 'output_serialization_timed_out': True,
 'pdb_id': '7D2V',
 'preserved_coordinate_cif': 'failures/7D2V_seed20261220/prediction.cif',
 'protein_atom_count': 3267,
 'protein_atom_extra_count': 0,
 'protein_atom_inventory_exact': True,
 'protein_atom_missing_count': 0,
 'protein_residue_count': 416,
 'protein_residue_problem_count': 0,
 'seed': 20261220,
 'sequence_exact_match': True,
 'slot_id': '7D2V_seed20261220',
 'target': 'BACE1',
 'validated': False}

EXPECTED_UNOBSERVED = {'7D2V': {'auth_offset_from_label': -23,
          'internal_ranges': [{'auth_seq': [157, 168], 'label_seq': [180, 191], 'length': 12, 'sequence': 'AGFPLNQSEVLA'}],
          'observed_label_seq_range': [18, 408],
          'terminal_ranges': [{'auth_seq': [-22, -6], 'label_seq': [1, 17], 'length': 17, 'sequence': 'GSHMLPRETDEEPEEPG', 'terminal': 'N'},
                              {'auth_seq': [386, 393], 'label_seq': [409, 416], 'length': 8, 'sequence': 'IPQTDEST', 'terminal': 'C'}],
          'total_unobserved_residue_count': 37},
 '7D5B': {'auth_offset_from_label': 12,
          'internal_ranges': [{'auth_seq': [176, 182], 'label_seq': [164, 170], 'length': 7, 'sequence': 'PVAGSGT'},
                              {'auth_seq': [286, 287], 'label_seq': [274, 275], 'length': 2, 'sequence': 'SE'},
                              {'auth_seq': [323, 329], 'label_seq': [311, 317], 'length': 7, 'sequence': 'MGAGLNY'}],
          'observed_label_seq_range': [1, 385],
          'terminal_ranges': [{'auth_seq': [398, 398], 'label_seq': [386, 386], 'length': 1, 'sequence': 'A', 'terminal': 'C'}],
          'total_unobserved_residue_count': 17}}

EXPECTED_PREFLIGHT = {'after_load_rss_anon_bytes': 12522360832,
 'after_load_rss_anon_gib': 11.662357330322266,
 'after_load_rss_anon_kib': 12228868,
 'contract_rounded_note': '12.2 GiB',
 'corrected_statement': '12,228,868 kB = 11.66 GiB (not 12.2 GiB)',
 'source': 'provenance/preflight-load-rss.json'}

EXPECTED_CONFORMER_CHECKS = {'ccd_computed_vs_5hu1_chain_a_rmsd_angstrom': 2.070163283893239,
 'ccd_computed_vs_5hu1_chain_b_rmsd_angstrom': 2.0552331130182044,
 'ccd_computed_vs_native_7d2v_rmsd_angstrom': 2.0362512980729055,
 'ccd_computed_vs_native_7d5b_rmsd_angstrom': 2.091143356438772,
 'ccd_ideal_vs_native_7d2v_rmsd_angstrom': 1.348621555988305,
 'ccd_model_vs_5hu1_chain_a_rmsd_angstrom': 7.969724148659696e-07,
 'ccd_model_vs_native_7d2v_rmsd_angstrom': 0.12875419407724997,
 'ccd_model_vs_native_7d5b_rmsd_angstrom': 0.1602283559707402}

EXPECTED_IMPURITY = {'BACE1_successful_seed_count': 1,
 'BACE2_successful_seed_count': 3,
 'complete_but_unvalidated_coordinate_cif_count': 1,
 'coordinate_cif_count': 5,
 'docking_eligible': False,
 'docking_ready_model_count': 0,
 'eligible_states': 0,
 'models_eligible_external_label': 4,
 'successful_validated_models': 4}


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def read_bytes_retry(path: Path, attempts: int = 8) -> bytes:
    last = None
    for _ in range(attempts):
        try:
            return path.read_bytes()
        except OSError as exc:
            last = exc
            time.sleep(0.02)
    raise last if last is not None else OSError(f"read failed: {path}")


def read_text_retry(path: Path, encoding: str = "utf-8", attempts: int = 8) -> str:
    last = None
    for _ in range(attempts):
        try:
            return path.read_text(encoding=encoding)
        except OSError as exc:
            last = exc
            time.sleep(0.02)
    raise last if last is not None else OSError(f"read failed: {path}")


def sha_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha(path: Path) -> str:
    return sha_bytes(read_bytes_retry(path))


def meta(path: Path) -> dict[str, Any]:
    return {"bytes": path.stat().st_size, "sha256": sha(path)}


def valid_hash(value: Any) -> bool:
    return isinstance(value, str) and HEX64.fullmatch(value) is not None


def tree_record(root: Path) -> dict[str, Any]:
    files = sorted(path for path in root.rglob("*") if path.is_file())
    tree = "".join(f"{path.relative_to(root).as_posix()}\0{sha(path)}\n" for path in files)
    return {"file_count": len(files), "tree_sha256": sha_bytes(tree.encode())}


def pairs_no_duplicates(pairs):
    out = {}
    for key, value in pairs:
        if key in out:
            raise ValueError(f"duplicate JSON key: {key}")
        out[key] = value
    return out


def no_constant(token):
    raise ValueError(f"non-finite JSON constant: {token}")


def load_strict(path: Path) -> Any:
    return json.loads(read_text_retry(path, encoding="utf-8"),
                      object_pairs_hook=pairs_no_duplicates, parse_constant=no_constant)


def close(a: float, b: float, tol: float = 1e-9) -> bool:
    return math.isclose(float(a), float(b), rel_tol=0.0, abs_tol=tol)


def read_loops(path: Path) -> list[tuple[str, list[dict[str, str]]]]:
    lines = read_text_retry(path, encoding="utf-8").splitlines()
    loops = []
    index = 0
    while index < len(lines):
        if lines[index].strip() != "loop_":
            index += 1
            continue
        index += 1
        columns = []
        while index < len(lines) and lines[index].startswith("_"):
            columns.append(lines[index].strip())
            index += 1
        rows = []
        while index < len(lines) and lines[index].strip() and not lines[index].startswith(("_", "#", "loop_")):
            values = shlex.split(lines[index], posix=True)
            if len(values) == len(columns):
                rows.append(dict(zip(columns, values)))
            index += 1
        if columns:
            loops.append((columns[0].split(".", 1)[0][1:], rows))
    return loops


def get_rows(path: Path, category: str) -> list[dict[str, str]]:
    out = []
    for name, rows in read_loops(path):
        if name == category:
            out.extend(rows)
    return out


def blank(value: str | None) -> str:
    return "" if value in (None, "", ".", "?") else value


def parse_atoms(path: Path) -> list[dict[str, Any]]:
    out = []
    for row in get_rows(path, "atom_site"):
        def cell(key: str) -> str:
            return blank(row.get("_atom_site." + key))
        out.append({
            "group": cell("group_PDB"), "element": cell("type_symbol").upper(),
            "atom": blank(cell("auth_atom_id") or cell("label_atom_id")),
            "comp": blank(cell("auth_comp_id") or cell("label_comp_id")),
            "chain": cell("auth_asym_id"), "label_chain": cell("label_asym_id"),
            "auth_seq": cell("auth_seq_id"), "label_seq": cell("label_seq_id"),
            "altloc": cell("label_alt_id"), "entity": cell("label_entity_id"),
            "model": cell("pdbx_PDB_model_num") or "1", "occupancy": float(cell("occupancy") or 1.0),
            "xyz": np.array([float(row["_atom_site.Cartn_x"]), float(row["_atom_site.Cartn_y"]),
                             float(row["_atom_site.Cartn_z"])], dtype=float),
        })
    return out


def deposited_sequence(path: Path) -> str:
    rows = get_rows(path, "entity_poly_seq")
    seq3 = [r["_entity_poly_seq.mon_id"] for r in rows
            if r.get("_entity_poly_seq.entity_id") == "1" and r.get("_entity_poly_seq.hetero", "n").lower() == "n"]
    require(seq3 and all(x in THREE for x in seq3), f"deposited entity-1 sequence parse failed: {path}")
    return "".join(THREE[x] for x in seq3)


def deposited_ca_map(atoms: list[dict[str, Any]]) -> dict[int, np.ndarray]:
    groups: dict[int, list[dict[str, Any]]] = {}
    for atom in atoms:
        if atom["group"] == "ATOM" and (atom["chain"] == "A" or atom["label_chain"] == "A") and atom["atom"] == "CA" and atom["label_seq"]:
            groups.setdefault(int(atom["label_seq"]), []).append(atom)
    out = {}
    for label_seq, cand in groups.items():
        cand.sort(key=lambda a: (-a["occupancy"], a["altloc"]))
        out[label_seq] = cand[0]["xyz"]
    return out


def deposited_atom(atoms: list[dict[str, Any]], label_seq: int, atom_name: str) -> np.ndarray | None:
    cand = [a for a in atoms if a["group"] == "ATOM" and (a["chain"] == "A" or a["label_chain"] == "A")
            and a["label_seq"] == str(label_seq) and a["atom"] == atom_name]
    cand.sort(key=lambda a: (-a["occupancy"], a["altloc"]))
    return cand[0]["xyz"] if cand else None


def kabsch(P: np.ndarray, Q: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    P = np.asarray(P, dtype=float)
    Q = np.asarray(Q, dtype=float)
    pc = P.mean(0)
    qc = Q.mean(0)
    H = (P - pc).T @ (Q - qc)
    U, _, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
    t = qc - pc @ R.T
    return R, t


def rmsd(P: np.ndarray, Q: np.ndarray) -> float:
    return float(np.sqrt(np.mean(np.sum((np.asarray(P, dtype=float) - np.asarray(Q, dtype=float)) ** 2, axis=1))))


def dist(a: np.ndarray, b: np.ndarray) -> float:
    return float(np.linalg.norm(np.asarray(a, dtype=float) - np.asarray(b, dtype=float)))


def signed_triple(center: np.ndarray, a: np.ndarray, b: np.ndarray, c: np.ndarray) -> float:
    v1 = np.asarray(a, float) - np.asarray(center, float)
    v2 = np.asarray(b, float) - np.asarray(center, float)
    v3 = np.asarray(c, float) - np.asarray(center, float)
    return float(np.dot(v1, np.cross(v2, v3)))


def sign(x: float) -> int:
    return 1 if x > 1e-9 else (-1 if x < -1e-9 else 0)


def parse_sdf(path: Path) -> dict[str, Any]:
    lines = read_text_retry(path, encoding="utf-8").splitlines()
    counts = lines[3]
    n_atoms = int(counts[0:3])
    n_bonds = int(counts[3:6])
    atoms = []
    for idx in range(n_atoms):
        line = lines[4 + idx]
        atoms.append({"element": line[31:34].strip(),
                      "xyz": np.array([float(line[0:10]), float(line[10:20]), float(line[20:30])], dtype=float)})
    bonds = []
    for idx in range(n_bonds):
        line = lines[4 + n_atoms + idx]
        bonds.append({"atom1": int(line[0:3]) - 1, "atom2": int(line[3:6]) - 1, "order": int(line[6:9])})
    return {"atoms": atoms, "bonds": bonds}


def optimal_sulfone_map(mob: dict[str, np.ndarray], ref: dict[str, np.ndarray]):
    names = sorted(set(mob) & set(ref))
    best = None
    for swap in (False, True):
        mapped = dict(mob)
        if swap:
            mapped["O11"], mapped["O12"] = mapped["O12"], mapped["O11"]
        P = np.array([mapped[n] for n in names], dtype=float)
        Q = np.array([ref[n] for n in names], dtype=float)
        error = rmsd(P, Q)
        max_dev = float(np.sqrt(np.sum((P - Q) ** 2, axis=1)).max())
        if best is None or error < best[0]:
            best = (error, swap, max_dev, mapped)
    return best


def ligand_only_kabsch_compare(mob: dict[str, np.ndarray], ref: dict[str, np.ndarray]) -> dict[str, Any]:
    names = sorted(set(mob) & set(ref))
    best = None
    for swap in (False, True):
        mapped = dict(mob)
        if swap:
            mapped["O11"], mapped["O12"] = mapped["O12"], mapped["O11"]
        P = np.array([mapped[n] for n in names], dtype=float)
        Q = np.array([ref[n] for n in names], dtype=float)
        R, t = kabsch(P, Q)
        error = rmsd(P @ R.T + t, Q)
        max_dev = float(np.sqrt(np.sum((P @ R.T + t - Q) ** 2, axis=1)).max())
        if best is None or error < best[0]:
            best = (error, swap, max_dev)
    return {"rmsd_angstrom": best[0], "swap_O11_O12": best[1],
            "max_deviation_angstrom": best[2], "atom_count": len(names),
            "method": "ligand-only Kabsch superposition of 28 heavy atoms with optimal O11/O12 sulfone-oxygen mapping"}


def ligand_chirality(raw_dir: Path, pdb: str, pred_lig: dict[str, dict[str, Any]]) -> dict[str, Any]:
    ref_json = load_strict(raw_dir / "inputs" / f"{pdb}_66F_reference.json")
    ref_atoms = {a["atom"]: np.array(a["xyz"], dtype=float) for a in ref_json["atoms"]}
    ref_elements = {a["atom"]: a["element"] for a in ref_json["atoms"]}
    sdf = parse_sdf(raw_dir / "inputs" / f"{pdb}_66F_reference.sdf")
    index_to_name = {}
    for idx, atom in enumerate(sdf["atoms"]):
        nearest = min(ref_atoms, key=lambda name: float(np.linalg.norm(ref_atoms[name] - atom["xyz"])))
        require(float(np.linalg.norm(ref_atoms[nearest] - atom["xyz"])) < 0.02, f"SDF/reference map drift: {pdb}")
        require(nearest not in index_to_name.values(), f"SDF duplicate map: {pdb}")
        index_to_name[idx] = nearest
    require(set(index_to_name.values()) == set(ref_atoms), f"SDF atom set drift: {pdb}")
    bonds = {tuple(sorted((index_to_name[b["atom1"]], index_to_name[b["atom2"]]))) for b in sdf["bonds"]}
    require(len(ref_atoms) == 28 and len(bonds) == 30, f"66F inherited-CCD topology inventory drift: {pdb}")
    require(set(pred_lig) == set(ref_atoms), f"predicted ligand atom names drift: {pdb}")
    require(all(pred_lig[n]["element"] == ref_elements[n] for n in pred_lig), f"predicted ligand elements drift: {pdb}")
    center = "C2"
    neighbors = sorted(n for n in ref_atoms if tuple(sorted((center, n))) in bonds)
    require(len(neighbors) == 4, f"C2 topology drift: {pdb}")
    n1, n2, n3, n4 = neighbors
    dep_sign = sign(signed_triple(ref_atoms[center], ref_atoms[n1], ref_atoms[n2], ref_atoms[n3]))
    pred_sign = sign(signed_triple(pred_lig[center]["xyz"], pred_lig[n1]["xyz"], pred_lig[n2]["xyz"], pred_lig[n3]["xyz"]))
    dep4 = sign(signed_triple(ref_atoms[center], ref_atoms[n1], ref_atoms[n2], ref_atoms[n4]))
    pred4 = sign(signed_triple(pred_lig[center]["xyz"], pred_lig[n1]["xyz"], pred_lig[n2]["xyz"], pred_lig[n4]["xyz"]))
    require(dep_sign != 0 and pred_sign != 0, f"planar chiral center: {pdb}")
    return {
        "center": center, "neighbors_sorted": neighbors, "ordered_triple": [center, n1, n2, n3],
        "deposited_sign": dep_sign, "predicted_sign": pred_sign,
        "matches_deposited": dep_sign == pred_sign,
        "fourth_neighbor_triple_consistent": dep4 == pred4 and pred4 != 0,
        "atom_count": len(pred_lig), "heavy_bond_count_from_reference_sdf": len(bonds),
        "element_set_matches_deposited": all(pred_lig[n]["element"] == ref_elements[n] for n in pred_lig),
    }


_RDKIT_STATE: bool | None = None


def rdkit_ready() -> bool:
    global _RDKIT_STATE
    if _RDKIT_STATE is None:
        try:
            probe = subprocess.run(
                [sys.executable, "-B", "-c", "from rdkit import Chem; from rdkit.Chem import inchi; print('ok')"],
                capture_output=True, text=True, timeout=60,
            )
            _RDKIT_STATE = probe.returncode == 0 and "ok" in probe.stdout
        except Exception:
            _RDKIT_STATE = False
    return _RDKIT_STATE


def rdkit_verify_ligand(raw_dir: Path, pdb: str, pred_lig: dict[str, dict[str, Any]]) -> dict[str, Any] | None:
    if not rdkit_ready():
        raise ValueError(f"RDKit is required for ligand chemistry verification: {pdb}")
    try:
        from rdkit import Chem
        from rdkit.Chem import inchi, rdMolDescriptors
        from rdkit.Geometry import Point3D
    except Exception as exc:
        raise ValueError(f"RDKit is required for ligand chemistry verification: {pdb}: {exc}") from exc
    ref_json = load_strict(raw_dir / "inputs" / f"{pdb}_66F_reference.json")
    ref_atoms = {a["atom"]: np.array(a["xyz"], dtype=float) for a in ref_json["atoms"]}
    sdf = parse_sdf(raw_dir / "inputs" / f"{pdb}_66F_reference.sdf")
    index_to_name = {}
    for idx, atom in enumerate(sdf["atoms"]):
        nearest = min(ref_atoms, key=lambda name: float(np.linalg.norm(ref_atoms[name] - atom["xyz"])))
        index_to_name[idx] = nearest
    mol = Chem.MolFromMolFile(str(raw_dir / "inputs" / f"{pdb}_66F_reference.sdf"), removeHs=False, sanitize=True)
    require(mol is not None and mol.GetNumAtoms() == 28, f"RDKit reference SDF parse failed: {pdb}")
    name_to_idx = {v: k for k, v in index_to_name.items()}
    mol = Chem.Mol(mol)
    mol.RemoveAllConformers()
    conf = Chem.Conformer(mol.GetNumAtoms())
    conf.Set3D(True)
    for name, atom in pred_lig.items():
        x, y, z = atom["xyz"]
        conf.SetAtomPosition(name_to_idx[name], Point3D(float(x), float(y), float(z)))
    mol.AddConformer(conf, assignId=True)
    Chem.AssignStereochemistryFrom3D(mol, confId=0, replaceExistingTags=True)
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    key = inchi.MolToInchiKey(mol)
    centers = [
        {"idx": a.GetIdx(), "name": index_to_name[a.GetIdx()],
         "cip": a.GetProp("_CIPCode") if a.HasProp("_CIPCode") else None,
         "chiral_tag": str(a.GetChiralTag())}
        for a in mol.GetAtoms() if str(a.GetChiralTag()) != "CHI_UNSPECIFIED"
    ]
    return {
        "formula": rdMolDescriptors.CalcMolFormula(mol),
        "smiles": Chem.MolToSmiles(mol),
        "isomeric_inchikey": key,
        "isomeric_inchikey_matches_expected": key == EXPECTED_ISOMERIC_INCHIKEY,
        "chiral_centers": centers,
        "chirality_center_count": len(centers),
        "observed_atom_count": mol.GetNumAtoms(),
    }


def cctbx_from_raw(raw_dir: Path, slot: str, prediction_sha: str) -> dict[str, Any]:
    summary = load_strict(raw_dir / "validation" / slot / "cctbx-summary.json")
    require(summary["prediction_sha256"] == prediction_sha, f"CCTBX prediction hash drift: {slot}")
    require(summary["status"] == "cctbx_validators_completed", f"CCTBX status drift: {slot}")
    v = summary["cctbx_validators"]
    require(v["iotbx_parse"]["status"] == "passed", f"CCTBX parse failed: {slot}")
    for mod in ("ramalyze", "rotalyze", "cbetadev", "chiral_validation", "omegalyze", "cablam", "clashscore2"):
        require(v[mod]["returncode"] == 0 and v[mod].get("status") == "passed", f"CCTBX {mod} failed: {slot}")
    reg = v["restraints_combined"]
    require(reg["returncode"] == 0 and reg.get("status") == "passed", f"CCTBX restraints failed: {slot}")
    require(v["mp_geo"]["returncode"] == 0 and v["rama_z"]["returncode"] == 0 and v["ligand_66F"]["returncode"] == 0,
            f"CCTBX validator returncode drift: {slot}")
    return {
        "iotbx_parse": {"status": v["iotbx_parse"]["status"], "atom_count": v["iotbx_parse"]["atom_count"],
                        "model_count": v["iotbx_parse"]["model_count"], "chain_ids": v["iotbx_parse"]["chain_ids"],
                        "all_coordinates_finite": v["iotbx_parse"]["all_coordinates_finite"]},
        "ramalyze": v["ramalyze"]["summary_results"][""], "rotalyze": v["rotalyze"]["summary_results"][""],
        "cbetadev": v["cbetadev"]["summary_results"][""], "chiral_validation": v["chiral_validation"]["summary_results"][""],
        "omegalyze": v["omegalyze"]["summary_results"][""], "cablam": v["cablam"]["summary_results"][""],
        "clashscore2": v["clashscore2"]["summary_results"][""],
        "mp_geo_outlier_line_count": v["mp_geo"]["outlier_line_count"],
        "rama_z_returncode": v["rama_z"]["returncode"], "restraints_combined_status": reg["status"],
        "restraints_combined": {
            name: {"outlier_count": item["outlier_count"], "ligand_66F_outlier_count": item["ligand_66F_outlier_count"],
                   "summary_results": item["summary_results"]}
            for name, item in reg["classes"].items()
        },
    }


def restraint_details_from_raw(raw_dir: Path, slot: str) -> dict[str, Any]:
    classes = {}
    for line in (raw_dir / "validation" / slot / "cctbx-restraints.log").read_text(encoding="utf-8").splitlines():
        if not line.strip().startswith("{"):
            continue
        payload = json.loads(line)
        name = payload["restraint_class"]
        summary = payload["summary_results"][""]
        flats = payload.get("flat_results") or []
        record = {"outlier_count": summary["num_outliers"], "total_count": summary["num_total"],
                  "outlier_percent": summary["num_outliers"] / summary["num_total"] * 100.0 if summary["num_total"] else 0.0}
        if flats and name in ("bonds", "angles"):
            worst = max(flats, key=lambda item: item["score"])
            record["min_score"] = min(item["score"] for item in flats)
            record["max_score"] = worst["score"]
            record["worst"] = {
                "atoms": [{"chain": a["chain_id"], "resname": a["resname"], "resseq": a["resseq"].strip(),
                           "atom": a["name"].strip()} for a in worst["atoms_info"]],
                "model": worst["model"], "target": worst["target"], "delta": worst["delta"],
                "sigma": worst["sigma"], "score": worst["score"], "residual": worst["residual"],
            }
        classes[name] = record
    require(classes["bonds"]["min_score"] > 4.0 and classes["angles"]["min_score"] > 4.0,
            f"restraint outlier >4 sigma criterion drift: {slot}")
    return {"criterion": "CCTBX combined-restraints outlier records with score > 4 sigma (minimum reported score > 4.0 for every bond and angle class)",
            "classes": classes}


def rama_z_from_raw(raw_dir: Path, slot: str) -> dict[str, Any]:
    out = {}
    pattern = re.compile(r"(-?\d+\.\d+)\s+\((\d+\.\d+)\),\s+residues:\s+(\d+)")
    for line in (raw_dir / "validation" / slot / "cctbx-rama_z.log").read_text(encoding="utf-8").splitlines():
        if ":" not in line:
            continue
        key = line.split(":", 1)[0].strip()
        if key in ("whole", "helix", "sheet", "loop"):
            match = pattern.search(line.split(":", 1)[1])
            if match:
                out[key] = {"rama_z": float(match.group(1)), "uncertainty": float(match.group(2)),
                            "residues": int(match.group(3))}
    require("whole" in out, f"Rama-Z whole parse failed: {slot}")
    out["interpretation"] = "poor |Rama-Z| > 3; suspicious 2 < |Rama-Z| < 3; good |Rama-Z| < 2"
    return out


def ligand_cctbx_from_raw(raw_dir: Path, slot: str) -> dict[str, Any]:
    lig = load_strict(raw_dir / "validation" / slot / "ligand-cctbx.json")
    rd = load_strict(raw_dir / "validation" / slot / "ligand-rdkit.json")
    require(lig["schema"] == "bace-ligand-cctbx-validation/1" and rd["schema"] == "bace-ligand-rdkit-validation/1",
            f"ligand schema drift: {slot}")
    require(rd["status"] == "passed" and rd["slot_id"] == slot
            and rd["expected_isomeric_inchikey"] == EXPECTED_ISOMERIC_INCHIKEY
            and rd["isomeric_inchikey_from_predicted_3d"] == EXPECTED_ISOMERIC_INCHIKEY
            and rd["isomeric_inchikey_matches_expected"] is True
            and rd["observed_atom_count"] == 28 and rd["observed_atom_names_match_ccd"] is True,
            f"ligand RDKit identity drift: {slot}")
    require(lig["atom_count"] == 28 and lig["expected_heavy_atom_count"] == 28
            and lig["atom_names_match_expected"] is True and lig["elements_match_expected"] is True
            and lig["all_expected_heavy_bonds_present_unique_pairs"] is True
            and lig["topology_bond_count_expected_heavy"] == 30
            and lig["topology_bond_count_evaluated"] == 30
            and lig["chirality_all_centers_match_deposited"] is True,
            f"ligand CCTBX inherited-CCD topology/chirality drift: {slot}")
    return {
        "cctbx": {
            "atom_count": lig["atom_count"], "atom_names_match_expected": lig["atom_names_match_expected"],
            "elements_match_expected": lig["elements_match_expected"],
            "topology_bond_count_expected_heavy": lig["topology_bond_count_expected_heavy"],
            "topology_bond_count_evaluated": lig["topology_bond_count_evaluated"],
            "all_expected_heavy_bonds_present_unique_pairs": lig["all_expected_heavy_bonds_present_unique_pairs"],
            "bond_length_mean_abs_deviation_angstrom": lig["bond_length_mean_abs_deviation_angstrom"],
            "bond_length_max_abs_deviation_angstrom": lig["bond_length_max_abs_deviation_angstrom"],
            "bonds_over_4esd": lig["bonds_over_4esd"], "bonds_over_0.10A": lig["bonds_over_0.10A"],
            "chirality_all_centers_match_deposited": lig["chirality_all_centers_match_deposited"],
            "chirality_centers": [
                {k: c[k] for k in ("centre", "n1", "n2", "n3", "expected_sign", "deposited_sign",
                                   "predicted_sign", "stereocenter_matches_deposited")}
                for c in lig["chirality"]
            ],
        },
        "rdkit": {
            "formula": rd["formula"], "smiles_from_predicted_3d": rd["smiles_from_predicted_3d"],
            "expected_isomeric_inchikey": rd["expected_isomeric_inchikey"],
            "isomeric_inchikey_from_predicted_3d": rd["isomeric_inchikey_from_predicted_3d"],
            "isomeric_inchikey_matches_expected": rd["isomeric_inchikey_matches_expected"],
            "chiral_centers": rd["chiral_centers"], "chirality_center_count": rd["chirality_center_count"],
            "observed_atom_count": rd["observed_atom_count"],
            "observed_atom_names_match_ccd": rd["observed_atom_names_match_ccd"],
        },
    }


def unobserved_ranges_from_raw(raw_dir: Path, pdb: str, target: dict[str, Any]) -> dict[str, Any]:
    sequence = deposited_sequence(raw_dir / "inputs" / f"{pdb}.cif")
    atoms = parse_atoms(raw_dir / "inputs" / f"{pdb}.cif")
    observed = sorted({int(a["label_seq"]) for a in atoms
                       if a["group"] == "ATOM" and (a["chain"] == "A" or a["label_chain"] == "A") and a["label_seq"]})
    offset = int(target["auth_offset_from_label"])
    missing = [index for index in range(1, len(sequence) + 1) if index not in observed]
    ranges = []
    for index in missing:
        if not ranges or index != ranges[-1][-1] + 1:
            ranges.append([index])
        else:
            ranges[-1].append(index)
    terminal = []
    internal = []
    for group in ranges:
        low, high = group[0], group[-1]
        item = {"label_seq": [low, high], "auth_seq": [low + offset, high + offset],
                "sequence": sequence[low - 1:high], "length": len(group)}
        if low == 1:
            item["terminal"] = "N"
            terminal.append(item)
        elif high == len(sequence):
            item["terminal"] = "C"
            terminal.append(item)
        else:
            internal.append(item)
    return {"observed_label_seq_range": [min(observed), max(observed)], "auth_offset_from_label": offset,
            "total_unobserved_residue_count": len(missing), "terminal_ranges": terminal,
            "internal_ranges": internal}


def failed_coordinate_cif_check(raw_dir: Path, targets: dict[str, Any]) -> dict[str, Any]:
    slot = "7D2V_seed20261220"
    pdb = "7D2V"
    path = raw_dir / "failures" / slot / "prediction.cif"
    atoms = parse_atoms(path)
    prot = [a for a in atoms if a["group"] == "ATOM" and (a["chain"] == "A" or a["label_chain"] == "A")]
    lig = [a for a in atoms if a["group"] == "HETATM" and a["comp"] == "66F"]
    all_xyz = np.array([a["xyz"] for a in atoms], dtype=float)
    sequence = deposited_sequence(raw_dir / "inputs" / f"{pdb}.cif")
    by_res = {}
    for atom in prot:
        by_res.setdefault(int(atom["label_seq"]), {})[atom["atom"]] = atom
    seq_model = []
    missing_residues = 0
    missing_atoms = 0
    extra_atoms = 0
    comp_problems = 0
    for index, letter in enumerate(sequence, 1):
        res3 = ONE[letter]
        if index not in by_res:
            seq_model.append("X")
            missing_residues += 1
            continue
        comps = {atom["comp"] for atom in by_res[index].values()}
        seq_model.append(THREE.get(next(iter(comps)), "X") if len(comps) == 1 else "X")
        if comps != {res3}:
            comp_problems += 1
        expected = HEAVY[res3]
        observed = set(by_res[index])
        missing_atoms += len(expected - observed)
        extra_atoms += len(observed - expected)
    expected_atoms = sum(len(HEAVY[ONE[c]]) for c in sequence)
    lig_by_name = {a["atom"]: a for a in lig}
    ref_json = load_strict(raw_dir / "inputs" / f"{pdb}_66F_reference.json")
    ref_coords = {a["atom"]: np.array(a["xyz"], dtype=float) for a in ref_json["atoms"]}
    ref_elements = {a["atom"]: a["element"] for a in ref_json["atoms"]}
    chirality = ligand_chirality(raw_dir, pdb, lig_by_name)
    retention = load_strict(raw_dir / "provenance" / "failure_retention.json")
    rec = next(item for item in retention["failed_slots"] if item["slot_id"] == slot)
    partial = rec["partial_artifacts"]
    require(partial["prediction.cif"]["sha256"] == sha(path), "failed-slot CIF hash drift")
    return {
        "slot_id": slot, "pdb_id": pdb, "target": "BACE1", "seed": 20261220,
        "contract_successful": False, "validated": False, "eligible": False,
        "preserved_coordinate_cif": f"failures/{slot}/prediction.cif",
        "coordinate_cif_sha256": sha(path), "coordinate_cif_bytes": path.stat().st_size,
        "all_coordinates_finite": bool(np.isfinite(all_xyz).all()),
        "atom_count_total": len(atoms), "protein_atom_count": len(prot), "ligand_atom_count": len(lig),
        "expected_residue_count": len(sequence), "protein_residue_count": len(by_res),
        "expected_protein_heavy_atom_count": expected_atoms, "missing_residue_count": missing_residues,
        "protein_atom_missing_count": missing_atoms, "protein_atom_extra_count": extra_atoms,
        "protein_residue_problem_count": comp_problems,
        "sequence_exact_match": "".join(seq_model) == sequence and comp_problems == 0 and missing_residues == 0,
        "protein_atom_inventory_exact": len(prot) == expected_atoms and missing_atoms == 0 and extra_atoms == 0 and comp_problems == 0,
        "ligand_atom_names_match_reference": set(lig_by_name) == set(ref_coords),
        "ligand_elements_match_reference": set(lig_by_name) == set(ref_coords)
                                          and all(lig_by_name[n]["element"] == ref_elements[n] for n in lig_by_name),
        "ligand_chirality_matches_deposited": bool(chirality["matches_deposited"]
                                                   and chirality["fourth_neighbor_triple_consistent"]),
        "confidence_array_truncated": bool(rec.get("confidence_array_truncated_not_zip", False)),
        "confidence_array_error": "BadZipFile: File is not a zip file" if rec.get("confidence_array_truncated_not_zip") else None,
        "confidence_array_sha256": partial["confidence-arrays.npz"]["sha256"],
        "confidence_array_bytes": partial["confidence-arrays.npz"]["bytes"],
        "inference_stage_passed": bool(rec.get("inference_stage_passed", False)),
        "output_serialization_timed_out": bool(rec.get("output_serialization_timed_out", False)),
        "note": "Complete finite full-inventory coordinate CIF from a contract technical failure; unvalidated and ineligible; not counted among the 4 successful validated models.",
    }


def directional_iptm_summary(confidence: dict[str, Any]) -> dict[str, Any]:
    per_slot = {}
    for slot in SUCCESS_SLOTS:
        entry = confidence["successful_slots"][slot]["directional_iptm"]
        per_slot[slot] = {"matrix": entry["matrix"], "entry_0_1": entry["entry_0_1"],
                          "entry_1_0": entry["entry_1_0"], "entry_0_0": entry["entry_0_0"],
                          "entry_1_1": entry["entry_1_1"]}
    def bounds(key: str) -> dict[str, float]:
        vals = [per_slot[slot][key] for slot in SUCCESS_SLOTS]
        return {"min": min(vals), "max": max(vals)}
    return {
        "chain_order": ["0=receptor entity 0", "1=ligand 66F entity 1"],
        "definition": "ESMFold2 pair_chains_iptm[c1,c2] = max over rows in chain c2 of mean over columns in chain c1; scalar iptm equals max off-diagonal entry [1,0]",
        "per_slot": per_slot,
        "ranges": {"pair_chains_iptm_0_1": bounds("entry_0_1"), "pair_chains_iptm_1_0": bounds("entry_1_0"),
                   "pair_chains_iptm_0_0": bounds("entry_0_0"), "pair_chains_iptm_1_1": bounds("entry_1_1")},
        "not_accuracy": True,
    }


def recompute_model(raw_dir: Path, targets: dict[str, Any], pdb: str, slot: str,
                    native_inventory: dict[str, Any], reports: dict[str, Any]
                    ) -> tuple[dict[str, Any], dict[int, np.ndarray], dict[str, np.ndarray]]:
    pred_path = raw_dir / "predictions" / slot / "prediction.cif"
    pred_atoms = parse_atoms(pred_path)
    target = targets["targets"][pdb]
    seq = deposited_sequence(raw_dir / "inputs" / f"{pdb}.cif")
    require(seq == target["deposited_entity_sequence_one_letter"], f"target sequence drift: {pdb}")
    dep_atoms = parse_atoms(raw_dir / "inputs" / f"{pdb}.cif")
    dep_ca = deposited_ca_map(dep_atoms)
    prot = [a for a in pred_atoms if a["group"] == "ATOM" and (a["chain"] == "A" or a["label_chain"] == "A")]
    lig = [a for a in pred_atoms if a["group"] == "HETATM" and a["comp"] == "66F"]
    all_xyz = np.array([a["xyz"] for a in pred_atoms], dtype=float)
    by_res: dict[int, dict[str, dict[str, Any]]] = {}
    for atom in prot:
        require(atom["label_seq"], f"missing label_seq: {slot}")
        by_res.setdefault(int(atom["label_seq"]), {})[atom["atom"]] = atom
    seq_model = []
    missing_residues = 0
    missing_atoms = {}
    extra_atoms = {}
    comp_problems = []
    for index, letter in enumerate(seq, 1):
        res3 = ONE[letter]
        if index not in by_res:
            seq_model.append("X")
            missing_residues += 1
            continue
        comps = {atom["comp"] for atom in by_res[index].values()}
        seq_model.append(THREE.get(next(iter(comps)), "X") if len(comps) == 1 else "X")
        if comps != {res3}:
            comp_problems.append(index)
        expected = HEAVY[res3]
        observed = set(by_res[index])
        if expected - observed:
            missing_atoms[str(index)] = sorted(expected - observed)
        if observed - expected:
            extra_atoms[str(index)] = sorted(observed - expected)
    seq_from_model = "".join(seq_model)
    expected_atom_count = sum(len(HEAVY[ONE[c]]) for c in seq)
    sequence_exact = seq_from_model == seq and not comp_problems
    atom_inventory_exact = len(prot) == expected_atom_count and not missing_atoms and not extra_atoms and not comp_problems
    lig_by_name = {a["atom"]: a for a in lig}
    ref_json = load_strict(raw_dir / "inputs" / f"{pdb}_66F_reference.json")
    ref_coords = {a["atom"]: np.array(a["xyz"], dtype=float) for a in ref_json["atoms"]}
    ref_elements = {a["atom"]: a["element"] for a in ref_json["atoms"]}
    lig_names_ok = set(lig_by_name) == set(ref_coords)
    lig_elements_ok = lig_names_ok and all(lig_by_name[n]["element"] == ref_elements[n] for n in lig_by_name)
    lig_chirality = ligand_chirality(raw_dir, pdb, lig_by_name)
    require(lig_chirality["matches_deposited"] and lig_chirality["fourth_neighbor_triple_consistent"],
            f"ligand chirality mismatch: {slot}")
    rdkit = rdkit_verify_ligand(raw_dir, pdb, lig_by_name)
    require(rdkit is not None, f"RDKit recomputation required: {slot}")
    preserved_rdkit = load_strict(raw_dir / "validation" / slot / "ligand-rdkit.json")
    require(rdkit["formula"] == preserved_rdkit["formula"],
            f"RDKit recomputed formula mismatch vs preserved ligand-rdkit.json: {slot}")
    require(rdkit["smiles"] == preserved_rdkit["smiles_from_predicted_3d"],
            f"RDKit recomputed SMILES mismatch vs preserved ligand-rdkit.json: {slot}")
    require(rdkit["chiral_centers"] == preserved_rdkit["chiral_centers"]
            and rdkit["chirality_center_count"] == preserved_rdkit["chirality_center_count"],
            f"RDKit recomputed chiral centers mismatch vs preserved ligand-rdkit.json: {slot}")
    require(rdkit["observed_atom_count"] == preserved_rdkit["observed_atom_count"] == 28,
            f"RDKit atom count mismatch vs preserved ligand-rdkit.json: {slot}")
    require(rdkit["isomeric_inchikey"] == preserved_rdkit["isomeric_inchikey_from_predicted_3d"] == EXPECTED_ISOMERIC_INCHIKEY,
            f"RDKit recomputed InChIKey mismatch: {slot}")
    pred_ca = {int(a["label_seq"]): a["xyz"] for a in prot if a["atom"] == "CA" and a["label_seq"]}
    common = sorted(set(pred_ca) & set(dep_ca))
    P = np.array([pred_ca[i] for i in common], dtype=float)
    Q = np.array([dep_ca[i] for i in common], dtype=float)
    R, tvec = kabsch(P, Q)
    aligned_ca = {i: pred_ca[i] @ R.T + tvec for i in pred_ca}
    global_ca_rmsd = rmsd(P @ R.T + tvec, Q)
    chain_breaks_gt5 = sum(1 for i in range(1, len(seq)) if i in pred_ca and i + 1 in pred_ca
                           and dist(pred_ca[i], pred_ca[i + 1]) > 5.0)
    chain_breaks_lt25 = sum(1 for i in range(1, len(seq)) if i in pred_ca and i + 1 in pred_ca
                            and dist(pred_ca[i], pred_ca[i + 1]) < 2.5)
    offset = int(target["auth_offset_from_label"])
    def pred_atom(label_seq: int, atom_name: str) -> np.ndarray | None:
        atom = by_res.get(label_seq, {}).get(atom_name)
        return atom["xyz"] if atom else None
    a, b = target["catalytic_dyad"]
    def pair(x_name: str, y_name: str) -> dict[str, float | None]:
        pa, pb = pred_atom(int(a["label_seq"]), x_name), pred_atom(int(b["label_seq"]), y_name)
        da = deposited_atom(dep_atoms, int(a["label_seq"]), x_name)
        db = deposited_atom(dep_atoms, int(b["label_seq"]), y_name)
        return {"pred": dist(pa, pb) if pa is not None and pb is not None else None,
                "dep": dist(da, db) if da is not None and db is not None else None}
    cg_cg = pair("CG", "CG")
    ca_ca = pair("CA", "CA")
    min_coo = min([pair(x, y) for x in ("OD1", "OD2") for y in ("OD1", "OD2")],
                  key=lambda x: x["pred"] if x["pred"] is not None else 1e9)
    max_dyad_diff = max(abs(cg_cg["pred"] - cg_cg["dep"]), abs(min_coo["pred"] - min_coo["dep"]))
    lig_aligned = {name: atom["xyz"] @ R.T + tvec for name, atom in lig_by_name.items()}
    names = sorted(set(lig_aligned) & set(ref_coords))
    P_lig = np.array([lig_aligned[n] for n in names], dtype=float)
    Q_lig = np.array([ref_coords[n] for n in names], dtype=float)
    per_atom = np.sqrt(np.sum((P_lig - Q_lig) ** 2, axis=1))
    ligand_aux = {
        "method": "receptor chain-A CA Kabsch alignment; direct same-atom-name heavy-atom comparison; no symmetry remapping; AUXILIARY ONLY because O11/O12 are symmetry-equivalent sulfone oxygens",
        "atom_count": len(names), "rmsd_angstrom": rmsd(P_lig, Q_lig),
        "centroid_distance_angstrom": dist(P_lig.mean(0), Q_lig.mean(0)),
        "max_deviation_angstrom": float(per_atom.max()), "auxiliary_only": True,
    }
    primary_rmsd, primary_swap, primary_max, mapped_lig = optimal_sulfone_map(lig_aligned, ref_coords)
    ligand_primary = {
        "method": "receptor chain-A CA Kabsch alignment; optimal O11/O12 sulfone-oxygen mapping chosen by minimum all-28-heavy-atom RMSD; PRIMARY",
        "symmetry_equivalence": "O11 and O12 are the two symmetry-equivalent sulfone oxygens on S5",
        "atom_count": len(names), "swap_O11_O12": primary_swap,
        "mapping": {"O11": "O12" if primary_swap else "O11", "O12": "O11" if primary_swap else "O12"},
        "rmsd_angstrom": primary_rmsd, "centroid_distance_angstrom": dist(P_lig.mean(0), Q_lig.mean(0)),
        "max_deviation_angstrom": primary_max, "primary": True,
    }
    conf_doc = load_strict(raw_dir / "inputs" / "66F_conformer_references.json")
    conf_refs = {
        "ccd_Ideal": {n: np.array(xyz, dtype=float) for n, xyz in conf_doc["ccd_conformers"]["Ideal"]["atoms"].items()},
        "ccd_Model": {n: np.array(xyz, dtype=float) for n, xyz in conf_doc["ccd_conformers"]["Model"]["atoms"].items()},
        "ccd_Computed": {n: np.array(xyz, dtype=float) for n, xyz in conf_doc["ccd_conformers"]["Computed"]["atoms"].items()},
        "5HU1_A": {n: np.array(xyz, dtype=float) for n, xyz in conf_doc["five_hu1_chains"]["A"]["atoms"].items()},
        "5HU1_B": {n: np.array(xyz, dtype=float) for n, xyz in conf_doc["five_hu1_chains"]["B"]["atoms"].items()},
        "native_7D2V": ref_coords if pdb == "7D2V" else {a_["atom"]: np.array(a_["xyz"], dtype=float) for a_ in load_strict(raw_dir / "inputs" / "7D2V_66F_reference.json")["atoms"]},
        "native_7D5B": ref_coords if pdb == "7D5B" else {a_["atom"]: np.array(a_["xyz"], dtype=float) for a_ in load_strict(raw_dir / "inputs" / "7D5B_66F_reference.json")["atoms"]},
    }
    conf_refs["own_native"] = conf_refs["native_" + pdb]
    conf_refs["other_native"] = conf_refs["native_" + ("7D5B" if pdb == "7D2V" else "7D2V")]
    conformer_leakage = {name: ligand_only_kabsch_compare(lig_aligned, refmap) for name, refmap in conf_refs.items()}
    prot_by_res_aligned = {}
    for atom in prot:
        if atom["label_seq"]:
            prot_by_res_aligned.setdefault(int(atom["label_seq"]), {})[atom["atom"]] = atom["xyz"] @ R.T + tvec
    target_contacts = native_inventory["targets"][pdb]
    cutoff = float(target_contacts["contact_cutoff_angstrom"])
    native_recovery = {}
    for state, contacts in target_contacts["state_contact_inventories"].items():
        primary_recovered = 0
        auxiliary_recovered = 0
        evaluated = 0
        changed = []
        for contact in contacts:
            rec = contact["receptor"]
            lig_name = contact["ligand_atom"]
            pa = prot_by_res_aligned.get(int(rec["resseq"]) - offset, {}).get(rec["atom"])
            pl_primary = mapped_lig.get(lig_name)
            pl_aux = lig_aligned.get(lig_name)
            if pa is None or pl_primary is None or pl_aux is None:
                continue
            evaluated += 1
            primary_ok = dist(pa, pl_primary) <= cutoff
            auxiliary_ok = dist(pa, pl_aux) <= cutoff
            if primary_ok:
                primary_recovered += 1
            if auxiliary_ok:
                auxiliary_recovered += 1
            if primary_ok != auxiliary_ok:
                mapped_atom = "O12" if lig_name == "O11" and primary_swap else ("O11" if lig_name == "O12" and primary_swap else lig_name)
                changed.append({
                    "receptor": f"{rec['resseq']}:{rec['resname']}:{rec['atom']}",
                    "native_ligand_atom": lig_name, "primary_ligand_atom": mapped_atom,
                    "same_name_distance_angstrom": dist(pa, pl_aux),
                    "primary_distance_angstrom": dist(pa, pl_primary),
                })
        native_recovery[state] = {
            "contact_cutoff_angstrom": cutoff, "native_contact_count": len(contacts),
            "evaluated_pair_count": evaluated, "recovered_count": primary_recovered,
            "recovered_fraction": primary_recovered / len(contacts) if contacts else None,
            "recovered_count_same_name_auxiliary": auxiliary_recovered,
            "recovered_fraction_same_name_auxiliary": auxiliary_recovered / len(contacts) if contacts else None,
            "changed_contacts_vs_same_name": changed, "primary_mapping": "optimal O11/O12",
        }
    required_pairs = reports[pdb]["required_catalytic_contacts"]
    req_recovered = 0
    for contact in required_pairs:
        rec = contact["receptor"]
        lig_name = contact["ligand_atom"]
        pa = prot_by_res_aligned.get(int(rec["resseq"]) - offset, {}).get(rec["atom"])
        pl = mapped_lig[lig_name]
        if dist(pa, pl) <= float(contact["recovery_cutoff_angstrom"]):
            req_recovered += 1
    rec_coords = np.array([a_["xyz"] for a_ in prot], dtype=float)
    lig_coords = np.array([a_["xyz"] for a_ in lig], dtype=float)
    D = np.linalg.norm(rec_coords[:, None, :] - lig_coords[None, :, :], axis=2)
    pocket = {
        "predicted_receptor_ligand_atom_pairs_le_4_5A": int((D <= 4.5).sum()),
        "predicted_receptor_ligand_clash_pairs_lt_2_2A": int((D < 2.2).sum()),
        "predicted_contacting_receptor_residue_count": len({int(prot[i]["label_seq"])
                                                             for i in np.where((D <= 4.5).any(axis=1))[0]}),
        "predicted_ligand_atoms_with_receptor_within_5A": int((D <= 5.0).any(axis=0).sum()),
        "predicted_ligand_atom_count": len(lig_coords),
        "predicted_min_receptor_ligand_heavy_atom_distance_angstrom": float(D.min()),
    }
    loops = []
    for loop_range in target["missing_loop_ranges"]:
        low, high = loop_range["label_seq"]
        coords = np.array([pred_ca[i] for i in range(low, high + 1) if i in pred_ca], dtype=float)
        aligned_loop = coords @ R.T + tvec
        chord = coords[-1] - coords[0]
        nearby = [dep_ca[ii] for ii in range(max(1, low - 3), min(len(seq), high + 3) + 1)
                  if ii in dep_ca and ii not in range(low, high + 1)]
        loops.append({
            "label_seq": loop_range["label_seq"], "auth_seq": loop_range["auth_seq"],
            "sequence": loop_range["sequence"], "observed_pred_residue_count": len(coords),
            "end_to_end_ca_angstrom": float(np.linalg.norm(chord)),
            "radius_gyration_angstrom": float(np.sqrt(np.mean(np.sum((coords - coords.mean(0)) ** 2, axis=1)))),
            "min_pred_loop_centroid_to_deposited_nearby_ca_angstrom": min(dist(aligned_loop.mean(0), x) for x in nearby),
            "descriptive_only_no_deposited_loop_coordinates": True,
        })
    prediction_sha = sha(pred_path)
    cctbx = cctbx_from_raw(raw_dir, slot, prediction_sha)
    cctbx["restraint_outlier_details"] = restraint_details_from_raw(raw_dir, slot)
    cctbx["rama_z"] = rama_z_from_raw(raw_dir, slot)
    cctbx["chiral_denominators"] = {
        "num_chiral_centers": cctbx["chiral_validation"]["num_chiral_centers"],
        "num_total": cctbx["chiral_validation"]["num_total"],
        "num_outliers": cctbx["chiral_validation"]["num_outliers"],
        "num_handedness_outliers": cctbx["chiral_validation"]["num_handedness_outliers"],
        "num_tetrahedral_outliers": cctbx["chiral_validation"]["num_tetrahedral_outliers"],
    }
    cctbx["omegalyze_summary"] = cctbx["omegalyze"]
    lig_raw = ligand_cctbx_from_raw(raw_dir, slot)
    expected_triple = ("C1", "C4", "N8")
    require(set(expected_triple) <= set(lig_chirality["neighbors_sorted"]),
            f"ligand CCTBX chirality neighbor triple drift: {slot}")
    dep_triple_sign = sign(signed_triple(ref_coords[lig_chirality["center"]],
                                         ref_coords[expected_triple[0]],
                                         ref_coords[expected_triple[1]],
                                         ref_coords[expected_triple[2]]))
    pred_triple_sign = sign(signed_triple(lig_by_name[lig_chirality["center"]]["xyz"],
                                          lig_by_name[expected_triple[0]]["xyz"],
                                          lig_by_name[expected_triple[1]]["xyz"],
                                          lig_by_name[expected_triple[2]]["xyz"]))
    require(dep_triple_sign == lig_chirality["deposited_sign"]
            and pred_triple_sign == lig_chirality["predicted_sign"]
            and dep_triple_sign == pred_triple_sign,
            f"ligand CCTBX chirality recomputed triple sign drift: {slot}")
    expected_cctbx_centers = [{
        "centre": lig_chirality["center"],
        "n1": expected_triple[0],
        "n2": expected_triple[1],
        "n3": expected_triple[2],
        "expected_sign": "positiv" if lig_chirality["deposited_sign"] > 0 else "negativ",
        "deposited_sign": lig_chirality["deposited_sign"],
        "predicted_sign": lig_chirality["predicted_sign"],
        "stereocenter_matches_deposited": lig_chirality["matches_deposited"],
    }]
    actual_cctbx_centers = [{
        "centre": c["centre"], "n1": c["n1"], "n2": c["n2"], "n3": c["n3"],
        "expected_sign": c["expected_sign"], "deposited_sign": c["deposited_sign"],
        "predicted_sign": c["predicted_sign"],
        "stereocenter_matches_deposited": c["stereocenter_matches_deposited"],
    } for c in lig_raw["cctbx"]["chirality_centers"]]
    require(actual_cctbx_centers == expected_cctbx_centers
            and all(c["stereocenter_matches_deposited"] is True for c in actual_cctbx_centers),
            f"ligand CCTBX chirality centers mismatch recomputed signs/matches: {slot}")
    model = {
        "slot_id": slot, "pdb_id": pdb, "target": target["target"], "prediction_sha256": prediction_sha,
        "all_coordinates_finite": bool(np.isfinite(all_xyz).all()),
        "pred_atom_count_total": len(pred_atoms), "pred_protein_atom_count": len(prot),
        "pred_ligand_atom_count": len(lig), "expected_residue_count": len(seq),
        "protein_residue_count": len(by_res), "missing_residue_count": missing_residues,
        "expected_protein_heavy_atom_count": expected_atom_count,
        "protein_atom_inventory_exact": atom_inventory_exact,
        "protein_atom_missing_count": len(missing_atoms), "protein_atom_extra_count": len(extra_atoms),
        "protein_residue_problem_count": len(comp_problems), "predicted_sequence": seq_from_model,
        "sequence_exact_match": sequence_exact, "ligand_expected_atom_count": len(ref_coords),
        "ligand_observed_atom_count": len(lig), "ligand_atom_names_match_reference": lig_names_ok,
        "ligand_elements_match_reference": lig_elements_ok, "ligand_chirality": lig_chirality,
        "ligand_cctbx": lig_raw["cctbx"], "ligand_rdkit": lig_raw["rdkit"],
        "alignment": {
            "method": "Kabsch superposition of predicted chain-A C-alpha residues 1..N onto deposited observed chain-A C-alpha atoms (highest occupancy, blank-before-alphabetical altloc); transform applied to entire predicted complex",
            "kabsch_R": R.tolist(), "kabsch_t": tvec.tolist(), "common_residues": common,
        },
        "gross_fold": {"global_ca_rmsd_angstrom": global_ca_rmsd,
                       "global_ca_rmsd_common_residues": len(common),
                       "chain_break_count_ca_ca_gt_5A": chain_breaks_gt5,
                       "chain_break_count_ca_ca_lt_2_5A": chain_breaks_lt25,
                       "deposited_observed_ca_count": len(dep_ca)},
        "catalytic_dyad": {"residues": target["catalytic_dyad"], "cg_cg": cg_cg, "ca_ca": ca_ca,
                            "min_coo": min_coo,
                            "max_abs_cg_cg_or_min_coo_difference_angstrom": max_dyad_diff},
        "ligand_same_frame_auxiliary_only": ligand_aux,
        "ligand_primary_optimal_sulfone": ligand_primary,
        "ligand_conformer_leakage": conformer_leakage,
        "native_contact_recovery": native_recovery,
        "required_catalytic_contacts": {"total": len(required_pairs), "recovered": req_recovered,
                                         "all_recovered": req_recovered == len(required_pairs),
                                         "primary_mapping": "optimal O11/O12"},
        "pocket_plausibility": pocket, "missing_loop_conformations": loops, "cctbx": cctbx,
    }
    model["rdkit_recomputed"] = rdkit
    return model, aligned_ca, lig_aligned


def assert_expected_model(slot: str, model: dict[str, Any]) -> None:
    e = EXPECTED_MODELS[slot]
    require(model["pdb_id"] == e["pdb_id"] and model["target"] == e["target"], f"model identity drift: {slot}")
    for key in ("pred_atom_count_total", "pred_protein_atom_count", "pred_ligand_atom_count",
                "expected_residue_count", "protein_residue_count", "expected_protein_heavy_atom_count"):
        require(model[key] == e[key], f"model count drift: {slot} {key}")
    require(model["all_coordinates_finite"] and model["sequence_exact_match"]
            and model["protein_atom_inventory_exact"] and model["ligand_atom_names_match_reference"]
            and model["ligand_elements_match_reference"] and model["ligand_chirality"]["matches_deposited"]
            and model["ligand_chirality"]["fourth_neighbor_triple_consistent"]
            and model["ligand_rdkit"]["isomeric_inchikey_matches_expected"],
            f"model identity flag drift: {slot}")
    require(close(model["gross_fold"]["global_ca_rmsd_angstrom"], e["global_ca_rmsd_angstrom"], 1e-8)
            and model["gross_fold"]["global_ca_rmsd_common_residues"] == e["common_ca_count"],
            f"global CA RMSD drift: {slot}")
    lp = model["ligand_primary_optimal_sulfone"]
    la = model["ligand_same_frame_auxiliary_only"]
    require(close(lp["rmsd_angstrom"], e["ligand_primary_rmsd"], 1e-8)
            and close(lp["max_deviation_angstrom"], e["ligand_primary_max"], 1e-8)
            and lp["swap_O11_O12"] == e["ligand_primary_swap"]
            and close(lp["centroid_distance_angstrom"], e["ligand_centroid"], 1e-8),
            f"primary O11/O12 ligand metric drift: {slot}")
    require(close(la["rmsd_angstrom"], e["ligand_aux_rmsd"], 1e-8)
            and close(la["max_deviation_angstrom"], e["ligand_aux_max"], 1e-8)
            and la.get("auxiliary_only") is True,
            f"auxiliary same-name ligand metric drift: {slot}")
    require(lp["rmsd_angstrom"] <= la["rmsd_angstrom"] + 1e-12
            and lp["max_deviation_angstrom"] <= la["max_deviation_angstrom"] + 1e-12,
            f"primary metric exceeds auxiliary optimum: {slot}")
    dyad = model["catalytic_dyad"]
    require(close(dyad["cg_cg"]["pred"], e["dyad_cg_cg_pred"], 1e-8)
            and close(dyad["cg_cg"]["dep"], e["dyad_cg_cg_dep"], 1e-8)
            and close(dyad["min_coo"]["pred"], e["dyad_min_coo_pred"], 1e-8)
            and close(dyad["min_coo"]["dep"], e["dyad_min_coo_dep"], 1e-8)
            and close(dyad["ca_ca"]["pred"], e["dyad_ca_ca_pred"], 1e-8)
            and close(dyad["ca_ca"]["dep"], e["dyad_ca_ca_dep"], 1e-8)
            and close(dyad["max_abs_cg_cg_or_min_coo_difference_angstrom"], e["dyad_max_abs_diff"], 1e-8)
            and dyad["max_abs_cg_cg_or_min_coo_difference_angstrom"] <= 0.0511,
            f"catalytic dyad metric/tolerance drift: {slot}")
    require(set(model["native_contact_recovery"]) == set(e["native_recovery"]), f"native contact state set drift: {slot}")
    for state, wanted in e["native_recovery"].items():
        got = model["native_contact_recovery"][state]
        require(got["native_contact_count"] == wanted["native"]
                and got["recovered_count"] == wanted["primary_recovered"]
                and close(got["recovered_fraction"], wanted["primary_fraction"], 1e-12)
                and got["recovered_count_same_name_auxiliary"] == wanted["aux_recovered"]
                and close(got["recovered_fraction_same_name_auxiliary"], wanted["aux_fraction"], 1e-12)
                and len(got["changed_contacts_vs_same_name"]) == wanted["changed_count"]
                and got["evaluated_pair_count"] == wanted["native"],
                f"native contact recovery drift: {slot} {state}")
    require((model["required_catalytic_contacts"]["recovered"], model["required_catalytic_contacts"]["total"]) == e["required_catalytic"],
            f"catalytic contact recovery drift: {slot}")
    pocket = model["pocket_plausibility"]
    require(pocket["predicted_receptor_ligand_atom_pairs_le_4_5A"] == e["pocket_pairs"]
            and pocket["predicted_receptor_ligand_clash_pairs_lt_2_2A"] == e["pocket_clashes"]
            and pocket["predicted_contacting_receptor_residue_count"] == e["contacting_residues"]
            and close(pocket["predicted_min_receptor_ligand_heavy_atom_distance_angstrom"], e["min_distance"], 1e-8),
            f"pocket plausibility drift: {slot}")
    for ref, wanted in e["conformer_leakage"].items():
        got = model["ligand_conformer_leakage"][ref]
        require(close(got["rmsd_angstrom"], wanted[0], 1e-8)
                and close(got["max_deviation_angstrom"], wanted[1], 1e-8)
                and got["swap_O11_O12"] == wanted[2],
                f"ligand conformer leakage drift: {slot} {ref}")
    if model.get("rdkit_recomputed") is not None:
        require(model["rdkit_recomputed"]["isomeric_inchikey_matches_expected"] is True,
                f"RDKit recomputed ligand identity drift: {slot}")
        require(model["rdkit_recomputed"]["isomeric_inchikey"] == model["ligand_rdkit"]["isomeric_inchikey_from_predicted_3d"],
                f"RDKit vs preserved InChIKey drift: {slot}")
    c = model["cctbx"]
    lig_c = model["ligand_cctbx"]
    profile = EXPECTED_LIGAND_66F_RESTRAINT_PROFILE[slot]
    require(lig_c["bonds_over_4esd"] == profile["bond_outliers"]
            == c["restraints_combined"]["bonds"]["ligand_66F_outlier_count"]
            and c["restraints_combined"]["dihedrals"]["ligand_66F_outlier_count"] == profile["dihedral_outliers"]
            and c["restraints_combined"]["planarities"]["ligand_66F_outlier_count"] == profile["planarity_outliers"]
            and close(lig_c["bond_length_max_abs_deviation_angstrom"],
                      profile["max_bond_deviation_angstrom"], 1e-8),
            f"ligand 66F CCTBX restraint outlier profile drift: {slot}")
    require(close(c["clashscore2"]["clashscore"], e["clashscore2"], 1e-9)
            and c["clashscore2"]["num_clashes"] == e["num_clashes"],
            f"CCTBX clashscore drift: {slot}")
    require(close(c["ramalyze"]["favored_percentage"], e["rama_favored"], 1e-9)
            and c["ramalyze"]["num_outliers"] == e["rama_outliers"]
            and c["ramalyze"]["num_residues"] == e["rama_residues"],
            f"CCTBX Rama drift: {slot}")
    require(close(c["rotalyze"]["favored_percentage"], e["rotamer_favored"], 1e-9)
            and c["rotalyze"]["num_outliers"] == e["rotamer_outliers"]
            and c["rotalyze"]["num_residues"] == e["rotamer_residues"],
            f"CCTBX rotamer drift: {slot}")
    require(c["cbetadev"]["num_outliers"] == e["cbeta_outliers"]
            and c["chiral_validation"]["num_outliers"] == e["chiral_outliers"]
            and c["chiral_validation"]["num_total"] == e["chiral_total"]
            and c["chiral_denominators"]["num_chiral_centers"] == e["chiral_centers"]
            and c["cablam"]["num_cablam_outliers"] == e["cablam_outliers"]
            and c["cablam"]["num_residues"] == e["cablam_residues"]
            and c["mp_geo_outlier_line_count"] == e["mp_geo_outlier_line_count"],
            f"CCTBX outlier/denominator drift: {slot}")
    for name, count in e["restraints_outliers"].items():
        require(c["restraints_combined"][name]["outlier_count"] == count,
                f"CCTBX combined restraint outlier drift: {slot} {name}")
    bonds = c["restraint_outlier_details"]["classes"]["bonds"]
    angles = c["restraint_outlier_details"]["classes"]["angles"]
    require(bonds["outlier_count"] == e["bond_outliers"] and bonds["total_count"] == e["bond_total"]
            and close(bonds["outlier_percent"], e["bond_percent"], 1e-9)
            and close(bonds["worst"]["score"], e["worst_bond_score"], 1e-9)
            and close(bonds["worst"]["model"], e["worst_bond_model"], 1e-9)
            and close(bonds["worst"]["target"], e["worst_bond_target"], 1e-9)
            and [(a["resname"], a["resseq"], a["atom"]) for a in bonds["worst"]["atoms"]] == [tuple(x) for x in e["worst_bond_atoms"]]
            and angles["outlier_count"] == e["angle_outliers"] and angles["total_count"] == e["angle_total"]
            and bonds["min_score"] > 4.0 and angles["min_score"] > 4.0,
            f"bond/angle outlier detail drift: {slot}")
    require(close(c["rama_z"]["whole"]["rama_z"], e["rama_z_whole"], 1e-9)
            and c["rama_z"]["whole"]["residues"] == e["rama_z_residues"]
            and c["omegalyze_summary"] == e["omega"],
            f"Rama-Z/Omegalyze drift: {slot}")
    ligc = model["ligand_cctbx"]
    require(close(ligc["bond_length_mean_abs_deviation_angstrom"], e["ligand_bond_mean"], 1e-9)
            and close(ligc["bond_length_max_abs_deviation_angstrom"], e["ligand_bond_max"], 1e-9)
            and ligc["bonds_over_4esd"] == e["ligand_bonds_over_4esd"]
            and ligc["bonds_over_0.10A"] == e["ligand_bonds_over_0_10A"]
            and ligc["chirality_all_centers_match_deposited"] is True,
            f"ligand CCTBX geometry drift: {slot}")
def cross_check_runs_index(raw_dir: Path) -> None:
    runs_index = load_strict(raw_dir / "provenance" / "runs-index.json")
    failure_retention = load_strict(raw_dir / "provenance" / "failure_retention.json")
    entries = {e["slot_id"]: e for e in runs_index["entries"]}
    require(len(entries) == 6 and set(entries) == {row[0] for row in EXPECTED_SLOTS},
            "runs-index slot inventory drift")
    failed_by_slot = {f["slot_id"]: f for f in failure_retention["failed_slots"]}
    confidence = load_strict(raw_dir / "provenance" / "confidence_arrays.json")
    for slot, pdb, target, seed, status, reason, *_ in EXPECTED_SLOTS:
        entry = entries[slot]
        wrapper = entry["wrapper"]
        require(entry["pdb_id"] == pdb and entry["target"] == target and entry["seed"] == seed
                and entry["status"] == status and entry.get("reason") == reason
                and entry["attempt_number"] == 1,
                f"runs-index slot drift: {slot}")
        if status == "success":
            slot_status = load_strict(raw_dir / "validation" / slot / "slot-status.json")
            require(slot_status["slot_id"] == slot and slot_status["pdb_id"] == pdb
                    and slot_status["target"] == target and slot_status["seed"] == seed
                    and slot_status["status"] == "success"
                    and slot_status["technical_failure"] is False and slot_status["reason"] is None,
                    f"success slot-status identity/status drift: {slot}")
            require(entry["technical_failure"] is False,
                    f"runs-index success technical_failure drift: {slot}")
            require(wrapper["returncode"] == 0 and wrapper["timed_out"] is False
                    and wrapper["terminated_reason"] is None
                    and wrapper["memory_limit_exceeded"] is False,
                    f"runs-index success wrapper status drift: {slot}")
            status_wrapper = slot_status["wrapper"]
            require(status_wrapper["returncode"] == 0 and status_wrapper["timed_out"] is False
                    and status_wrapper["terminated_reason"] is None
                    and status_wrapper["memory_limit_exceeded"] is False,
                    f"success slot-status wrapper status drift: {slot}")
            require(wrapper["returncode"] == status_wrapper["returncode"]
                    and wrapper["timed_out"] == status_wrapper["timed_out"]
                    and wrapper["terminated_reason"] == status_wrapper["terminated_reason"],
                    f"runs-index/slot-status wrapper drift: {slot}")
            expected_prediction = f"{EXTERNAL_ROOT}/runs/{slot}/prediction.cif"
            require(entry["prediction_cif"] == expected_prediction
                    and slot_status["prediction_cif"] == expected_prediction,
                    f"runs-index/slot-status prediction_cif path drift: {slot}")
            child = entry["child_result"]
            status_child = slot_status["child_result"]
            require(isinstance(child, dict) and isinstance(status_child, dict) and child == status_child,
                    f"runs-index/slot-status child_result drift: {slot}")
            hashes = child["output_hashes"]
            require(isinstance(hashes, dict) and "prediction.cif" in hashes
                    and all(valid_hash(value) for value in hashes.values()),
                    f"runs-index success output_hashes shape drift: {slot}")
            require(hashes["prediction.cif"] == sha(raw_dir / "predictions" / slot / "prediction.cif"),
                    f"runs-index prediction.cif hash drift: {slot}")
            if "output-inspection.json" in hashes:
                require(hashes["output-inspection.json"]
                        == sha(raw_dir / "validation" / slot / "output-inspection.json"),
                        f"runs-index output-inspection hash drift: {slot}")
            if "confidence-arrays.npz" in hashes:
                require(hashes["confidence-arrays.npz"]
                        == confidence["successful_slots"][slot]["sha256"],
                        f"runs-index confidence hash drift: {slot}")
        else:
            require(entry["technical_failure"] is True,
                    f"runs-index failure technical_failure drift: {slot}")
            require(wrapper["returncode"] == -15 and wrapper["timed_out"] is True
                    and wrapper["terminated_reason"] == "wall_timeout"
                    and wrapper["memory_limit_exceeded"] is False,
                    f"runs-index failure wrapper timeout metadata drift: {slot}")
            require(entry.get("prediction_cif") is None and entry.get("child_result") is None
                    and entry.get("child_failure") is None,
                    f"runs-index failure prediction/child metadata drift: {slot}")
            require(slot in failed_by_slot, f"failure retention missing: {slot}")
            f = failed_by_slot[slot]
            require(f["pdb_id"] == pdb and f["target"] == target and f["seed"] == seed
                    and f["status"] == "technical_failure" and f["reason"] == "wall_timeout"
                    and f["technical_failure"] is True and f["attempt_number"] == 1
                    and f["memory_limit_exceeded"] is False and f["timed_out"] is True
                    and f["returncode"] == wrapper["returncode"] == -15
                    and f["terminated_reason"] == wrapper["terminated_reason"] == "wall_timeout"
                    and close(f["wall_seconds"], entry["wall_seconds"], 1e-6)
                    and f["peak_rss_anon_bytes"] == wrapper["peak_rss_anon_bytes"]
                    and f["peak_vm_rss_bytes"] == wrapper["peak_vm_rss_bytes"],
                    f"runs-index/failure-retention timeout metadata drift: {slot}")
            partial = f["partial_artifacts"]
            if "prediction.cif" in partial:
                require(partial["prediction.cif"]["sha256"]
                        == sha(raw_dir / "failures" / slot / "prediction.cif"),
                        f"failure-retention prediction.cif hash drift: {slot}")


def build_slot_inventory(raw_dir: Path, metrics: dict[str, dict[str, Any]], failed_cif: dict[str, Any]) -> dict[str, Any]:
    cross_check_runs_index(raw_dir)
    runs_index = load_strict(raw_dir / "provenance" / "runs-index.json")
    entries = {e["slot_id"]: e for e in runs_index["entries"]}
    require(len(entries) == 6 and set(entries) == {x[0] for x in EXPECTED_SLOTS}, "runs-index slot inventory drift")
    failures_raw = load_strict(raw_dir / "provenance" / "failure_retention.json")
    fail_by_slot = {f["slot_id"]: f for f in failures_raw["failed_slots"]}
    conf = load_strict(raw_dir / "provenance" / "confidence_arrays.json")
    slots = []
    for slot, pdb, target, seed, status, reason, *_ in EXPECTED_SLOTS:
        entry = entries[slot]
        require(entry["pdb_id"] == pdb and entry["target"] == target and entry["seed"] == seed
                and entry["status"] == status and entry.get("reason") == reason,
                f"runs-index slot drift: {slot}")
        wrapper = entry["wrapper"]
        item = {
            "slot_id": slot,
            "pdb_id": pdb,
            "target": target,
            "seed": seed,
            "attempt_number": entry["attempt_number"],
            "status": status,
            "reason": entry.get("reason"),
            "technical_failure": entry["technical_failure"],
            "run_wall_seconds": entry["wall_seconds"],
            "peak_rss_anon_bytes": wrapper["peak_rss_anon_bytes"],
            "peak_vm_rss_bytes": wrapper["peak_vm_rss_bytes"],
            "memory_limit_exceeded": wrapper["memory_limit_exceeded"],
            "timed_out": wrapper["timed_out"],
            "returncode": wrapper["returncode"],
            "terminated_reason": wrapper["terminated_reason"],
        }
        if status == "success":
            slot_status = load_strict(raw_dir / "validation" / slot / "slot-status.json")
            child = slot_status["child_result"]
            item.update({
                "run_total_seconds": child["elapsed_seconds"],
                "timings": {k: child[k]["elapsed_seconds"] for k in ("input_preparation", "model_load", "inference")},
                "output_hashes": child["output_hashes"],
                "preserved_prediction_path": f"analysis/bace-esmfold2-hypotheses-raw-2026-12-17/predictions/{slot}/prediction.cif",
                "prediction_sha256": metrics[slot]["prediction_sha256"],
                "confidence_summary": conf["successful_slots"][slot]["confidence_summary"],
                "confidence_arrays_external_pin": {
                    "external_path": conf["successful_slots"][slot]["external_path"],
                    "bytes": conf["successful_slots"][slot]["bytes"],
                    "sha256": conf["successful_slots"][slot]["sha256"],
                },
                "validation_flags": validation_flags(metrics[slot]),
                "validated_model": True,
                "contract_successful": True,
            })
        else:
            require(slot in fail_by_slot, f"failure retention missing: {slot}")
            f = fail_by_slot[slot]
            require(f["status"] == status and f["reason"] == reason
                    and f["wall_seconds"] == entry["wall_seconds"]
                    and f["peak_rss_anon_bytes"] == wrapper["peak_rss_anon_bytes"]
                    and f["peak_vm_rss_bytes"] == wrapper["peak_vm_rss_bytes"]
                    and f["memory_limit_exceeded"] is False and f["timed_out"] is True,
                    f"failure retention metadata drift: {slot}")
            item.update({
                "partial_artifacts": f["partial_artifacts"],
                "preserved_failure_files": f["preserved_raw_files"],
                "validated_model": False,
                "contract_successful": False,
                "coordinate_cif_complete_but_unvalidated": bool(f.get("coordinate_cif_complete_but_unvalidated", False)),
            })
        slots.append(item)
    return {
        "schema": "reversible-iris-color-change/bace-esmfold2-slot-inventory/2",
        "planned_model_slots": 6,
        "successful_validated_models": 4,
        "successful_model_count": sum(1 for s in slots if s["status"] == "success"),
        "contract_successful_slot_count": 4,
        "technical_failed_attempt_count": sum(1 for s in slots if s["status"] == "technical_failure"),
        "not_attempted_count": 0,
        "attempts_per_slot": 1,
        "retries_allowed": False,
        "retry_count": 0,
        "no_oom": all(not s["memory_limit_exceeded"] for s in slots),
        "oom_count": sum(1 for s in slots if s["memory_limit_exceeded"]),
        "models_eligible_external_label": 4,
        "models_eligible_meaning": "external report models_eligible=4 denotes the four successful validated models only; it is not docking eligibility",
        "docking_eligible": False,
        "eligible_states": 0,
        "docking_ready_model_count": 0,
        "coordinate_cif_count": 5,
        "validated_coordinate_cif_count": 4,
        "complete_but_unvalidated_coordinate_cif_count": 1,
        "successful_seeds_by_target": {
            "7D2V": [s["seed"] for s in slots if s["status"] == "success" and s["pdb_id"] == "7D2V"],
            "7D5B": [s["seed"] for s in slots if s["status"] == "success" and s["pdb_id"] == "7D5B"],
        },
        "BACE1_successful_seed_count": 1,
        "BACE2_successful_seed_count": 3,
        "unvalidated_failed_slot_coordinate_cif": failed_cif,
        "failed_slots": [s for s in slots if s["status"] == "technical_failure"],
        "slots": slots,
    }


def validation_flags(slot_metrics: dict[str, Any]) -> dict[str, bool]:
    c = slot_metrics["cctbx"]
    lig = slot_metrics["ligand_cctbx"]
    rd = slot_metrics["ligand_rdkit"]
    return {
        "finite_coordinates_ok": slot_metrics["all_coordinates_finite"],
        "receptor_sequence_exact": slot_metrics["sequence_exact_match"],
        "protein_atom_inventory_exact": slot_metrics["protein_atom_inventory_exact"],
        "ligand_atom_names_elements_ok": bool(slot_metrics["ligand_atom_names_match_reference"]
                                               and slot_metrics["ligand_elements_match_reference"]),
        "ligand_topology_elements_bonds_chirality_ok": bool(
            lig["atom_names_match_expected"] and lig["elements_match_expected"]
            and lig["all_expected_heavy_bonds_present_unique_pairs"]
            and lig["chirality_all_centers_match_deposited"]),
        "rdkit_ligand_isomeric_inchikey_matches": bool(rd["isomeric_inchikey_matches_expected"]
                                                       and rd["isomeric_inchikey_from_predicted_3d"] == EXPECTED_ISOMERIC_INCHIKEY),
        "cctbx_parser_ok": c["iotbx_parse"]["status"] == "passed",
        "cctbx_validators_all_returncode_zero": True,
    }


def cross_seed_metrics(metrics: dict[str, dict[str, Any]], aligned_coords: dict[str, dict[int, np.ndarray]]) -> dict[str, Any]:
    out = {}
    for pdb in ("7D2V", "7D5B"):
        slots = [s for s in SUCCESS_SLOTS if s.startswith(pdb + "_")]
        pairs = []
        for i in range(len(slots)):
            for j in range(i + 1, len(slots)):
                a = metrics[slots[i]]
                b = metrics[slots[j]]
                ca_a = aligned_coords[slots[i]]
                ca_b = aligned_coords[slots[j]]
                keys = sorted(set(ca_a) & set(ca_b))
                A = np.array([ca_a[k] for k in keys], dtype=float)
                B = np.array([ca_b[k] for k in keys], dtype=float)
                R, t = kabsch(A, B)
                pair_ca_rmsd = rmsd(A @ R.T + t, B)
                la = aligned_coords["lig_" + slots[i]]
                lb = aligned_coords["lig_" + slots[j]]
                names = sorted(set(la) & set(lb))
                LA = {n: la[n] @ R.T + t for n in names}
                LB = {n: lb[n] for n in names}
                P_same = np.array([LA[n] for n in names], dtype=float)
                Q_same = np.array([LB[n] for n in names], dtype=float)
                same_rmsd = rmsd(P_same, Q_same)
                same_max = float(np.sqrt(np.sum((P_same - Q_same) ** 2, axis=1)).max())
                primary_rmsd, primary_swap, primary_max, mapped_la = optimal_sulfone_map(LA, LB)
                loop_rmsds = {}
                loops_a = {tuple(x["label_seq"]): x for x in a["missing_loop_conformations"]}
                loops_b = {tuple(x["label_seq"]): x for x in b["missing_loop_conformations"]}
                for key in sorted(set(loops_a) & set(loops_b)):
                    loop_a = np.array(aligned_coords["loop_" + slots[i] + "_" + str(list(key))], dtype=float)
                    loop_b = np.array(aligned_coords["loop_" + slots[j] + "_" + str(list(key))], dtype=float)
                    loop_rmsds[str(list(key))] = rmsd(loop_a @ R.T + t, loop_b)
                pairs.append({
                    "seed_a": int(slots[i].split("seed")[1]),
                    "seed_b": int(slots[j].split("seed")[1]),
                    "global_ca_rmsd_after_pair_superposition": pair_ca_rmsd,
                    "ligand_same_name_auxiliary_rmsd": same_rmsd,
                    "ligand_same_name_auxiliary_max_deviation": same_max,
                    "ligand_primary_optimal_sulfone_rmsd": primary_rmsd,
                    "ligand_primary_optimal_sulfone_max_deviation": primary_max,
                    "swap_O11_O12": primary_swap,
                    "missing_loop_ca_rmsd": loop_rmsds,
                    "ligand_primary_method": "pairwise receptor CA Kabsch; optimal O11/O12 mapping by minimum ligand heavy-atom RMSD; primary",
                })
        out[pdb] = {
            "successful_seed_count": len(slots),
            "seeds": [int(s.split("seed")[1]) for s in slots],
            "pairwise": pairs,
        }
    return out


def range_summary(metrics: dict[str, dict[str, Any]], cross_seed: dict[str, Any],
                  directional_iptm: dict[str, Any], failed_cif: dict[str, Any]) -> dict[str, Any]:
    values = list(metrics.values())
    def rng(path: list[str]) -> dict[str, float]:
        vals = []
        for m in values:
            x = m
            for key in path:
                x = x[key]
            vals.append(float(x))
        return {"min": min(vals), "max": max(vals)}
    def rng_from(getter) -> dict[str, float]:
        vals = [float(getter(m)) for m in values]
        return {"min": min(vals), "max": max(vals)}
    bace2_pairs = cross_seed["7D5B"]["pairwise"]
    leakage_refs = ["ccd_Model", "5HU1_A", "5HU1_B", "own_native", "other_native", "ccd_Computed", "ccd_Ideal"]
    leakage_ranges = {ref: rng(["ligand_conformer_leakage", ref, "rmsd_angstrom"]) for ref in leakage_refs}
    return {
        "clashscore2": rng(["cctbx", "clashscore2", "clashscore"]),
        "clashscore2_clash_count": rng(["cctbx", "clashscore2", "num_clashes"]),
        "rama_favored_percentage": rng(["cctbx", "ramalyze", "favored_percentage"]),
        "rama_outliers": rng(["cctbx", "ramalyze", "num_outliers"]),
        "rotamer_favored_percentage": rng(["cctbx", "rotalyze", "favored_percentage"]),
        "rotamer_outliers": rng(["cctbx", "rotalyze", "num_outliers"]),
        "cbeta_outliers": rng(["cctbx", "cbetadev", "num_outliers"]),
        "chiral_outliers": rng(["cctbx", "chiral_validation", "num_outliers"]),
        "cablam_outliers": rng(["cctbx", "cablam", "num_cablam_outliers"]),
        "mp_geo_outlier_lines": rng(["cctbx", "mp_geo_outlier_line_count"]),
        "combined_restraint_bonds_outliers": rng(["cctbx", "restraints_combined", "bonds", "outlier_count"]),
        "combined_restraint_bonds_totals": {pdb: metrics[slot]["cctbx"]["restraint_outlier_details"]["classes"]["bonds"]["total_count"]
                                            for slot in SUCCESS_SLOTS for pdb in [slot.split("_")[0]]},
        "combined_restraint_bonds_outlier_percent": rng(["cctbx", "restraint_outlier_details", "classes", "bonds", "outlier_percent"]),
        "combined_restraint_angles_outliers": rng(["cctbx", "restraints_combined", "angles", "outlier_count"]),
        "combined_restraint_dihedrals_outliers": rng(["cctbx", "restraints_combined", "dihedrals", "outlier_count"]),
        "combined_restraint_planarities_outliers": rng(["cctbx", "restraints_combined", "planarities", "outlier_count"]),
        "global_ca_rmsd_angstrom": rng(["gross_fold", "global_ca_rmsd_angstrom"]),
        "ligand_primary_optimal_sulfone_rmsd_angstrom": rng(["ligand_primary_optimal_sulfone", "rmsd_angstrom"]),
        "ligand_primary_optimal_sulfone_max_deviation_angstrom": rng(["ligand_primary_optimal_sulfone", "max_deviation_angstrom"]),
        "ligand_same_name_auxiliary_rmsd_angstrom": rng(["ligand_same_frame_auxiliary_only", "rmsd_angstrom"]),
        "ligand_same_name_auxiliary_max_deviation_angstrom": rng(["ligand_same_frame_auxiliary_only", "max_deviation_angstrom"]),
        "ligand_centroid_distance_angstrom": rng(["ligand_primary_optimal_sulfone", "centroid_distance_angstrom"]),
        "native_4_5A_contact_recovery_fraction_primary": rng_from(
            lambda m: min(x["recovered_fraction"] for x in m["native_contact_recovery"].values())),
        "native_4_5A_contact_recovery_fraction_same_name_auxiliary": rng_from(
            lambda m: min(x["recovered_fraction_same_name_auxiliary"] for x in m["native_contact_recovery"].values())),
        "dyad_max_abs_distance_difference_angstrom": rng(
            ["catalytic_dyad", "max_abs_cg_cg_or_min_coo_difference_angstrom"]),
        "BACE2_cross_seed_ca_rmsd_angstrom": {
            "min": min(p["global_ca_rmsd_after_pair_superposition"] for p in bace2_pairs),
            "max": max(p["global_ca_rmsd_after_pair_superposition"] for p in bace2_pairs),
        },
        "BACE2_cross_seed_ligand_primary_rmsd_angstrom": {
            "min": min(p["ligand_primary_optimal_sulfone_rmsd"] for p in bace2_pairs),
            "max": max(p["ligand_primary_optimal_sulfone_rmsd"] for p in bace2_pairs),
        },
        "BACE2_cross_seed_ligand_primary_max_deviation_angstrom": {
            "min": min(p["ligand_primary_optimal_sulfone_max_deviation"] for p in bace2_pairs),
            "max": max(p["ligand_primary_optimal_sulfone_max_deviation"] for p in bace2_pairs),
        },
        "BACE2_cross_seed_ligand_same_name_auxiliary_rmsd_angstrom": {
            "min": min(p["ligand_same_name_auxiliary_rmsd"] for p in bace2_pairs),
            "max": max(p["ligand_same_name_auxiliary_rmsd"] for p in bace2_pairs),
        },
        "ligand_conformer_leakage_rmsd_angstrom": leakage_ranges,
        "directional_iptm_ranges": directional_iptm["ranges"],
        "ramaz_whole": {
            "min": min(m["cctbx"]["rama_z"]["whole"]["rama_z"] for m in values),
            "max": max(m["cctbx"]["rama_z"]["whole"]["rama_z"] for m in values),
        },
        "chiral_centers_by_target": {
            pdb: sorted({metrics[slot]["cctbx"]["chiral_denominators"]["num_chiral_centers"]
                         for slot in SUCCESS_SLOTS if slot.startswith(pdb + "_")})
            for pdb in ("7D2V", "7D5B")
        },
        "required_catalytic_contacts_recovered_total": sum(m["required_catalytic_contacts"]["recovered"] for m in values),
        "required_catalytic_contacts_total": sum(m["required_catalytic_contacts"]["total"] for m in values),
        "coordinate_cif_count": 5,
        "successful_validated_models": 4,
        "complete_but_unvalidated_coordinate_cif_count": 1,
        "unvalidated_failed_slot_coordinate_cif_sha256": failed_cif["coordinate_cif_sha256"],
    }


def build_provenance(raw_dir: Path, targets: dict[str, Any], contract: dict[str, Any],
                     provision: dict[str, Any], external_receipts: dict[str, Any],
                     confidence: dict[str, Any], metrics: dict[str, dict[str, Any]],
                     unobserved: dict[str, Any], directional_iptm: dict[str, Any],
                     preflight: dict[str, Any], conformer_checks: dict[str, Any]) -> dict[str, Any]:
    source = provision["source"]
    weights = provision["model_artifacts"]
    ccd = provision["ccd_artifact"]
    versions = provision["versions"]
    leakage_refs = ["ccd_Model", "5HU1_A", "5HU1_B", "own_native", "other_native", "ccd_Computed", "ccd_Ideal"]
    per_model_leakage = {}
    for slot in SUCCESS_SLOTS:
        per_model_leakage[slot] = {
            ref: {
                "rmsd_angstrom": metrics[slot]["ligand_conformer_leakage"][ref]["rmsd_angstrom"],
                "max_deviation_angstrom": metrics[slot]["ligand_conformer_leakage"][ref]["max_deviation_angstrom"],
                "swap_O11_O12": metrics[slot]["ligand_conformer_leakage"][ref]["swap_O11_O12"],
            }
            for ref in leakage_refs
        }
    def leak_bounds(ref: str) -> dict[str, float]:
        vals = [metrics[slot]["ligand_conformer_leakage"][ref]["rmsd_angstrom"] for slot in SUCCESS_SLOTS]
        return {"min": min(vals), "max": max(vals)}
    leakage_ranges = {ref: leak_bounds(ref) for ref in leakage_refs}
    five_hu1_both_chain_range = {
        "min": min(leakage_ranges[ref]["min"] for ref in ("5HU1_A", "5HU1_B")),
        "max": max(leakage_ranges[ref]["max"] for ref in ("5HU1_A", "5HU1_B")),
    }
    return {
        "schema": "reversible-iris-color-change/bace-esmfold2-source-provenance/2",
        "packet": PACKET,
        "date": DATE,
        "external_run_root": EXTERNAL_ROOT,
        "external_provision_root": EXTERNAL_PROVISION_ROOT,
        "external_receipt_pins": external_receipts,
        "source": {
            "repository": source["repository"],
            "tag": source["tag"],
            "commit": source["commit"],
            "release": source["release"],
            "clean_detached_source": source["clean_detached_source"],
            "installed_python_file_count": source["installed_python_file_count"],
            "installed_python_files_matching_pinned_source": source["installed_python_files_matching_pinned_source"],
            "torch_v2.11.0_tag_commit": source["torch_v2.11.0_tag_commit"],
            "transformers_v5.16.1_commit": source["transformers_v5.16.1_commit"],
        },
        "weights": {
            "repository": weights["repository"],
            "revision": weights["pinned_revision"],
            "file_count": weights["file_count"],
            "all_files_verified": weights["all_files_verified"],
            "payload_bytes": weights["payload_bytes"],
            "published_f32_parameter_count": weights["published_f32_parameter_count"],
            "weight_shard_count": len(weights["weight_shards"]),
        },
        "ccd": {
            "repository": ccd["repository"],
            "revision": ccd["pinned_revision"],
            "file": ccd["files"][0]["path"],
            "bytes": ccd["files"][0]["actual_size"],
            "sha256": ccd["files"][0]["actual_sha256"],
            "all_verified": ccd["all_verified"],
        },
        "runtime": {
            "python": versions["python"],
            "esm": versions["esm"],
            "torch": versions["torch"],
            "transformers": versions["transformers"],
            "huggingface_hub": versions["huggingface_hub"],
            "safetensors": versions["safetensors"],
            "cuda_available": versions["cuda_available"],
        },
        "hardware": provision["hardware"],
        "network_and_credentials": provision["network_and_credentials"],
        "settings": contract["fixed_inference_settings"],
        "execution_policy": contract["execution_policy"],
        "resource_limits": contract["resource_limits"],
        "input_files": contract["inputs"]["files"],
        "targets": {
            pdb: {
                "target": targets["targets"][pdb]["target"],
                "uniprot": targets["targets"][pdb]["uniprot"],
                "deposited_entity_sequence_length": targets["targets"][pdb]["deposited_entity_sequence_length"],
                "deposited_entity_sequence_sha256": targets["targets"][pdb]["deposited_entity_sequence_sha256"],
                "observed_protein_residue_count": targets["targets"][pdb]["observed_protein_residue_count"],
                "auth_offset_from_label": targets["targets"][pdb]["auth_offset_from_label"],
                "missing_loop_ranges": targets["targets"][pdb]["missing_loop_ranges"],
                "unobserved_terminal_ranges": unobserved[pdb]["terminal_ranges"],
                "unobserved_internal_ranges": unobserved[pdb]["internal_ranges"],
                "unobserved_total_residue_count": unobserved[pdb]["total_unobserved_residue_count"],
                "observed_label_seq_range": unobserved[pdb]["observed_label_seq_range"],
                "catalytic_dyad": targets["targets"][pdb]["catalytic_dyad"],
                "omissions": targets["targets"][pdb]["omissions"],
                "training_cutoff_note": targets["targets"][pdb]["training_cutoff_note"],
            }
            for pdb in ("7D2V", "7D5B")
        },
        "other_input_pins": {
            "all_input_hashes_match_contract": True,
            "66F_isomeric_inchikey": EXPECTED_ISOMERIC_INCHIKEY,
            "ccd_66f_isomeric_inchikey": targets["cdd_66f_stereo"]["ccd_66f_isomeric_inchikey"],
            "ccd_pkl_sha256": targets["cdd_66f_stereo"]["ccd_pkl_sha256"],
            "repo_ideal_sdf_sha256": targets["cdd_66f_stereo"]["repo_ideal_sdf_sha256"],
            "all_reference_checks_identical": targets["cdd_66f_stereo"]["all_reference_checks_identical"],
        },
        "ligand_primary_symmetry": {
            "symmetry_equivalent_atoms": ["O11", "O12"],
            "symmetry_equivalence": "O11 and O12 are the two symmetry-equivalent sulfone oxygens on S5",
            "primary_metric": "optimal O11/O12 mapping chosen by minimum all-28-heavy-atom RMSD; used for native/cross-seed ligand RMSD, max deviations and native-contact recovery",
            "auxiliary_metric": "same-name ligand RMSD and same-name contact recovery are auxiliary only",
            "scope": "receptor chain-A CA Kabsch frame for native comparisons; pairwise receptor CA Kabsch for BACE2 cross-seed comparisons",
        },
        "training_leakage": {
            "model_card_cutoff": "September 2021",
            "model_card_data": provision["training_contamination"]["model_card_data"],
            "targets": {
                pdb: {
                    **provision["training_contamination"]["entries"][pdb],
                    "predates_cutoff": provision["training_contamination"]["entries"][pdb]["temporal_relation_to_sept_2021_cutoff"] == "released_before_cutoff",
                    "leakage_prone": True,
                    "blind_validation": False,
                    "same_ligand_66F_homolog_leakage": True,
                }
                for pdb in ("7D2V", "7D5B")
            },
            "statement": provision["training_contamination"]["conclusion"],
            "confidence_head_note": provision["training_contamination"]["confidence_head_note"],
            "same_ligand_homolog_caveat": (
                "Both targets and same-ligand 66F BACE homologs including 5HU1 predate the September 2021 "
                "ESMFold2.1 training cutoff and are leakage-prone, not blind validation. Predicted 66F "
                "conformation matches CCD Model/5HU1 and native conformers much more closely than the input "
                "Computed (ETKDGv3) conformer; this is leakage-exposed evidence, not independent generation."
            ),
            "ligand_conformer_leakage": {
                "method": "ligand-only Kabsch superposition of 28 heavy atoms with optimal O11/O12 mapping; no receptor alignment",
                "reference_sources": {
                    "ccd": "ccd.pkl 66F conformers Ideal/Model/Computed (Computed is ETKDGv3 and was the ESMFold2 input)",
                    "5hu1": "analysis/bace-expanded-donor-raw-2026-12-16/5HU1.cif chains A and B",
                    "native": "deposited 7D2V/7D5B 66F reference coordinates",
                },
                "reference_checks": conformer_checks,
                "per_model": per_model_leakage,
                "ranges": leakage_ranges,
                "five_hu1_both_chain_range": five_hu1_both_chain_range,
                "interpretation": (
                    f"Predicted 66F matches CCD Model {leakage_ranges['ccd_Model']['min']:.2f}–{leakage_ranges['ccd_Model']['max']:.2f} A, "
                    f"5HU1 both-chain conformer {five_hu1_both_chain_range['min']:.2f}–{five_hu1_both_chain_range['max']:.2f} A and "
                    f"own-target native {leakage_ranges['own_native']['min']:.2f}–{leakage_ranges['own_native']['max']:.2f} A, "
                    f"but the input Computed conformer {leakage_ranges['ccd_Computed']['min']:.2f}–{leakage_ranges['ccd_Computed']['max']:.2f} A; "
                    "leakage-exposed evidence, not independent generation."
                ),
            },
        },
        "chemistry_caveat": {
            "scope": "Chemistry flags prove expected atom-name pairs under the inherited CCD/SDF graph, not independently perceived connectivity or bond orders from experimental density.",
            "protomer": "neutral CCD protomer",
            "protonation_claim": False,
            "tautomer_claim": False,
            "severe_geometry_remains_docking_blocker": True,
        },
        "directional_iptm": directional_iptm,
        "preflight": preflight,
        "reproduction": {
            "no_clobber_default": True,
            "requires_new_or_empty_output_root": True,
            "force_flag": "--force",
        },
        "reporting_corrections": {
            "models_eligible_clarification": "external report models_eligible=4 is merely the four successful validated models; docking_eligible=false and eligible_states=0; BACE1 has only one successful seed; no model docking-ready",
            "coordinate_cif_count": 5,
            "validated_coordinate_cif_count": 4,
            "complete_but_unvalidated_coordinate_cif_count": 1,
            "preflight_memory_correction": "preflight load-only RssAnon is 12,228,868 kB = 11.66 GiB, not 12.2 GiB",
            "unobserved_terminal_ranges_enumerated_separately": True,
        },
        "reference_pins": {
            "native_contact_inventory": "analysis/bace-receptor-state-policy-run-2026-12-16/native_contact_inventory.json",
            "native_contact_inventory_sha256": REFERENCE_PINS["native_contact_inventory_sha256"],
            "7D2V_native_contact_report": "analysis/bace-verubecestat-redocking-run-2026-12-15/native-contact-reports/7D2V-native-contact-report.json",
            "7D2V_native_contact_report_sha256": REFERENCE_PINS["7D2V_native_contact_report_sha256"],
            "7D5B_native_contact_report": "analysis/bace-verubecestat-redocking-run-2026-12-15/native-contact-reports/7D5B-native-contact-report.json",
            "7D5B_native_contact_report_sha256": REFERENCE_PINS["7D5B_native_contact_report_sha256"],
        },
        "confidence_array_pins": {
            "successful": {
                sid: {
                    "external_path": confidence["successful_slots"][sid]["external_path"],
                    "bytes": confidence["successful_slots"][sid]["bytes"],
                    "sha256": confidence["successful_slots"][sid]["sha256"],
                }
                for sid in SUCCESS_SLOTS
            },
            "failed_partial": confidence["failed_partial_slots"],
            "note": confidence["note"],
        },
        "alignment_frame": (
            "Receptor chain-A C-alpha Kabsch superposition of predicted label_seq 1..N onto deposited observed "
            "chain-A C-alpha atoms using the deposited label_seq->auth_seq mapping and highest-occupancy then "
            "blank-before-alphabetical altloc selection; the transform is applied to the entire predicted complex "
            "before ligand, dyad and native-contact measurements. Primary ligand and native-contact metrics use "
            "optimal O11/O12 sulfone-oxygen mapping; same-name ligand RMSD and contact recovery are auxiliary only. "
            "Ligand-conformer leakage uses ligand-only Kabsch superposition with optimal O11/O12 mapping. "
            "Cross-seed comparisons apply a pairwise receptor C-alpha Kabsch superposition before ligand and loop "
            "RMSD; no deposited reference substitution is used."
        ),
        "claim_boundary": CLAIM_BOUNDARY,
    }


def build_report(receipt: dict[str, Any], slots: dict[str, Any], validation: dict[str, Any]) -> str:
    models = validation["models"]
    rs = validation["ranges"]
    prov = receipt["source_provenance"]["source"]
    weights = receipt["source_provenance"]["weights"]
    ccd = receipt["source_provenance"]["ccd"]
    leak = receipt["training_leakage"]["ligand_conformer_leakage"]
    leak_ranges = rs["ligand_conformer_leakage_rmsd_angstrom"]
    dir_ranges = receipt["directional_iptm"]["ranges"]
    bonds_total_min = min(m["cctbx"]["restraint_outlier_details"]["classes"]["bonds"]["total_count"] for m in models.values())
    bonds_total_max = max(m["cctbx"]["restraint_outlier_details"]["classes"]["bonds"]["total_count"] for m in models.values())
    chiral_bace1 = models["7D2V_seed20261221"]["cctbx"]["chiral_denominators"]["num_chiral_centers"]
    chiral_bace2 = models["7D5B_seed20261219"]["cctbx"]["chiral_denominators"]["num_chiral_centers"]
    worst_bond = models["7D5B_seed20261221"]["cctbx"]["restraint_outlier_details"]["classes"]["bonds"]["worst"]
    worst_labels = [(f"{a['resname']}{a['resseq']}", a["atom"]) for a in worst_bond["atoms"]]
    if len(worst_labels) == 2 and worst_labels[0][0] == worst_labels[1][0]:
        worst_atoms = f"{worst_labels[0][0]} {worst_labels[0][1]}-{worst_labels[1][1]}"
    else:
        worst_atoms = " ".join(f"{res} {atom}" for res, atom in worst_labels)
    bace1_primary = models["7D2V_seed20261221"]["ligand_primary_optimal_sulfone"]["rmsd_angstrom"]
    bace1_aux = models["7D2V_seed20261221"]["ligand_same_frame_auxiliary_only"]["rmsd_angstrom"]
    bace2_19_primary = models["7D5B_seed20261219"]["ligand_primary_optimal_sulfone"]["rmsd_angstrom"]
    bace2_19_aux = models["7D5B_seed20261219"]["ligand_same_frame_auxiliary_only"]["rmsd_angstrom"]
    five_hu1_both = {
        "min": min(leak_ranges[ref]["min"] for ref in ("5HU1_A", "5HU1_B")),
        "max": max(leak_ranges[ref]["max"] for ref in ("5HU1_A", "5HU1_B")),
    }
    lig_bond_outlier_slots = [slot for slot in SUCCESS_SLOTS
                              if models[slot]["ligand_cctbx"]["bonds_over_4esd"] > 0]
    lig_combined_outlier_slots = [slot for slot in SUCCESS_SLOTS
                                  if any(models[slot]["cctbx"]["restraints_combined"][cls]["ligand_66F_outlier_count"] > 0
                                         for cls in ("bonds", "dihedrals", "planarities"))]
    lig_bond_devs = [models[slot]["ligand_cctbx"]["bond_length_max_abs_deviation_angstrom"]
                     for slot in lig_bond_outlier_slots]
    lig_dihedral_counts = [models[slot]["cctbx"]["restraints_combined"]["dihedrals"]["ligand_66F_outlier_count"]
                           for slot in SUCCESS_SLOTS]
    lig_planarity_counts = [models[slot]["cctbx"]["restraints_combined"]["planarities"]["ligand_66F_outlier_count"]
                            for slot in SUCCESS_SLOTS]
    unobs = receipt["unobserved_ranges"]
    def fmt_ranges(ranges: dict[str, Any]) -> str:
        return f"{ranges['min']:.3f}–{ranges['max']:.3f} A"
    terminal_text = []
    internal_text = []
    for pdb in ("7D2V", "7D5B"):
        b = unobs[pdb]
        term = "; ".join(
            f"{r['terminal']}-terminal {r['label_seq'][0]}–{r['label_seq'][1]} (auth {r['auth_seq'][0]}..{r['auth_seq'][1]}; {r['sequence']}, {r['length']} aa)"
            for r in b["terminal_ranges"]
        ) or "none"
        inter = "; ".join(
            f"{r['label_seq'][0]}–{r['label_seq'][1]} (auth {r['auth_seq'][0]}..{r['auth_seq'][1]}; {r['sequence']}, {r['length']} aa)"
            for r in b["internal_ranges"]
        ) or "none"
        terminal_text.append(f"{pdb}: {term}")
        internal_text.append(f"{pdb}: {inter}")
    lines = [
        "# ESMFold2 BACE1/BACE2 structural-hypothesis integration",
        "",
        f"**Status:** `{STATUS}`",
        "**Generated ESMFold2 structural hypotheses:** 4/6 planned slots; **successful validated models:** 4",
        "**Eligible receptor states:** 0; **docking eligible:** false; **docking runs:** 0; **candidate promotions:** 0",
        f"**Coordinate CIFs:** 5 total (4 contract-successful validated + 1 complete-but-unvalidated technical failure)",
        f"**Packet date:** {DATE}",
        "",
        "## Frozen result",
        "",
        "- 6 planned slots, 4 contract-successful validated coordinate outputs and 2 BACE1 wall timeouts (`wall_timeout`), with no retries and no OOM. Global model cap is 30; 6 slots were reserved/consumed and 24 global model slots remain.",
        "- Successes: BACE1 7D2V seed `20261221` (only one successful BACE1 seed); BACE2 7D5B seeds `20261219`, `20261220`, `20261221`. Failures: 7D2V seeds `20261219` (wall 1846.6 s) and `20261220` (wall 1804.0 s).",
        "- `models_eligible: 4` in the external report is merely the four successful validated models, not docking eligibility: set `successful_validated_models=4`, `docking_eligible=false`, `eligible_states=0`, `docking_ready_model_count=0`; no model is docking-ready and BACE1 has only one successful seed.",
        "- Five coordinate CIFs exist, not four: four contract-successful/validated prediction mmCIFs plus the 7D2V seed `20261220` failure CIF, which is complete, finite and full 416-residue/3267-atom protein inventory plus 28-atom 66F, but unvalidated because its confidence NPZ is truncated and output serialization timed out; it remains an ineligible technical failure.",
        "- Fixed reduced settings: CPU BF16, 1 loop, 20 diffusion steps, 1 sample, `lm_dropout=0.0`, official `EsmFold2Model` + `EsmFold2HFAdapter` + `ESMFold2InputBuilder`, CCD `66F`, no MSA beyond the default single query sequence.",
        "- Per-run limits: 1800 s wall; RssAnon <= 26 GiB and VmRSS <= 34 GiB polled every 0.25 s; RLIMIT_AS 64 GiB; total budget 10800 s. Successful-run walls span 1197.9–1648.5 s; peak RssAnon spans 15.92–16.38 GiB; peak VmRSS spans 26.76–27.14 GiB; zero OOM.",
        f"- Source `Biohub/esm` tag `{prov['tag']}` commit `{prov['commit']}`; weights `{weights['repository']}` revision `{weights['revision']}`; CCD `{ccd['repository']}` revision `{ccd['revision']}` `ccd.pkl` SHA-256 `{ccd['sha256']}`.",
        f"- External provisioning receipt SHA-256 `{receipt['external_pins']['provisioning_receipt_sha256']}`; external run receipt SHA-256 `{receipt['external_pins']['run_receipt_sha256']}`.",
        f"- Preflight memory correction: preflight load-only RssAnon is 12,228,868 kB = 11.66 GiB (not 12.2 GiB; correcting the contract note).",
        "",
        "## Inputs, alignment frames and unobserved ranges",
        "",
        "- 7D2V (BACE1) uses the exact deposited entity-1 chain-A sequence (416 aa, observed 379, auth offset -23), retaining receptor + one 66F and omitting IOD/GOL/waters; 7D5B (BACE2) uses the exact deposited entity-1 chain-A sequence (386 aa, observed 369, auth offset +12), retaining receptor + one 66F and omitting xaperone entity-2 chain B, CL/EDO/NA and waters.",
        f"- Unobserved terminal ranges (enumerated separately): {'; '.join(terminal_text)}. Unobserved internal ranges: {'; '.join(internal_text)}.",
        "- Ligand 66F has 28 heavy atoms, 30 heavy bonds, preserved topology and chirality, and isomeric InChIKey `YHYKUSGACIYRML-KRWDZBQOSA-N` in all 4/4 validated models.",
        f"- 66F itself has at least one CCTBX combined-restraint outlier in {len(lig_combined_outlier_slots)}/4 models: bond outliers in {len(lig_bond_outlier_slots)}/4 models with max absolute bond deviations {min(lig_bond_devs):.4f}–{max(lig_bond_devs):.4f} A, ligand dihedral outliers ({', '.join(str(x) for x in lig_dihedral_counts)}) and planarity outliers ({', '.join(str(x) for x in lig_planarity_counts)}); this contributes to the docking geometry block.",
        "- **Alignment frame:** receptor chain-A C-alpha Kabsch superposition of predicted label_seq 1..N onto deposited observed chain-A C-alpha atoms (highest occupancy, blank-before-alphabetical altloc), with the transform applied to the entire predicted complex before ligand, dyad and native-contact measurements. Primary ligand native/cross-seed RMSD, max deviations and native-contact recovery use optimal O11/O12 sulfone-oxygen mapping because O11/O12 are symmetry-equivalent on S5; same-name RMSD/contact counts are auxiliary only. Ligand-conformer leakage uses ligand-only Kabsch superposition with optimal O11/O12 mapping. Cross-seed comparisons use a pairwise receptor C-alpha Kabsch superposition before ligand and loop RMSD.",
        f"- **Training leakage:** both targets and same-ligand 66F BACE homologs including 5HU1 predate the September 2021 ESMFold2.1 training cutoff (7D2V/7D5B initially released 2021-03-31); they are leakage-prone and not blind validation. Predicted 66F ligand-only conformer matches CCD Model {leak_ranges['ccd_Model']['min']:.2f}–{leak_ranges['ccd_Model']['max']:.2f} A, 5HU1 both-chain conformer {five_hu1_both['min']:.2f}–{five_hu1_both['max']:.2f} A and own-target native {leak_ranges['own_native']['min']:.2f}–{leak_ranges['own_native']['max']:.2f} A, but the input Computed (ETKDGv3) conformer {leak_ranges['ccd_Computed']['min']:.2f}–{leak_ranges['ccd_Computed']['max']:.2f} A; this is leakage-exposed evidence, not independent generation.",
        "",
        "## Independent validation",
        "",
        "- Receptor sequence exact 4/4; protein heavy-atom inventory exact 4/4; ligand 66F topology/elements/chirality match 4/4; RDKit isomeric InChIKey match 4/4. Chemistry flags prove expected atom-name pairs under the inherited CCD/SDF graph only, not independently perceived connectivity or bond orders; 66F is the neutral CCD protomer and no protonation or tautomer claim is made.",
        f"- Primary ligand 66F native RMSD (optimal O11/O12): {fmt_ranges(rs['ligand_primary_optimal_sulfone_rmsd_angstrom'])}; same-name auxiliary RMSD: {fmt_ranges(rs['ligand_same_name_auxiliary_rmsd_angstrom'])}. Corrections: BACE1 seed20261221 {bace1_aux:.3f} -> {bace1_primary:.3f} A; BACE2 seed20261219 {bace2_19_aux:.3f} -> {bace2_19_primary:.3f} A.",
        f"- CCTBX Clashscore2 range {rs['clashscore2']['min']:.2f}–{rs['clashscore2']['max']:.2f} ({rs['clashscore2_clash_count']['min']:.0f}–{rs['clashscore2_clash_count']['max']:.0f} clashes); Rama favored {rs['rama_favored_percentage']['min']:.2f}–{rs['rama_favored_percentage']['max']:.2f}% ({rs['rama_outliers']['min']:.0f}–{rs['rama_outliers']['max']:.0f} outliers); rotamers favored {rs['rotamer_favored_percentage']['min']:.2f}–{rs['rotamer_favored_percentage']['max']:.2f}% ({rs['rotamer_outliers']['min']:.0f}–{rs['rotamer_outliers']['max']:.0f} outliers); CaBLAM {rs['cablam_outliers']['min']:.0f}–{rs['cablam_outliers']['max']:.0f} outliers.",
        f"- Combined restraints under the >4 sigma score criterion: bonds {rs['combined_restraint_bonds_outliers']['min']:.0f}–{rs['combined_restraint_bonds_outliers']['max']:.0f} of {bonds_total_min}–{bonds_total_max} ({rs['combined_restraint_bonds_outlier_percent']['min']:.1f}–{rs['combined_restraint_bonds_outlier_percent']['max']:.1f}%), angles {rs['combined_restraint_angles_outliers']['min']:.0f}–{rs['combined_restraint_angles_outliers']['max']:.0f} outliers. Worst bond outlier: BACE2 seed20261221 {worst_atoms} {worst_bond['model']:.3f} A vs {worst_bond['target']:.3f} A target ({worst_bond['score']:.2f} sigma). Actual chiral denominators: {chiral_bace1} BACE1 and {chiral_bace2} BACE2 chiral centers (0 outliers); Rama-Z whole range {rs['ramaz_whole']['min']:.2f} to {rs['ramaz_whole']['max']:.2f} (all |Rama-Z| < 2 good); Omegalyze 392/365 general and 23/20 proline peptide bonds with 1 cis-general + 3 cis-proline and 0 twisted per model. Severe geometry remains a docking blocker.",
        f"- Global receptor CA RMSD to deposited 7D2V/7D5B after explicit Kabsch alignment: {rs['global_ca_rmsd_angstrom']['min']:.2f}–{rs['global_ca_rmsd_angstrom']['max']:.2f} A; ligand primary max deviation {fmt_ranges(rs['ligand_primary_optimal_sulfone_max_deviation_angstrom'])} (auxiliary {fmt_ranges(rs['ligand_same_name_auxiliary_max_deviation_angstrom'])}).",
        f"- Catalytic dyad CG-CG and minimum carboxylate O-O distances are within 0.052 A of deposited geometry (max absolute difference {rs['dyad_max_abs_distance_difference_angstrom']['max']:.4f} A); required catalytic contacts recovered {rs['required_catalytic_contacts_recovered_total']}/{rs['required_catalytic_contacts_total']} (6/6 per model, 4.0 A cutoff); Wave13 native 4.5 A contact recovery primary {rs['native_4_5A_contact_recovery_fraction_primary']['min']:.3f}–{rs['native_4_5A_contact_recovery_fraction_primary']['max']:.3f} (same-name auxiliary {rs['native_4_5A_contact_recovery_fraction_same_name_auxiliary']['min']:.3f}–{rs['native_4_5A_contact_recovery_fraction_same_name_auxiliary']['max']:.3f}); BACE2 cross-seed CA RMSD {rs['BACE2_cross_seed_ca_rmsd_angstrom']['min']:.2f}–{rs['BACE2_cross_seed_ca_rmsd_angstrom']['max']:.2f} A, primary ligand RMSD {rs['BACE2_cross_seed_ligand_primary_rmsd_angstrom']['min']:.2f}–{rs['BACE2_cross_seed_ligand_primary_rmsd_angstrom']['max']:.2f} A and max deviation {rs['BACE2_cross_seed_ligand_primary_max_deviation_angstrom']['min']:.2f}–{rs['BACE2_cross_seed_ligand_primary_max_deviation_angstrom']['max']:.2f} A (same-name auxiliary RMSD {rs['BACE2_cross_seed_ligand_same_name_auxiliary_rmsd_angstrom']['min']:.2f}–{rs['BACE2_cross_seed_ligand_same_name_auxiliary_rmsd_angstrom']['max']:.2f} A).",
        "- Missing-loop predictions are descriptive only because no deposited loop coordinates exist; their spans and cross-seed RMSDs are reported in `model_validation.json`.",
        "",
        "## Confidence and claim boundaries",
        "",
        f"- Confidence is not accuracy: directional pair-chain ipTM ranges: pair_chains_iptm[0,1] {dir_ranges['pair_chains_iptm_0_1']['min']:.3f}–{dir_ranges['pair_chains_iptm_0_1']['max']:.3f}; pair_chains_iptm[1,0] {dir_ranges['pair_chains_iptm_1_0']['min']:.3f}–{dir_ranges['pair_chains_iptm_1_0']['max']:.3f} (chain 0=receptor, chain 1=ligand; scalar ipTM is the max off-diagonal entry [1,0]). Confidence values (pLDDT, pTM, ipTM, PAE) are model-derived scores only and are not accuracy. Static predictions are not affinity, dynamics, protonation, selectivity or experimental pose confirmation.",
        "- These are 4 generated structural hypotheses and 4 successful validated models, but ZERO eligible receptor states, ZERO docking runs and ZERO candidate promotions. All 19 Wave13 blockers and unresolved donor/modeling limitations remain unless specifically measured otherwise; native redocking gates are not relaxed.",
        "- No affinity, dynamics, protonation, tautomer, selectivity, docking, pose recovery, iris efficacy, safety, reversibility, pharmacokinetics, clinical-readiness, dose/regimen or human/animal-use claim is made.",
        "",
        "## Reproduce and verify",
        "",
        "- Raw evidence: `analysis/bace-esmfold2-hypotheses-raw-2026-12-17`; derived receipt/provenance/report: `analysis/bace-esmfold2-hypotheses-run-2026-12-17`.",
        "- Regenerate offline to a new or empty `--out-dir` (default no-clobber; `--force` must be explicit): `python -B analysis/run_bace_esmfold2_hypotheses.py --out-dir <new-root>`.",
        "- Verify: `python -B analysis/verify_bace_esmfold2_hypotheses.py --receipt-sha256 <literal receipt SHA-256> --json`; focused tests: `python -B -m unittest analysis.test_bace_esmfold2_hypotheses -v`.",
        "- Large confidence arrays remain external with individual SHA-256 pins in `source_provenance.json`; the raw packet preserves all five coordinate CIFs (four successful validated + 7D2V seed 20261220 complete-but-unvalidated failure), failed-slot logs and partial artifact hashes.",
    ]
    return "\n".join(lines) + "\n"


def build_historical_expected(repo_root: Path) -> dict[str, Any]:
    blockers_path = repo_root / WAVE13 / "blockers.json"
    blockers = load_strict(blockers_path)
    require(blockers["independent_structural_blocker_count"] == len(blockers["blockers"]) == 19,
            "Wave13 blocker count drift")
    return {
        "schema": "reversible-iris-color-change/bace-esmfold2-historical-preservation/1",
        "date": DATE, "base_commit": BASE_COMMIT, "branch": BRANCH,
        "wave11": tree_record(repo_root / WAVE11),
        "wave12": tree_record(repo_root / WAVE12),
        "wave13": tree_record(repo_root / WAVE13),
        "wave14": tree_record(repo_root / WAVE14),
        "expanded_donor_raw": tree_record(repo_root / EXPANDED_RAW),
        "expanded_donor_run": tree_record(repo_root / EXPANDED_RUN),
        "human_iris_raw": tree_record(repo_root / HUMAN_RAW),
        "human_iris_run": tree_record(repo_root / HUMAN_RUN),
        "wave13_receipt_sha256": sha(repo_root / WAVE13 / "receipt.json"),
        "wave14_receipt_sha256": sha(repo_root / WAVE14 / "receipt.json"),
        "expanded_donor_receipt_sha256": sha(repo_root / EXPANDED_RUN / "receipt.json"),
        "human_iris_receipt_sha256": sha(repo_root / HUMAN_RUN / "receipt.json"),
        "wave13_blocker_count": 19,
        "wave13_blockers_source": "analysis/bace-receptor-state-policy-run-2026-12-16/blockers.json",
        "wave13_blockers_sha256": sha(blockers_path),
        "wave13_blocker_codes": [b["code"] for b in blockers["blockers"]],
        "all_19_wave13_blockers_unresolved": True,
        "wave13_blockers_resolved_by_esmfold2_count": 0,
        "unresolved_donor_modeling_limitations_retained": True,
        "native_redocking_gates_relaxed": False,
        "historical_artifacts_modified": False,
    }


def assert_struct_close(actual: Any, expected: Any, label: str, tol: float = 1e-8) -> None:
    if isinstance(expected, bool):
        require(isinstance(actual, bool) and actual == expected, f"{label}: bool drift")
    elif isinstance(expected, int) and not isinstance(expected, bool):
        require(isinstance(actual, int) and not isinstance(actual, bool) and actual == expected,
                f"{label}: int drift ({actual!r} != {expected!r})")
    elif isinstance(expected, float):
        require(isinstance(actual, (int, float)) and close(actual, expected, tol),
                f"{label}: float drift ({actual!r} != {expected!r})")
    elif expected is None:
        require(actual is None, f"{label}: expected null")
    elif isinstance(expected, str):
        require(actual == expected, f"{label}: string drift")
    elif isinstance(expected, (list, tuple)):
        require(isinstance(actual, (list, tuple)) and len(actual) == len(expected),
                f"{label}: sequence length drift")
        for index, (a, e) in enumerate(zip(actual, expected)):
            assert_struct_close(a, e, f"{label}[{index}]", tol)
    elif isinstance(expected, dict):
        require(isinstance(actual, dict), f"{label}: dict expected")
        require(set(actual) == set(expected), f"{label}: dict keys drift {sorted(set(actual) ^ set(expected))}")
        for key in expected:
            assert_struct_close(actual[key], expected[key], f"{label}.{key}", tol)
    else:
        require(actual == expected, f"{label}: value drift")


def verify_live_external_files_if_present(external_receipts: dict[str, Any], confidence: dict[str, Any]) -> None:
    for key, expected in EXPECTED_EXTERNAL_RECEIPT_PINS.items():
        path = Path(expected["path"])
        if path.is_file():
            require(meta(path) == {"bytes": expected["bytes"], "sha256": expected["sha256"]},
                    f"live external file drift: {key}")
    for slot, expected in EXPECTED_CONFIDENCE_PINS["successful"].items():
        path = Path(confidence["successful_slots"][slot]["external_path"])
        if path.is_file():
            require(meta(path) == {"bytes": expected["bytes"], "sha256": expected["sha256"]},
                    f"live successful confidence file drift: {slot}")
    for slot, expected in EXPECTED_CONFIDENCE_PINS["failed_partial"].items():
        path = Path(confidence["failed_partial_slots"][slot]["external_path"])
        if path.is_file():
            require(meta(path) == {"bytes": expected["bytes"], "sha256": expected["sha256"]},
                    f"live failed confidence file drift: {slot}")


def derive_raw(raw_dir: Path = DEFAULT_RAW, repo_root: Path = REPO_ROOT) -> dict[str, Any]:
    raw_dir = raw_dir.resolve()
    repo_root = repo_root.resolve()
    actual_files = {p.relative_to(raw_dir).as_posix() for p in raw_dir.rglob("*") if p.is_file()}
    require(actual_files == set(RAW_FILE_PINS), "raw evidence file inventory drift")
    for relative, spec in RAW_FILE_PINS.items():
        require(meta(raw_dir / relative) == spec, f"raw evidence byte/hash drift: {relative}")
    require(tree_record(raw_dir) == RAW_TREE, "raw evidence tree hash drift")
    external_receipts = load_strict(raw_dir / "provenance" / "external_receipts.json")
    contract = load_strict(raw_dir / "provenance" / "contract.json")
    provision = load_strict(raw_dir / "provenance" / "esmfold2-provisioning-receipt.json")
    targets = load_strict(raw_dir / "inputs" / "targets.json")
    confidence = load_strict(raw_dir / "provenance" / "confidence_arrays.json")
    runs_index = load_strict(raw_dir / "provenance" / "runs-index.json")
    failure_retention = load_strict(raw_dir / "provenance" / "failure_retention.json")
    conformer_doc = load_strict(raw_dir / "inputs" / "66F_conformer_references.json")
    preflight_raw = load_strict(raw_dir / "provenance" / "preflight-load-rss.json")
    require(contract["fixed_inference_settings"] == EXPECTED_INFERENCE_SETTINGS,
            "contract fixed inference settings drift")
    require(contract["resource_limits"] == EXPECTED_RESOURCE_LIMITS,
            "contract resource limits drift")
    require(set(EXPECTED_EXTERNAL_RECEIPT_PINS) <= set(external_receipts),
            "external receipt pin keys drift")
    for key, expected in EXPECTED_EXTERNAL_RECEIPT_PINS.items():
        entry = external_receipts[key]
        require(entry["path"] == expected["path"] and entry["bytes"] == expected["bytes"]
                and entry["sha256"] == expected["sha256"],
                f"external receipt path/hash/bytes pin drift: {key}")
    require(external_receipts["provisioning_receipt"]["sha256"] == EXPECTED_PROVISION_RECEIPT_SHA256,
            "provisioning receipt pin drift")
    require(external_receipts["run_receipt"]["sha256"] == EXPECTED_RUN_RECEIPT_SHA256, "run receipt pin drift")
    require(external_receipts["run_report"]["sha256"] == EXPECTED_RUN_REPORT_SHA256, "run report pin drift")
    require(external_receipts["provisioning_receipt_md"]["sha256"] == EXPECTED_PROVISION_RECEIPT_MD_SHA256,
            "provisioning receipt markdown pin drift")
    require(sha(raw_dir / "provenance" / "esmfold2-provisioning-receipt.json") == EXPECTED_PROVISION_RECEIPT_SHA256,
            "preserved provisioning receipt hash drift")
    require(sha(raw_dir / "provenance" / "contract.json") == external_receipts["contract"]["sha256"]
            and sha(raw_dir / "provenance" / "CONTRACT.md") == external_receipts["contract_md"]["sha256"]
            and sha(raw_dir / "provenance" / "runs-index.json") == external_receipts["runs_index"]["sha256"],
            "preserved contract/runs-index hash drift")
    require(provision["source"]["commit"] == EXPECTED_SOURCE_COMMIT, "source commit drift")
    require(provision["model_artifacts"]["pinned_revision"] == EXPECTED_WEIGHTS_REVISION, "weights revision drift")
    require(provision["ccd_artifact"]["pinned_revision"] == EXPECTED_CCD_REVISION, "CCD revision drift")
    require(provision["ccd_artifact"]["files"][0]["actual_sha256"] == EXPECTED_CCD_SHA256, "CCD hash drift")
    require(provision["source"]["tag"] == "v3.5.1" and provision["source"]["repository"] == "Biohub/esm"
            and provision["model_artifacts"]["repository"] == "biohub/ESMFold2.1"
            and provision["ccd_artifact"]["repository"] == "biohub/ESMFold2"
            and provision["model_artifacts"]["all_files_verified"] is True
            and provision["ccd_artifact"]["all_verified"] is True,
            "source/artifact identity drift")
    for name, expected in contract["inputs"]["files"].items():
        require(sha(raw_dir / "inputs" / name) == expected, f"input SHA-256 drift: {name}")
    require(targets["schema"] == "bace-esmfold2-target-inputs/1"
            and targets["targets"]["7D2V"]["deposited_entity_sequence_length"] == 416
            and targets["targets"]["7D5B"]["deposited_entity_sequence_length"] == 386
            and targets["targets"]["7D2V"]["deposited_entity_sequence_sha256"] == "8af9958b120b5542513e299a402f2bce0560ae47e29f68ec8b8a91dbc0bee077"
            and targets["targets"]["7D5B"]["deposited_entity_sequence_sha256"] == "2a01be4427f54320a69b172ef64d60ad1e5c2e107d68dadd8308bccb9d272138"
            and targets["targets"]["7D2V"]["observed_protein_residue_count"] == 379
            and targets["targets"]["7D5B"]["observed_protein_residue_count"] == 369
            and targets["targets"]["7D2V"]["auth_offset_from_label"] == -23
            and targets["targets"]["7D5B"]["auth_offset_from_label"] == 12
            and targets["cdd_66f_stereo"]["ccd_66f_isomeric_inchikey"] == EXPECTED_ISOMERIC_INCHIKEY
            and targets["cdd_66f_stereo"]["all_reference_checks_identical"] is True,
            "target/input identity drift")
    require(conformer_doc["schema"] == "bace-esmfold2-66f-conformer-references/1"
            and conformer_doc["source_pins"]["ccd_pkl_sha256"] == EXPECTED_CCD_SHA256,
            "conformer reference provenance drift")
    require(sha(repo_root / conformer_doc["source_pins"]["five_hu1_path"])
            == conformer_doc["source_pins"]["five_hu1_sha256"], "5HU1 reference hash drift")
    require(runs_index["attempted_slots"] == 6 and runs_index["successful_model_count"] == 4
            and runs_index["technical_failed_attempt_count"] == 2 and runs_index["not_attempted_count"] == 0,
            "runs-index count drift")
    entries = {e["slot_id"]: e for e in runs_index["entries"]}
    require(set(entries) == {row[0] for row in EXPECTED_SLOTS}, "runs-index slot set drift")
    cross_check_runs_index(raw_dir)
    for slot, pdb, target, seed, status, reason, wall, peak_anon, peak_rss in EXPECTED_SLOTS:
        e = entries[slot]
        require(e["pdb_id"] == pdb and e["target"] == target and e["seed"] == seed
                and e["status"] == status and e.get("reason") == reason and e["attempt_number"] == 1,
                f"slot status/seed drift: {slot}")
        require(close(e["wall_seconds"], wall, 1e-6), f"slot wall-time drift: {slot}")
        require(e["wrapper"]["peak_rss_anon_bytes"] == peak_anon
                and e["wrapper"]["peak_vm_rss_bytes"] == peak_rss
                and e["wrapper"]["memory_limit_exceeded"] is False,
                f"slot resource-usage/OOM drift: {slot}")
    require(failure_retention["failed_slot_count"] == 2 and failure_retention["oom_count"] == 0
            and failure_retention["retry_count"] == 0, "failure-retention summary drift")
    failed_by_slot = {f["slot_id"]: f for f in failure_retention["failed_slots"]}
    require(set(failed_by_slot) == set(FAILED_SLOTS), "failed-slot retention set drift")
    for slot in FAILED_SLOTS:
        f = failed_by_slot[slot]
        e = entries[slot]
        require(f["status"] == "technical_failure" and f["reason"] == "wall_timeout"
                and f["technical_failure"] is True and f["attempt_number"] == 1
                and f["memory_limit_exceeded"] is False and f["timed_out"] is True
                and close(f["wall_seconds"], e["wall_seconds"], 1e-6)
                and f["peak_rss_anon_bytes"] == e["wrapper"]["peak_rss_anon_bytes"]
                and f["peak_vm_rss_bytes"] == e["wrapper"]["peak_vm_rss_bytes"],
                f"failed-slot retention drift: {slot}")
        partial = {name: {"bytes": spec["bytes"], "sha256": spec["sha256"]}
                   for name, spec in f["partial_artifacts"].items()}
        require(partial == EXPECTED_PARTIAL_ARTIFACTS[slot], f"partial artifact hash drift: {slot}")
        log_text = read_text_retry(raw_dir / "failures" / slot / "run.log", encoding="utf-8")
        if slot == "7D2V_seed20261219":
            require("STAGE inference START" in log_text and "STAGE inference PASS" not in log_text,
                    "failed slot log signature drift: 7D2V_seed20261219")
        else:
            require("STAGE inference PASS" in log_text, "failed slot log signature drift: 7D2V_seed20261220")
    require(failed_by_slot["7D2V_seed20261220"].get("coordinate_cif_complete_but_unvalidated") is True
            and failed_by_slot["7D2V_seed20261220"].get("confidence_array_truncated_not_zip") is True
            and failed_by_slot["7D2V_seed20261220"].get("inference_stage_passed") is True
            and failed_by_slot["7D2V_seed20261220"].get("output_serialization_timed_out") is True,
            "failed-slot complete-but-unvalidated flags drift")
    require(confidence["expected_isomeric_inchikey"] == EXPECTED_ISOMERIC_INCHIKEY, "confidence file key drift")
    for slot, expected in EXPECTED_CONFIDENCE_PINS["successful"].items():
        entry = confidence["successful_slots"][slot]
        require(entry["external_path"] == EXPECTED_CONFIDENCE_NPZ_PATHS["successful"][slot],
                f"confidence NPZ external path drift: {slot}")
        require(entry["bytes"] == expected["bytes"] and entry["sha256"] == expected["sha256"],
                f"confidence array external pin drift: {slot}")
        cs = entry["confidence_summary"]
        ec = EXPECTED_MODELS[slot]
        require(close(cs["plddt"]["mean"], ec["confidence_plddt_mean"], 1e-9)
                and close(cs["complex_token_plddt"]["mean"], ec["confidence_complex_mean"], 1e-9)
                and close(cs["ptm"]["value"], ec["confidence_ptm"], 1e-9)
                and close(cs["iptm"]["value"], ec["confidence_iptm"], 1e-9)
                and close(cs["pae"]["mean"], ec["confidence_pae_mean"], 1e-9)
                and cs["plddt"]["shape"] == ec["confidence_plddt_shape"]
                and cs["complex_token_plddt"]["shape"] == ec["confidence_complex_shape"]
                and cs["plddt"]["all_finite"] is True and cs["iptm"]["all_finite"] is True,
                f"confidence summary drift: {slot}")
        directional_entry = entry["directional_iptm"]
        require(close(directional_entry["matrix"][0][1], directional_entry["entry_0_1"], 1e-12)
                and close(directional_entry["matrix"][1][0], directional_entry["entry_1_0"], 1e-12),
                f"directional ipTM entry mismatch: {slot}")
    for slot, expected in EXPECTED_CONFIDENCE_PINS["failed_partial"].items():
        entry = confidence["failed_partial_slots"][slot]
        require(entry["external_path"] == EXPECTED_CONFIDENCE_NPZ_PATHS["failed_partial"][slot],
                f"failed partial confidence NPZ external path drift: {slot}")
        require(entry["bytes"] == expected["bytes"] and entry["sha256"] == expected["sha256"]
                and entry["eligible"] is False, f"failed partial confidence pin drift: {slot}")
    native_inventory_path = repo_root / WAVE13 / "native_contact_inventory.json"
    require(sha(native_inventory_path) == EXPECTED_REFERENCE_PINS["native_contact_inventory_sha256"],
            "Wave13 native contact inventory drift")
    native_inventory = load_strict(native_inventory_path)
    reports = {}
    for pdb in ("7D2V", "7D5B"):
        report_path = repo_root / WAVE12 / "native-contact-reports" / f"{pdb}-native-contact-report.json"
        require(sha(report_path) == EXPECTED_REFERENCE_PINS[f"{pdb}_native_contact_report_sha256"],
                f"Wave12 native contact report drift: {pdb}")
        reports[pdb] = load_strict(report_path)
    unobserved = {pdb: unobserved_ranges_from_raw(raw_dir, pdb, targets["targets"][pdb]) for pdb in ("7D2V", "7D5B")}
    assert_struct_close(unobserved, EXPECTED_UNOBSERVED, "unobserved_ranges")
    for slot in SUCCESS_SLOTS:
        pdb = slot.split("_")[0]
        seed = int(slot.split("seed")[1])
        status = load_strict(raw_dir / "validation" / slot / "slot-status.json")
        require(status["slot_id"] == slot and status["pdb_id"] == pdb and status["seed"] == seed
                and status["status"] == "success" and status["technical_failure"] is False
                and status["reason"] is None,
                f"success slot-status identity/status drift: {slot}")
        require(status["prediction_cif"] == f"{EXTERNAL_ROOT}/runs/{slot}/prediction.cif",
                f"success slot-status prediction path drift: {slot}")
        wrapper = status["wrapper"]
        require(wrapper["returncode"] == 0 and wrapper["timed_out"] is False
                and wrapper["terminated_reason"] is None,
                f"success slot wrapper status drift: {slot}")
        hashes = status["child_result"]["output_hashes"]
        require(isinstance(hashes, dict) and "prediction.cif" in hashes
                and all(valid_hash(value) for value in hashes.values()),
                f"success slot output_hashes shape drift: {slot}")
        require(hashes["prediction.cif"] == sha(raw_dir / "predictions" / slot / "prediction.cif"),
                f"slot-status prediction.cif hash drift: {slot}")
        if "output-inspection.json" in hashes:
            require(hashes["output-inspection.json"] == sha(raw_dir / "validation" / slot / "output-inspection.json"),
                    f"slot-status output-inspection hash drift: {slot}")
        if "confidence-arrays.npz" in hashes:
            require(hashes["confidence-arrays.npz"] == EXPECTED_CONFIDENCE_PINS["successful"][slot]["sha256"],
                    f"slot-status confidence hash drift: {slot}")
        inspection = load_strict(raw_dir / "validation" / slot / "output-inspection.json")
        require(inspection["coordinate_output"] == f"{EXTERNAL_ROOT}/runs/{slot}/prediction.cif"
                and inspection["confidence_output"] == EXPECTED_CONFIDENCE_NPZ_PATHS["successful"][slot],
                f"success output-inspection external paths drift: {slot}")
    metrics = {}
    aligned = {}
    lig_aligned = {}
    rdkit_used = True
    for slot in SUCCESS_SLOTS:
        pdb = slot.split("_")[0]
        model, a_ca, l_aligned = recompute_model(raw_dir, targets, pdb, slot, native_inventory, reports)
        assert_expected_model(slot, model)
        require(model.get("rdkit_recomputed") is not None
                and model["rdkit_recomputed"]["isomeric_inchikey_matches_expected"] is True
                and model["rdkit_recomputed"]["isomeric_inchikey"] == EXPECTED_ISOMERIC_INCHIKEY,
                f"RDKit recomputation required/failed: {slot}")
        model.pop("rdkit_recomputed", None)
        metrics[slot] = model
        aligned[slot] = a_ca
        lig_aligned[slot] = l_aligned
    require(rdkit_used is True, "RDKit recomputation mandatory for successful slots")
    aligned_coords = {slot: aligned[slot] for slot in SUCCESS_SLOTS}
    for slot in SUCCESS_SLOTS:
        aligned_coords["lig_" + slot] = lig_aligned[slot]
        for loop in metrics[slot]["missing_loop_conformations"]:
            low, high = loop["label_seq"]
            aligned_coords[f"loop_{slot}_{loop['label_seq']}"] = [
                aligned[slot][i].tolist() for i in range(low, high + 1) if i in aligned[slot]
            ]
    cross_seed = cross_seed_metrics(metrics, aligned_coords)
    assert_struct_close(cross_seed, EXPECTED_CROSS_SEED, "cross_seed")
    failed_cif = failed_coordinate_cif_check(raw_dir, targets)
    assert_struct_close(failed_cif, EXPECTED_FAILED_CIF, "failed_cif")
    directional = directional_iptm_summary(confidence)
    assert_struct_close(directional, EXPECTED_DIRECTIONAL_IPTM, "directional_iptm")
    preflight_kib = int(preflight_raw["after_load"]["RssAnon"].split()[0])
    preflight = {
        "source": "provenance/preflight-load-rss.json",
        "after_load_rss_anon_kib": preflight_kib,
        "after_load_rss_anon_bytes": preflight_kib * 1024,
        "after_load_rss_anon_gib": preflight_kib / 1024.0 / 1024.0,
        "contract_rounded_note": "12.2 GiB",
        "corrected_statement": f"{preflight_kib:,} kB = {preflight_kib / 1024.0 / 1024.0:.2f} GiB (not 12.2 GiB)",
    }
    assert_struct_close(preflight, EXPECTED_PREFLIGHT, "preflight")
    ranges = range_summary(metrics, cross_seed, directional, failed_cif)
    assert_struct_close(ranges, EXPECTED_RANGES, "ranges")
    five_hu1_both = {
        "min": min(ranges["ligand_conformer_leakage_rmsd_angstrom"][ref]["min"] for ref in ("5HU1_A", "5HU1_B")),
        "max": max(ranges["ligand_conformer_leakage_rmsd_angstrom"][ref]["max"] for ref in ("5HU1_A", "5HU1_B")),
    }
    assert_struct_close(five_hu1_both, EXPECTED_5HU1_BOTH_CHAIN_RANGE,
                        "5HU1 both-chain ligand conformer leakage range")
    ccd_model = {n: np.array(xyz, dtype=float) for n, xyz in conformer_doc["ccd_conformers"]["Model"]["atoms"].items()}
    ccd_computed = {n: np.array(xyz, dtype=float) for n, xyz in conformer_doc["ccd_conformers"]["Computed"]["atoms"].items()}
    ccd_ideal = {n: np.array(xyz, dtype=float) for n, xyz in conformer_doc["ccd_conformers"]["Ideal"]["atoms"].items()}
    five_a = {n: np.array(xyz, dtype=float) for n, xyz in conformer_doc["five_hu1_chains"]["A"]["atoms"].items()}
    five_b = {n: np.array(xyz, dtype=float) for n, xyz in conformer_doc["five_hu1_chains"]["B"]["atoms"].items()}
    ref_native = {pdb: {a["atom"]: np.array(a["xyz"], dtype=float)
                        for a in load_strict(raw_dir / "inputs" / f"{pdb}_66F_reference.json")["atoms"]}
                  for pdb in ("7D2V", "7D5B")}
    conformer_checks = {
        "ccd_model_vs_5hu1_chain_a_rmsd_angstrom": ligand_only_kabsch_compare(ccd_model, five_a)["rmsd_angstrom"],
        "ccd_model_vs_native_7d2v_rmsd_angstrom": ligand_only_kabsch_compare(ccd_model, ref_native["7D2V"])["rmsd_angstrom"],
        "ccd_model_vs_native_7d5b_rmsd_angstrom": ligand_only_kabsch_compare(ccd_model, ref_native["7D5B"])["rmsd_angstrom"],
        "ccd_computed_vs_native_7d2v_rmsd_angstrom": ligand_only_kabsch_compare(ccd_computed, ref_native["7D2V"])["rmsd_angstrom"],
        "ccd_computed_vs_native_7d5b_rmsd_angstrom": ligand_only_kabsch_compare(ccd_computed, ref_native["7D5B"])["rmsd_angstrom"],
        "ccd_computed_vs_5hu1_chain_a_rmsd_angstrom": ligand_only_kabsch_compare(ccd_computed, five_a)["rmsd_angstrom"],
        "ccd_computed_vs_5hu1_chain_b_rmsd_angstrom": ligand_only_kabsch_compare(ccd_computed, five_b)["rmsd_angstrom"],
        "ccd_ideal_vs_native_7d2v_rmsd_angstrom": ligand_only_kabsch_compare(ccd_ideal, ref_native["7D2V"])["rmsd_angstrom"],
    }
    assert_struct_close(conformer_checks, EXPECTED_CONFORMER_CHECKS, "conformer_reference_checks")
    slots_doc = build_slot_inventory(raw_dir, metrics, failed_cif)
    provenance_doc = build_provenance(raw_dir, targets, contract, provision, external_receipts, confidence,
                                      metrics, unobserved, directional, preflight, conformer_checks)
    historical_doc = build_historical_expected(repo_root)
    chemistry_caveat = provenance_doc["chemistry_caveat"]
    validation_doc = {
        "schema": "reversible-iris-color-change/bace-esmfold2-model-validation/2",
        "alignment_frame": provenance_doc["alignment_frame"],
        "confidence_interpretation": "pLDDT, pTM, ipTM and PAE are model-derived scores, not accuracy.",
        "models": metrics, "cross_seed": cross_seed, "ranges": ranges,
        "ligand_primary_symmetry": provenance_doc["ligand_primary_symmetry"],
        "ligand_conformer_leakage": provenance_doc["training_leakage"]["ligand_conformer_leakage"],
        "chemistry_caveat": chemistry_caveat, "directional_iptm": directional,
        "unobserved_ranges": unobserved, "unvalidated_failed_slot_coordinate_cif": failed_cif,
        "preflight": preflight,
        "claim_boundaries": {
            "confidence_is_not_accuracy": True, "leakage_prone_not_blind_validation": True,
            "same_ligand_66F_homolog_leakage_prone": True, "ligand_conformer_leakage_exposed": True,
            "static_structural_hypotheses_only": True, "no_affinity_claim": True, "no_dynamics_claim": True,
            "no_protonation_claim": True, "no_tautomer_claim": True, "no_selectivity_claim": True,
            "no_experimental_pose_confirmation": True, "zero_eligible_receptor_states": True,
            "docking_eligible": False, "eligible_states": 0, "zero_docking_runs": True,
            "zero_candidate_promotions": True, "all_19_wave13_blockers_unresolved": True,
            "native_redocking_gates_relaxed": False, "severe_geometry_remains_docking_blocker": True,
            "chemistry_flags_inherited_ccd_graph_only": True, "successful_validated_models": 4,
            "coordinate_cif_count": 5,
        },
    }
    independent = load_strict(raw_dir / "provenance" / "independent_revalidation.json")
    require(independent["schema"] == "bace-esmfold2-independent-revalidation/2"
            and set(independent["coordinate_and_rdkit_recomputed"]) == set(SUCCESS_SLOTS),
            "independent revalidation schema/slot drift")
    for slot in SUCCESS_SLOTS:
        ind = independent["coordinate_and_rdkit_recomputed"][slot]
        m = metrics[slot]
        require(close(ind["global_ca_rmsd_angstrom"], m["gross_fold"]["global_ca_rmsd_angstrom"], 1e-9)
                and close(ind["ligand_primary_optimal_sulfone"]["rmsd_angstrom"],
                          m["ligand_primary_optimal_sulfone"]["rmsd_angstrom"], 1e-9)
                and close(ind["ligand_primary_optimal_sulfone"]["max_deviation_angstrom"],
                          m["ligand_primary_optimal_sulfone"]["max_deviation_angstrom"], 1e-9)
                and ind["ligand_primary_optimal_sulfone"]["swap_O11_O12"] == m["ligand_primary_optimal_sulfone"]["swap_O11_O12"]
                and close(ind["ligand_same_frame_auxiliary_only"]["rmsd_angstrom"],
                          m["ligand_same_frame_auxiliary_only"]["rmsd_angstrom"], 1e-9)
                and ind["rdkit"]["isomeric_inchikey"] == EXPECTED_ISOMERIC_INCHIKEY
                and independent["cctbx_recomputed"][slot]["clashscore2"]["summary_results"][""]["clashscore"]
                    == m["cctbx"]["clashscore2"]["clashscore"],
                f"independent revalidation drift: {slot}")
        for state, value in m["native_contact_recovery"].items():
            target_value = ind["native_contact_recovery_primary"][state]
            require(target_value["recovered_primary_optimal"] == value["recovered_count"]
                    and close(target_value["recovered_fraction_primary"], value["recovered_fraction"], 1e-12),
                    f"independent primary contact recovery drift: {slot} {state}")
        for ref, value in m["ligand_conformer_leakage"].items():
            target_value = ind["ligand_conformer_leakage"][ref]
            require(close(target_value["rmsd_angstrom"], value["rmsd_angstrom"], 1e-9)
                    and target_value["swap_O11_O12"] == value["swap_O11_O12"],
                    f"independent conformer leakage drift: {slot} {ref}")
        detail = independent["cctbx_details"][slot]
        require(detail["bonds"]["outlier_count"] == m["cctbx"]["restraint_outlier_details"]["classes"]["bonds"]["outlier_count"]
                and close(detail["bonds"]["worst"]["score"],
                          m["cctbx"]["restraint_outlier_details"]["classes"]["bonds"]["worst"]["score"], 1e-9),
                f"independent bond outlier details drift: {slot}")
    for pdb in ("7D2V", "7D5B"):
        for ind_pair, got_pair in zip(independent["cross_seed"][pdb]["pairwise"], cross_seed[pdb]["pairwise"]):
            require(ind_pair["seed_a"] == got_pair["seed_a"] and ind_pair["seed_b"] == got_pair["seed_b"]
                    and close(ind_pair["ligand_primary_optimal_sulfone_rmsd"],
                              got_pair["ligand_primary_optimal_sulfone_rmsd"], 1e-9)
                    and ind_pair["swap_O11_O12"] == got_pair["swap_O11_O12"],
                    f"independent cross-seed drift: {pdb}")
    ind_failed = independent["unvalidated_failed_slot_coordinate_cif"]
    for key in sorted(ind_failed):
        require(key in failed_cif, f"independent failed_cif unknown key: {key}")
        assert_struct_close(ind_failed[key], failed_cif[key], f"independent_failed_cif.{key}")
    for key in ("coordinate_cif_sha256", "all_coordinates_finite", "sequence_exact_match",
                "protein_atom_inventory_exact", "ligand_chirality_matches_deposited",
                "confidence_array_truncated", "inference_stage_passed", "output_serialization_timed_out"):
        require(key in ind_failed, f"independent failed_cif missing key: {key}")
    for pdb in ("7D2V", "7D5B"):
        assert_struct_close(independent["unobserved_ranges"][pdb], unobserved[pdb],
                            f"independent_unobserved_{pdb}")
    require(independent["preflight"]["after_load_rss_anon_kib"] == preflight_kib
            and close(independent["preflight"]["after_load_rss_anon_gib"],
                      preflight["after_load_rss_anon_gib"], 1e-12),
            "independent preflight drift")
    verify_live_external_files_if_present(external_receipts, confidence)
    bond_ranges = {
        "outlier_count": ranges["combined_restraint_bonds_outliers"],
        "total_count": {str(k): v for k, v in ranges["combined_restraint_bonds_totals"].items()},
        "outlier_percent": ranges["combined_restraint_bonds_outlier_percent"],
        "criterion": "CCTBX combined-restraints score > 4 sigma (minimum reported score > 4.0)",
        "worst": {slot: metrics[slot]["cctbx"]["restraint_outlier_details"]["classes"]["bonds"]["worst"]
                  for slot in SUCCESS_SLOTS},
    }
    return {
        "raw_dir": raw_dir, "repo_root": repo_root,
        "raw_artifacts": {relative: meta(raw_dir / relative) for relative in sorted(actual_files)},
        "raw_tree": tree_record(raw_dir), "external_receipts": external_receipts, "contract": contract,
        "provision": provision, "targets": targets, "confidence": confidence, "runs_index": runs_index,
        "failure_retention": failure_retention, "metrics": metrics, "cross_seed": cross_seed,
        "ranges": ranges, "failed_cif": failed_cif, "directional": directional, "preflight": preflight,
        "unobserved": unobserved, "slots_doc": slots_doc, "provenance_doc": provenance_doc,
        "historical_doc": historical_doc, "validation_doc": validation_doc,
        "independent": independent, "bond_summary": bond_ranges, "rdkit_used": rdkit_used,
    }


def assert_no_unsupported_claims(text: str, label: str) -> None:
    normalized = re.sub(r"\s+", " ", text.lower())
    clauses = re.split(r"[.!?;\n]+|\b(?:but|however|nevertheless|nonetheless|yet)\b", normalized)
    micro = [piece for clause in clauses for piece in clause.split(",")]
    item = (r"(?:(?:binding\s+)?affinity|dynamics|protonation|tautomer(?:ism)?|selectivity|"
            r"experimental\s+pose\s+confirmation|pose\s+recovery|docking|iris\s+efficacy|efficacy|safety|"
            r"reversibility|pharmacokinetics|pk|dose|regimen|clinical\s+readiness)")
    combined = item + r"(?:\s*,\s*" + item + r")*(?:\s*,?\s*(?:and|or)\s*" + item + r")?\s+(?:is|are|was|were|has\s+been|have\s+been)?\s*(?:established|validated|achieved|confirmed|demonstrated|measured|proven|proved|shown|supported)\b"
    patterns = [
        r"\b(?:binding\s+)?affinity\s+(?:is|was|has\s+been)?\s*(?:established|validated|confirmed|demonstrated|measured|proven|proved|shown|supported)\b",
        r"\b(?:dynamics|protonation|tautomerism|selectivity)\s+(?:is|are|was|were|has\s+been|have\s+been)?\s*(?:established|validated|confirmed|demonstrated|measured|proven|proved|shown|supported)\b",
        r"\b(?:experimental\s+)?pose\s+(?:is|was|has\s+been)?\s*(?:confirmed|validated|recovered|determined|established)\b",
        r"\bdocking\s+(?:was|is|has\s+been)\s+(?:performed|completed|validated|confirmed)\b",
        combined,
        r"\b(?:safe|harmless)\s+(?:for|in)\s+(?:humans?|animals?)\b",
        r"\brecommended\s+(?:dose|doses|dosing|regimen|regimens)\b",
        r"\bclinically\s+ready\b",
        r"\bi\s+recommend\b",
    ]
    def check(clause: str, pattern: str) -> None:
        for match in re.finditer(pattern, clause):
            prefix = clause[:match.start()].strip()[-32:]
            if re.search(r"(?:^|\s)(?:no|not|never|without)(?:\s+\w+){0,3}$", prefix):
                continue
            raise ValueError(f"unsupported affirmative claim in {label}: {match.group(0)}")
    for clause in clauses:
        check(clause, combined)
    for clause in micro:
        for pattern in patterns:
            check(clause, pattern)


def assert_no_confidence_as_accuracy(text: str, label: str) -> None:
    normalized = re.sub(r"\s+", " ", text.lower())
    require("not accuracy" in normalized, f"{label}: missing confidence-not-accuracy caveat")
    clauses = re.split(r"[.!?;\n]+", normalized)
    patterns = [
        r"\bconfidence\s+(?:is|are|equals?|=|means)\s+(?:model\s+|prediction\s+)?accuracy\b",
        r"\b(?:plddt|ptm|iptm|pae|confidence)\s+(?:is|are|equals?|means)\s+(?:model\s+)?accuracy\b",
        r"\b(?:plddt|ptm|iptm|pae|confidence)\b[^.]{0,60}\b(?:confirms?|demonstrates?|proves?|validates?|establishes?|shows?)\s+(?:the\s+)?(?:model\s+)?accuracy\b",
        r"\bhigh\s+confidence\s+(?:means|implies|proves|confirms|demonstrates)\s+accuracy\b",
    ]
    for clause in clauses:
        for pattern in patterns:
            for match in re.finditer(pattern, clause):
                prefix = clause[:match.start()].strip()[-24:]
                if re.search(r"\b(?:not|no|never|without)\s*$", prefix):
                    continue
                raise ValueError(f"confidence-as-accuracy claim in {label}: {match.group(0)}")


def assert_leakage_caveat(text: str, label: str, require_conformer: bool = True) -> None:
    normalized = re.sub(r"\s+", " ", text.lower())
    require("september 2021" in normalized, f"{label}: missing September 2021 training cutoff caveat")
    require("leakage-prone" in normalized, f"{label}: missing leakage-prone caveat")
    require("not blind validation" in normalized, f"{label}: missing not-blind-validation caveat")
    clauses = re.split(r"[.!?;\n]+|\b(?:but|however|yet)\b", normalized)
    for clause in clauses:
        for match in re.finditer(r"\bblind\s+validation\b", clause):
            prefix = clause[:match.start()].strip()[-32:]
            if re.search(r"(?:^|\s)(?:no|not|never|neither)(?:\s+\w+){0,3}$", prefix):
                continue
            raise ValueError(f"affirmative blind-validation claim in {label}: {match.group(0)}")
        if "leakage-free" in clause or "leakage free" in clause:
            raise ValueError(f"leakage-free claim in {label}")
    if require_conformer:
        require("5hu1" in normalized and "ccd model" in normalized and "computed" in normalized,
                f"{label}: missing same-ligand 5HU1/CCD Model/Computed conformer leakage caveat")
        require("not independent generation" in normalized,
                f"{label}: missing not-independent-generation caveat")


def assert_correction_statements(report: str, receipt: dict[str, Any], provenance: dict[str, Any],
                                 validation: dict[str, Any]) -> None:
    normalized = re.sub(r"\s+", " ", report.lower())
    required = [
        "models_eligible: 4", "not docking eligibility", "successful_validated_models=4",
        "docking_eligible=false", "eligible_states=0", "only one successful bace1 seed",
        "five coordinate cifs exist", "complete-but-unvalidated", "7d2v seed `20261220`",
        "confidence npz is truncated", "output serialization timed out",
        "o11/o12", "symmetry-equivalent", "auxiliary", "0.541", "0.328", "0.838", "0.740",
        "ccd model", "5hu1 both-chain conformer 0.08–0.21 a", "2.02–2.05 a",
        "leakage-exposed evidence, not independent generation",
        "0.1121–0.1398 a", "66f itself has at least one cctbx combined-restraint outlier in 4/4 models",
        "bond outliers in 3/4 models", "ligand dihedral outliers (5, 0, 6, 6)",
        "planarity outliers (0, 1, 1, 1)", "within 0.052 a",
        "1 loop, 20 diffusion steps, 1 sample", "1800 s wall", "total budget 10800 s",
        "inherited ccd/sdf graph", "neutral ccd protomer", "no protonation or tautomer claim",
        ">4 sigma", "139–176", "3076–3383", "4.5–5.7%", "leu315 c-o", "0.590", "1.233", "40.97",
        "431 bace1", "404 bace2", "rama-z", "omegalyze", "severe geometry remains a docking blocker",
        "unobserved terminal ranges", "n-terminal 1–17", "c-terminal 409–416", "386–386",
        "directional pair-chain iptm", "pair_chains_iptm[0,1]", "pair_chains_iptm[1,0]",
        "0.904–0.913", "0.992–0.993", "12,228,868 kb = 11.66 gib", "not 12.2 gib",
        "no-clobber", "new or empty", "all 19 wave13 blockers", "zero eligible receptor states",
        "zero docking runs", "zero candidate promotions", "confidence is not accuracy",
    ]
    for phrase in required:
        require(phrase in normalized, f"derived report correction/claim phrase missing: {phrase}")
    require(receipt["claim_flags"] == EXPECTED_CLAIM_FLAGS, "receipt claim_flags drift")
    require(receipt["claim_boundary"] == CLAIM_BOUNDARY, "receipt claim_boundary drift")
    require(receipt["chemistry_caveat"] == provenance["chemistry_caveat"]
            and receipt["chemistry_caveat"]["protomer"] == "neutral CCD protomer"
            and receipt["chemistry_caveat"]["protonation_claim"] is False
            and receipt["chemistry_caveat"]["tautomer_claim"] is False
            and receipt["chemistry_caveat"]["severe_geometry_remains_docking_blocker"] is True,
            "received chemistry caveat drift")
    require(validation["chemistry_caveat"] == provenance["chemistry_caveat"]
            and validation["ligand_primary_symmetry"] == receipt["ligand_primary_symmetry"]
            and validation["ligand_conformer_leakage"] == receipt["training_leakage"]["ligand_conformer_leakage"]
            and validation["directional_iptm"] == receipt["directional_iptm"]
            and validation["unobserved_ranges"] == receipt["unobserved_ranges"]
            and validation["preflight"] == receipt["preflight"]
            and validation["unvalidated_failed_slot_coordinate_cif"] == receipt["unvalidated_failed_slot_coordinate_cif"],
            "validation cross-section drift")
    assert_leakage_caveat(report, "derived report", require_conformer=True)
    assert_leakage_caveat(receipt["claim_boundary"], "receipt claim_boundary", require_conformer=True)
    assert_no_confidence_as_accuracy(report, "derived report")
    assert_no_confidence_as_accuracy(receipt["claim_boundary"], "receipt claim_boundary")
    assert_no_unsupported_claims(report, "derived report")


def validate_public_documentation(repo_root: Path, expected_receipt_sha256: str | None = None) -> None:
    root = repo_root.resolve()
    root_readme = root / "README.md"
    analysis_readme = root / "analysis" / "README.md"
    workflow = root / WORKFLOW
    report = root / "analysis" / "bace-esmfold2-hypotheses-run-2026-12-17" / "BACE_ESMFOLD2_HYPOTHESES.md"
    for path in [root_readme, analysis_readme, workflow, report]:
        require(path.is_file() and path.stat().st_size > 0, f"required public documentation/link target missing: {path}")
    root_text = read_text_retry(root_readme, encoding="utf-8")
    analysis_text = read_text_retry(analysis_readme, encoding="utf-8")
    workflow_text = read_text_retry(workflow, encoding="utf-8")
    require("(analysis/bace-esmfold2-hypotheses-run-2026-12-17/BACE_ESMFOLD2_HYPOTHESES.md)" in root_text,
            "root README ESMFold2 report link drift")
    require("(bace-esmfold2-hypotheses-run-2026-12-17/BACE_ESMFOLD2_HYPOTHESES.md)" in analysis_text,
            "analysis README ESMFold2 report link drift")
    key_strings = ["4/6", "24 global model slots", "all 19 Wave13 blockers", "0 eligible receptor states",
                   "0 docking runs", "0 candidate promotions", "five coordinate CIFs", "complete-but-unvalidated",
                   "O11/O12", "leakage-prone", "not blind validation", "not independent generation",
                   "confidence is not accuracy", "14/85/21", "additive", "ESMFold2"]
    require(all(text in root_text for text in key_strings), "root README ESMFold2 claim boundaries drift")
    require(all(text in analysis_text for text in key_strings), "analysis README ESMFold2 claim boundaries drift")
    analysis_pins = re.findall(
        r"analysis/verify_bace_esmfold2_hypotheses\.py\s*\\?\s*--receipt-sha256 ([0-9a-f]{64})",
        analysis_text)
    commands = re.findall(
        r"(?m)^[ \t]*run:[ \t]*(python -B analysis/verify_bace_esmfold2_hypotheses\.py --receipt-sha256 ([0-9a-f]{64}) --json)[ \t]*$",
        workflow_text)
    tests = re.findall(
        r"(?m)^[ \t]*run:[ \t]*(python -B -m unittest analysis\.test_bace_esmfold2_hypotheses -v)[ \t]*$",
        workflow_text)
    unified_commands = re.findall(
        r"(?m)^[ \t]*run:[ \t]*python -B analysis/verify_wave_receipts\.py --check-explorer --json[ \t]*$",
        workflow_text)
    unified_tests = re.findall(
        r"(?m)^[ \t]*run:[ \t]*python -B -m unittest analysis\.test_verify_wave_receipts -v[ \t]*$",
        workflow_text)
    require(len(commands) == len(tests) == len(unified_commands) == len(unified_tests) == 1,
            "CI must contain unique ESMFold2 verification/test and unified verification/test lanes")
    require(len(analysis_pins) == 1 and analysis_pins[0] == commands[0][1],
            "analysis README/CI ESMFold2 receipt pin agreement drift")
    if expected_receipt_sha256 is not None:
        require(analysis_pins[0] == expected_receipt_sha256,
                "external receipt SHA does not match analysis README/CI pin")
    require("analysis.test_bace_esmfold2_hypotheses" in analysis_text
            and f"branches: [main, {BRANCH}]" in workflow_text and "PENDING" not in workflow_text,
            "public test/CI branch/pin drift")
    assert_no_unsupported_claims(root_text, "root README")
    assert_no_unsupported_claims(analysis_text, "analysis README")
    assert_no_confidence_as_accuracy(root_text, "root README")
    assert_no_confidence_as_accuracy(analysis_text, "analysis README")
    assert_leakage_caveat(root_text, "root README", require_conformer=True)
    assert_leakage_caveat(analysis_text, "analysis README", require_conformer=True)
    assert_no_unsupported_claims(read_text_retry(report, encoding="utf-8"), "derived report")


def verify_dossier(
    dossier: Path = DEFAULT_DOSSIER,
    raw_dir: Path = DEFAULT_RAW,
    repo_root: Path = REPO_ROOT,
    expected_receipt_sha256: str | None = None,
    *,
    validate_docs: bool = True,
) -> dict[str, Any]:
    dossier = dossier.resolve()
    receipt_path = dossier / "receipt.json"
    require(receipt_path.is_file(), f"receipt missing: {receipt_path}")
    receipt_sha = sha(receipt_path)
    if expected_receipt_sha256 is not None:
        require(valid_hash(expected_receipt_sha256),
                "expected receipt SHA-256 must be 64 lowercase hexadecimal characters")
        require(receipt_sha == expected_receipt_sha256, "receipt SHA-256 mismatch")
    receipt = load_strict(receipt_path)
    require(isinstance(receipt, dict) and set(receipt) == RECEIPT_KEYS, "receipt top-level schema/keys drift")
    require(receipt["schema"] == "reversible-iris-color-change/bace-esmfold2-hypotheses-receipt/2"
            and receipt["packet"] == PACKET and receipt["date"] == DATE
            and receipt["base_commit"] == BASE_COMMIT and receipt["branch"] == BRANCH
            and receipt["status"] == STATUS and receipt["external_run_root"] == EXTERNAL_ROOT
            and receipt["external_provision_root"] == EXTERNAL_PROVISION_ROOT,
            "receipt identity/status drift")
    actual_files = {path.relative_to(dossier).as_posix() for path in dossier.rglob("*") if path.is_file()}
    require(actual_files == set(RUN_FILES) | {"receipt.json"}, "run directory file inventory drift")
    require(receipt["expected_file_inventory"] == sorted(RUN_FILES)
            and set(receipt["outputs"]) == set(RUN_FILES), "receipt inventory drift")
    for relative, spec in receipt["outputs"].items():
        path = (dossier / relative).resolve()
        require(relative and not relative.startswith("/") and ".." not in Path(relative).parts
                and path.is_relative_to(dossier) and path.is_file() and path.stat().st_size > 0
                and spec == meta(path), f"missing/empty/hash-drift output: {relative}")
    require(set(receipt["analysis_sources"]) == set(SOURCE_SCRIPTS), "analysis source inventory drift")
    for relative, digest in receipt["analysis_sources"].items():
        path = (repo_root / relative).resolve()
        require(path.is_file() and valid_hash(digest) and sha(path) == digest,
                f"analysis source hash drift: {relative}")
    data = derive_raw(raw_dir, repo_root)
    require(data["rdkit_used"] is True,
            "RDKit recomputed flag must be true for standalone verification")
    require(receipt["raw_tree"] == data["raw_tree"] == RAW_TREE, "receipt raw tree drift")
    require(receipt["raw_artifacts"] == data["raw_artifacts"], "receipt raw artifact pins drift")
    external_receipts = data["external_receipts"]
    provision = data["provision"]
    expected_external_pins = {
        "contract_sha256": external_receipts["contract"]["sha256"],
        "contract_md_sha256": external_receipts["contract_md"]["sha256"],
        "provisioning_receipt_sha256": external_receipts["provisioning_receipt"]["sha256"],
        "provisioning_receipt_md_sha256": external_receipts["provisioning_receipt_md"]["sha256"],
        "run_receipt_sha256": external_receipts["run_receipt"]["sha256"],
        "run_report_sha256": external_receipts["run_report"]["sha256"],
        "source_repository": provision["source"]["repository"], "source_tag": provision["source"]["tag"],
        "source_commit": provision["source"]["commit"], "weights_repository": provision["model_artifacts"]["repository"],
        "weights_revision": provision["model_artifacts"]["pinned_revision"],
        "ccd_repository": provision["ccd_artifact"]["repository"],
        "ccd_revision": provision["ccd_artifact"]["pinned_revision"],
        "ccd_sha256": provision["ccd_artifact"]["files"][0]["actual_sha256"],
    }
    require(receipt["external_pins"] == expected_external_pins, "receipt external pins drift")
    require(receipt["settings"] == EXPECTED_INFERENCE_SETTINGS
            and data["contract"]["fixed_inference_settings"] == EXPECTED_INFERENCE_SETTINGS
            and receipt["resource_limits"] == EXPECTED_RESOURCE_LIMITS
            and data["contract"]["resource_limits"] == EXPECTED_RESOURCE_LIMITS
            and receipt["seeds"] == [20261219, 20261220, 20261221], "settings/seeds/resource limits drift")
    scalar_expected = {
        "global_model_cap": 30, "slots_reserved_or_consumed": 6, "remaining_global_cap": 24,
        "planned_model_slots": 6, "successful_model_count": 4, "successful_validated_models": 4,
        "models_eligible_external_label": 4,
        "models_eligible_meaning": "external models_eligible=4 is merely the four successful validated models; not docking eligibility",
        "docking_eligible": False, "eligible_states": 0, "docking_ready_model_count": 0,
        "BACE1_successful_seed_count": 1, "BACE2_successful_seed_count": 3,
        "coordinate_cif_count": 5, "contract_successful_coordinate_cif_count": 4,
        "validated_coordinate_cif_count": 4, "complete_but_unvalidated_coordinate_cif_count": 1,
        "technical_failed_attempt_count": 2, "not_attempted_count": 0, "no_oom": True, "oom_count": 0,
        "retry_count": 0, "retries_allowed": False, "attempts_per_slot": 1, "generated_hypothesis_count": 4,
        "eligible_receptor_state_count": 0, "docking_run_count": 0, "candidate_promotion_count": 0,
        "candidate_promotion_allowed": False, "docking_executed": False, "native_redocking_gates_relaxed": False,
        "wave13_independent_structural_blocker_count": 19, "wave13_blockers_resolved_count": 0,
        "all_19_wave13_blockers_unresolved": True, "unresolved_donor_modeling_limitations_retained": True,
    }
    for key, expected in scalar_expected.items():
        require(receipt[key] == expected, f"receipt scalar drift: {key}")
    assert_struct_close(receipt["unvalidated_failed_slot_coordinate_cif"], data["failed_cif"],
                        "receipt unvalidated_failed_slot_coordinate_cif")
    assert_struct_close(receipt["target_inputs"], data["provenance_doc"]["targets"], "receipt target_inputs")
    assert_struct_close(receipt["unobserved_ranges"], data["unobserved"], "receipt unobserved_ranges")
    assert_struct_close(receipt["training_leakage"], data["provenance_doc"]["training_leakage"], "receipt training_leakage")
    assert_struct_close(receipt["ligand_primary_symmetry"], data["provenance_doc"]["ligand_primary_symmetry"],
                        "receipt ligand_primary_symmetry")
    assert_struct_close(receipt["ligand_conformer_leakage_ranges"],
                        data["ranges"]["ligand_conformer_leakage_rmsd_angstrom"],
                        "receipt ligand_conformer_leakage_ranges")
    assert_struct_close(receipt["chemistry_caveat"], data["provenance_doc"]["chemistry_caveat"],
                        "receipt chemistry_caveat")
    assert_struct_close(receipt["bond_outlier_summary"], data["bond_summary"], "receipt bond_outlier_summary")
    assert_struct_close(receipt["directional_iptm"], data["directional"], "receipt directional_iptm")
    assert_struct_close(receipt["preflight"], data["preflight"], "receipt preflight")
    assert_struct_close(receipt["reporting_corrections"], data["provenance_doc"]["reporting_corrections"],
                        "receipt reporting_corrections")
    assert_struct_close(receipt["alignment_frame"], data["provenance_doc"]["alignment_frame"],
                        "receipt alignment_frame")
    require(receipt["confidence_interpretation"] ==
            "pLDDT, pTM, ipTM and PAE are model-derived scores, not accuracy; directional pair_chains_iptm[0,1] and [1,0] are reported separately.",
            "receipt confidence interpretation drift")
    assert_struct_close(receipt["slots"], data["slots_doc"]["slots"], "receipt slots")
    assert_struct_close(receipt["failure_retention"], {
        "failed_slots": data["slots_doc"]["failed_slots"],
        "policy": data["failure_retention"]["policy"],
    }, "receipt failure retention")
    assert_struct_close(receipt["ranges"], data["ranges"], "receipt ranges")
    assert_struct_close(receipt["cross_seed"], data["cross_seed"], "receipt cross_seed")
    require(receipt["claim_flags"] == EXPECTED_CLAIM_FLAGS, "receipt claim_flags drift")
    require(receipt["claim_boundary"] == CLAIM_BOUNDARY, "receipt claim_boundary drift")
    expected_unified = {
        "additive_esmfold2_hypotheses_receipt": True,
        "included_in_unified_numerical_wave_count": False,
        "existing_unified_counts_expected": {"runs": 14, "outputs": 85, "tracked_input_pins": 21},
        "unified_wave_receipt_counts_modified": False, "wave13_wave14_receipts_modified": False,
        "expanded_donor_and_human_iris_packets_modified": False,
    }
    require(receipt["unified_wave_accounting"] == expected_unified, "unified wave accounting drift")
    expected_hist = {
        key: data["historical_doc"][key] for key in
        ("wave11", "wave12", "wave13", "wave14", "expanded_donor_raw", "expanded_donor_run",
         "human_iris_raw", "human_iris_run")
    }
    require(receipt["historical_preservation"] == expected_hist, "historical preservation drift")
    for key, expected in EXPECTED_HISTORICAL.items():
        require(data["historical_doc"][key] == expected, f"historical tree drift: {key}")
    require(data["historical_doc"]["wave13_receipt_sha256"] == EXPECTED_HISTORICAL_RECEIPTS["wave13"]
            and data["historical_doc"]["wave14_receipt_sha256"] == EXPECTED_HISTORICAL_RECEIPTS["wave14"]
            and data["historical_doc"]["expanded_donor_receipt_sha256"] == EXPECTED_HISTORICAL_RECEIPTS["expanded_donor"]
            and data["historical_doc"]["human_iris_receipt_sha256"] == EXPECTED_HISTORICAL_RECEIPTS["human_iris"],
            "historical receipt SHA-256 drift")
    expected_docs = {
        "source_provenance.json": data["provenance_doc"],
        "slot_inventory.json": data["slots_doc"],
        "model_validation.json": data["validation_doc"],
        "historical_preservation.json": data["historical_doc"],
        "independent_revalidation.json": data["independent"],
    }
    for relative, expected in expected_docs.items():
        actual = load_strict(dossier / relative)
        assert_struct_close(actual, expected, relative)
    actual_report = read_text_retry(dossier / "BACE_ESMFOLD2_HYPOTHESES.md", encoding="utf-8")
    expected_report = build_report({**receipt, "source_provenance": data["provenance_doc"]},
                                   data["slots_doc"], data["validation_doc"])
    require(actual_report == expected_report, "derived report canonical text drift")
    assert_correction_statements(actual_report, receipt, data["provenance_doc"], data["validation_doc"])
    assert_leakage_caveat(actual_report, "derived report", require_conformer=True)
    assert_leakage_caveat(receipt["claim_boundary"], "receipt claim_boundary", require_conformer=True)
    assert_no_confidence_as_accuracy(actual_report, "derived report")
    assert_no_unsupported_claims(actual_report, "derived report")
    assert_no_confidence_as_accuracy(load_strict(dossier / "source_provenance.json")["claim_boundary"],
                                     "source provenance claim boundary")
    assert_leakage_caveat(load_strict(dossier / "source_provenance.json")["claim_boundary"],
                          "source provenance claim boundary", require_conformer=True)
    if validate_docs:
        validate_public_documentation(repo_root, expected_receipt_sha256)
    return {
        "ok": True,
        "status": STATUS,
        "receipt": str(receipt_path),
        "receipt_sha256": receipt_sha,
        "raw_file_count": len(data["raw_artifacts"]),
        "raw_tree": data["raw_tree"],
        "planned_model_slots": 6,
        "successful_validated_models": 4,
        "technical_failed_attempt_count": 2,
        "coordinate_cif_count": 5,
        "complete_but_unvalidated_coordinate_cif_count": 1,
        "eligible_receptor_states": 0,
        "docking_eligible": False,
        "docking_runs": 0,
        "candidate_promotions": 0,
        "remaining_global_model_slots": 24,
        "wave13_blockers_unresolved": 19,
        "rdkit_recomputed": data["rdkit_used"],
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dossier", type=Path, default=DEFAULT_DOSSIER)
    parser.add_argument("--raw-dir", type=Path, default=DEFAULT_RAW)
    parser.add_argument("--repo-root", type=Path, default=REPO_ROOT)
    parser.add_argument("--receipt-sha256", required=True)
    parser.add_argument("--json", action="store_true")
    parser.add_argument("--no-docs-check", action="store_true")
    args = parser.parse_args(argv)
    try:
        result = verify_dossier(dossier=args.dossier, raw_dir=args.raw_dir, repo_root=args.repo_root,
                                expected_receipt_sha256=args.receipt_sha256,
                                validate_docs=not args.no_docs_check)
    except (ValueError, OSError, json.JSONDecodeError) as exc:
        print(json.dumps({"ok": False, "error": str(exc)}, indent=2) if args.json else f"ERROR: {exc}")
        return 1
    print(json.dumps(result, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
