"""Verify the selected computational artifact bytes; this is not scientific validation."""
import argparse
import hashlib
import json
import re
from math import isfinite
from pathlib import Path
from statistics import median

ROOT = Path(__file__).resolve().parent
PAIRED_RECEIPT_SCHEMA = "washout-paired-design-simulation-receipt/2"
PAIRED_SOURCES = {"simulate_washout_design.py", "washout_design.py", "washout_model.py", "fit_washout.py"}
PAIRED_OUTPUTS = {"results.json", "MODEL_REPORT.md"}
NESTED_DESIGNS = (("full", "reduced"), ("full", "minimal"), ("reduced", "minimal"))
DECISION_FIELDS = (
    "half_time_ratio_below_proposed_threshold",
    "both_arms_day14_recovery_at_least_proposed_threshold",
    "both_proposed_conditions_met",
)
REQUIRED_READOUTS = ("total", "old_fraction", "compound")
PAIRED_ARMS = ("KT-939_synthetic", "thiamidol_synthetic")
DESIGN_NAMES = ("full", "reduced", "minimal")
DESIGN_OUTPUT_KEYS = {"system_accounting", "summary", "records", "no_isotope_control"}
FORBIDDEN_REPORTING_KEYS = frozenset({
    "wilson_95_interval", "matched_aggregate", "scenario_pooled", "pooled_scenario",
    "scenario_aggregate", "pooled_summary", "cross_scenario_summary",
})
ISOTOPE_READOUT_KEYS = {"required", "fit_field", "interpretation"}
ISOTOPE_READOUT_INTERPRETATION = "old_new_pool_identifiability_only_not_an_assay_lod_measurement"
DESIGN_DECLARATION_KEYS = {
    "timepoints_days", "replicates", "systems", "system_accounting", "readout_flags",
}


def digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def _unique_archive_fields(pairs):
    fields = {}
    for name, value in pairs:
        if name in fields:
            raise ValueError(f"Duplicate archive JSON field: {name}")
        fields[name] = value
    return fields


def load_unique_json(data: bytes):
    """Parse archive JSON bytes strictly, rejecting duplicate fields at any nesting depth."""
    return json.loads(data, object_pairs_hook=_unique_archive_fields)


def verify_paired_washout(folder, assumptions, *, source_root=ROOT, expected_receipt_sha256=None):
    """Check the paired run's files and optionally its independently recorded receipt digest."""
    if expected_receipt_sha256 is not None and (
            not isinstance(expected_receipt_sha256, str)
            or re.fullmatch(r"[0-9a-f]{64}", expected_receipt_sha256) is None):
        raise ValueError("Expected receipt SHA-256 must contain 64 lowercase hexadecimal characters.")
    receipt_bytes = (folder / "receipt.json").read_bytes()
    receipt_sha256 = hashlib.sha256(receipt_bytes).hexdigest()
    if expected_receipt_sha256 is not None and receipt_sha256 != expected_receipt_sha256:
        raise ValueError("Paired washout receipt differs from the expected SHA-256.")
    receipt = json.loads(receipt_bytes.decode("utf-8-sig"), object_pairs_hook=_unique_archive_fields)
    if not isinstance(receipt, dict) or receipt.get("schema_version") != PAIRED_RECEIPT_SCHEMA:
        raise ValueError("Expected a version 2 paired washout receipt.")
    sources = receipt.get("analysis_scripts")
    outputs = receipt.get("outputs")
    if not isinstance(sources, dict) or set(sources) != PAIRED_SOURCES:
        raise ValueError("Paired washout receipt must name all four runtime sources.")
    if not isinstance(outputs, dict) or set(outputs) != PAIRED_OUTPUTS:
        raise ValueError("Paired washout receipt must name both output files.")
    if receipt.get("script_sha256") != sources["simulate_washout_design.py"]:
        raise ValueError("Paired washout CLI hashes disagree in the receipt.")
    if digest(assumptions) != receipt.get("assumptions_sha256"):
        raise ValueError(f"Paired washout assumptions differ from the receipt: {assumptions}")
    for name, expected_hash in sorted(sources.items()):
        if digest(source_root / name) != expected_hash:
            raise ValueError(f"Paired washout source differs from the receipt: {name}")
    for name, spec in sorted(outputs.items()):
        path = (folder / name).resolve()
        if not path.is_relative_to(folder.resolve()):
            raise ValueError(f"Paired washout output points outside the run directory: {name}")
        if (not isinstance(spec, dict) or not path.is_file() or
                path.stat().st_size != spec.get("bytes") or digest(path) != spec.get("sha256")):
            raise ValueError(f"Paired washout output differs from the receipt: {name}")
    return {
        "run_directory": str(folder),
        "receipt_schema": PAIRED_RECEIPT_SCHEMA,
        "receipt_sha256": receipt_sha256,
        "outputs_verified": len(outputs),
        "results_sha256": outputs["results.json"]["sha256"],
        "sources_verified": len(sources),
        "assumptions_verified": True,
        "scientific_validity": "not established by file hashes",
    }


def _paired_decisions(records):
    decisions = {}
    for record in records:
        system = record["system"]
        if not isinstance(system, str) or not system.strip() or system != system.strip():
            raise ValueError("Synthetic system identity must be a nonempty unambiguous string.")
        replicate = record.get("replicate")
        if not ((type(replicate) is int and replicate >= 0)
                or (isinstance(replicate, str) and replicate and replicate.strip() == replicate)):
            raise ValueError("Synthetic replicate identity must be a nonnegative integer or nonempty trimmed string.")
        key = (system, replicate)
        if key in decisions:
            raise ValueError(f"Duplicate synthetic pair: {key}")
        decision = record.get("decision")
        if not isinstance(decision, dict) or decision.get("status") not in ("evaluable", "not_evaluable"):
            raise ValueError(f"Unknown synthetic decision status for pair {key}")
        if decision["status"] == "evaluable":
            ratio = decision.get("symmetric_half_time_ratio")
            if type(ratio) not in (int, float) or ratio < 1 or not isfinite(ratio):
                raise ValueError("Evaluable fits require a finite symmetric half-time ratio of at least one")
        decisions[key] = decision
    return decisions


def _pair_order(key):
    system, replicate = key
    return system, isinstance(replicate, str), replicate


def _decisions_by_system(decisions):
    """Group exact system/replicate decisions by their nonempty system identity."""
    grouped = {}
    for (system, replicate), decision in decisions.items():
        if not isinstance(system, str) or not system.strip() or system != system.strip():
            raise ValueError("Synthetic system identity must be a nonempty unambiguous string.")
        grouped.setdefault(system, {})[(system, replicate)] = decision
    return grouped


def _condition_state(decision, field):
    if decision["status"] == "not_evaluable":
        return "not_evaluable"
    value = decision.get(field)
    if decision["status"] != "evaluable" or type(value) is not bool:
        raise ValueError(f"Invalid synthetic decision for {field}")
    return "met" if value else "unmet"


def _ratio_cutoff_sensitivity(ratios, cutoffs):
    """Describe strict ratio-only comparisons for the same evaluable pairs."""
    counts = []
    for cutoff in cutoffs:
        classifications = [(before < cutoff, after < cutoff) for _, before, after in ratios]
        counts.append({
            "cutoff": cutoff,
            "baseline_below": sum(before for before, _ in classifications),
            "nested_below": sum(after for _, after in classifications),
            "disagreements": sum(before != after for before, after in classifications),
        })
    windows = [
        {
            "system": system,
            "replicate": replicate,
            "baseline_ratio": before,
            "nested_ratio": after,
            "lower_exclusive": min(before, after),
            "upper_inclusive": max(before, after),
        }
        for (system, replicate), before, after in ratios
        if before != after
    ]
    return {"operator": "<", "counts": counts, "disagreement_windows": windows}


def _three_design_agreement(decisions, cutoffs):
    common = set.intersection(*(set(pairs) for pairs in decisions.values()))
    observed = set().union(*decisions.values())
    total_distinct_pairs = len(observed)
    coverage = {
        design: {
            "observed_pairs": len(pairs),
            "absent_pairs": total_distinct_pairs - len(pairs),
            "observed_outside_match": len(pairs) - len(common),
        }
        for design, pairs in decisions.items()
    }
    ratios = []
    excluded = []
    for key in sorted(observed, key=_pair_order):
        absent = [design for design, pairs in decisions.items() if key not in pairs]
        unevaluable = [design for design, pairs in decisions.items()
                       if key in pairs and pairs[key]["status"] == "not_evaluable"]
        if absent or unevaluable:
            excluded.append({"system": key[0], "replicate": key[1],
                             "absent_designs": absent, "unevaluable_designs": unevaluable})
        else:
            ratios.append([pairs[key]["symmetric_half_time_ratio"] for pairs in decisions.values()])
    counts = []
    for cutoff in cutoffs:
        all_below = sum(max(values) < cutoff for values in ratios)
        all_at_or_above = sum(min(values) >= cutoff for values in ratios)
        counts.append({"cutoff": cutoff, "all_below": all_below, "all_at_or_above": all_at_or_above,
                       "designs_disagree": len(ratios) - all_below - all_at_or_above})
    return {"pairs_in_any_design": total_distinct_pairs, "coverage_by_design": coverage,
            "matched_pairs": len(common), "evaluable_in_all_three": len(ratios),
            "excluded_from_ratio_agreement": excluded,
            "unevaluable_in_one_or_more": len(common) - len(ratios), "operator": "<", "counts": counts}


def _paired_scenarios(results):
    if (results.get("schema_version") != "washout-paired-design-simulation/2"
            or results.get("data_kind") != "synthetic"):
        raise ValueError("Expected version 2 paired synthetic washout results.")
    scenarios = results["scenarios"]
    names = set()
    for scenario in scenarios:
        name = scenario["name"]
        if not isinstance(name, str) or not name.strip():
            raise ValueError("Synthetic scenario name must be a nonempty string.")
        if name in names:
            raise ValueError(f"Duplicate synthetic scenario name: {name}")
        names.add(name)
    return scenarios


def scenario_summary(results):
    """Per-scenario observed-pair counts per design; descriptive only."""
    rows = {}
    for scenario in _paired_scenarios(results):
        decisions = {
            name: _paired_decisions(scenario["designs"][name]["records"])
            for name in ("full", "reduced", "minimal")
        }
        agreement = _three_design_agreement(decisions, ())
        grouped = {design: _decisions_by_system(pairs) for design, pairs in decisions.items()}
        systems = sorted(set().union(*(set(pairs) for pairs in grouped.values())))
        by_system = {}
        for system in systems:
            system_decisions = {
                design: pairs.get(system, {}) for design, pairs in grouped.items()
            }
            system_agreement = _three_design_agreement(system_decisions, ())
            by_system[system] = {
                "observed_pairs_by_design": {
                    design: counts["observed_pairs"]
                    for design, counts in system_agreement["coverage_by_design"].items()
                },
                "pairs_in_any_design": system_agreement["pairs_in_any_design"],
                "matched_pairs": system_agreement["matched_pairs"],
                "shared_evaluable_pairs": system_agreement["evaluable_in_all_three"],
                "unevaluable_within_shared_pairs": system_agreement["unevaluable_in_one_or_more"],
            }
        rows[scenario["name"]] = {
            "true_synthetic_ratio": scenario["half_time_ratio"],
            "pairs_in_any_design": agreement["pairs_in_any_design"],
            "observed_pairs_by_design": {
                design: counts["observed_pairs"]
                for design, counts in agreement["coverage_by_design"].items()
            },
            "shared_evaluable_pairs": agreement["evaluable_in_all_three"],
            "unevaluable_within_shared_pairs": agreement["unevaluable_in_one_or_more"],
            "by_system": by_system,
        }
    return {
        "interpretation": (
            "descriptive per-scenario pair counts; nested designs reuse observations and "
            "within-system replicates are correlated, so these are not independent observations"
        ),
        "scenarios": rows,
    }


def _forbidden_reporting_key(key):
    lowered = key.lower()
    return (
        lowered in FORBIDDEN_REPORTING_KEYS
        or lowered == "pooled"
        or lowered.startswith("pooled_")
        or "_pooled" in lowered
        or lowered.startswith("matched_aggregate")
        or lowered.startswith("wilson")
    )


def _reporting_key_violations(value, path="results"):
    violations = []
    if isinstance(value, dict):
        for key, child in value.items():
            if isinstance(key, str) and _forbidden_reporting_key(key):
                violations.append(f"{path}.{key}")
            violations.extend(_reporting_key_violations(child, f"{path}.{key}"))
    elif isinstance(value, list):
        for index, child in enumerate(value):
            violations.extend(_reporting_key_violations(child, f"{path}[{index}]"))
    return violations


def _require_complete_readouts(flags, label):
    if (not isinstance(flags, dict) or set(flags) != set(REQUIRED_READOUTS)
            or any(flags[readout] is not True for readout in REQUIRED_READOUTS)):
        raise ValueError(
            f"{label} must retain total melanin, isotope old_fraction, and free compound readouts."
        )


def verify_reporting_invariants(results):
    """Fail closed on pooled or inferential reporting and missing mandatory readouts.

    This validates the serialized shape of one paired synthetic run. It checks
    reporting rules, not scientific validity, and never modifies the input.
    """
    if not isinstance(results, dict):
        raise ValueError("Paired washout results must be a JSON object.")
    if results.get("schema_version") != "washout-paired-design-simulation/2":
        raise ValueError("Expected version 2 paired synthetic washout results.")
    if results.get("data_kind") != "synthetic":
        raise ValueError("Paired washout results must remain synthetic.")
    violations = _reporting_key_violations(results)
    if violations:
        raise ValueError(
            "Forbidden pooled or inferential reporting fields: " + ", ".join(sorted(violations))
        )
    for key in ("summary", "decision_counts", "aggregate", "pooled_summary", "cross_scenario_summary"):
        if key in results:
            raise ValueError(f"Scenario-pooled top-level field is forbidden: {key}")
    isotope = results.get("isotope_readout")
    if (not isinstance(isotope, dict) or set(isotope) != ISOTOPE_READOUT_KEYS
            or isotope.get("required") is not True
            or isotope.get("fit_field") != "old_fraction"
            or isotope.get("interpretation") != ISOTOPE_READOUT_INTERPRETATION):
        raise ValueError("The isotope old_fraction readout must remain mandatory.")
    controls = results.get("negative_controls")
    no_isotope = controls.get("no_isotope") if isinstance(controls, dict) else None
    if (not isinstance(no_isotope, dict)
            or no_isotope.get("status") != "diagnostic_only_isotope_remains_mandatory"):
        raise ValueError("No-isotope fits must remain diagnostic-only negative controls.")
    designs = results.get("designs")
    if not isinstance(designs, dict) or set(designs) != set(DESIGN_NAMES):
        raise ValueError("Full, reduced, and minimal design declarations are required.")
    for design_name, design in designs.items():
        if not isinstance(design, dict) or set(design) != DESIGN_DECLARATION_KEYS:
            raise ValueError(
                f"Design {design_name} declaration must contain only timepoints, replicates, "
                "systems, accounting, and readout flags."
            )
        _require_complete_readouts(design["readout_flags"], f"Design {design_name}")
    scenarios = results.get("scenarios")
    if not isinstance(scenarios, list) or not scenarios:
        raise ValueError("Paired washout results must contain scenarios.")
    seen_scenarios = set()
    total_records = 0
    total_arm_records = 0
    for scenario in scenarios:
        if not isinstance(scenario, dict):
            raise ValueError("Each scenario must be an object.")
        scenario_name = scenario.get("name")
        if (not isinstance(scenario_name, str) or not scenario_name.strip()
                or scenario_name in seen_scenarios):
            raise ValueError("Scenario names must be nonempty and unique.")
        seen_scenarios.add(scenario_name)
        if set(scenario) != {"name", "half_time_ratio", "designs"}:
            raise ValueError(
                f"Scenario {scenario_name} must not mix designs or carry a pooled summary."
            )
        scenario_designs = scenario.get("designs")
        if not isinstance(scenario_designs, dict) or set(scenario_designs) != set(DESIGN_NAMES):
            raise ValueError(
                f"Scenario {scenario_name} must keep full, reduced, and minimal designs separate."
            )
        for design_name, output in scenario_designs.items():
            label = f"{scenario_name}/{design_name}"
            if not isinstance(output, dict):
                raise ValueError(f"{label} output must be an object.")
            if set(output) != DESIGN_OUTPUT_KEYS:
                raise ValueError(
                    f"{label} output fields must stay limited to its own summary, records, "
                    "accounting, and matched control."
                )
            records = output.get("records")
            summary = output.get("summary")
            if not isinstance(records, list) or not records:
                raise ValueError(f"{label} must contain primary paired records.")
            if not isinstance(summary, dict):
                raise ValueError(f"{label} must contain a design-level summary.")
            if type(summary.get("n_pairs")) is not int or summary["n_pairs"] != len(records):
                raise ValueError(
                    f"{label} summary counts must stay within that scenario/design, not pooled."
                )
            semantics = summary.get("summary_semantics")
            if (not isinstance(semantics, str)
                    or "within_one_scenario_design_only" not in semantics
                    or "scenario_pooling" not in semantics):
                raise ValueError(f"{label} summary must declare descriptive, unpooled semantics.")
            _paired_decisions(records)
            for record in records:
                if record.get("scenario") != scenario_name or record.get("design") != design_name:
                    raise ValueError(f"{label} record labels must match their enclosing design.")
                if record.get("scenario_half_time_ratio") != scenario.get("half_time_ratio"):
                    raise ValueError(f"{label} record ratio must match its enclosing scenario.")
                arms = record.get("arms")
                if not isinstance(arms, dict) or set(arms) != set(PAIRED_ARMS):
                    raise ValueError(f"{label} record must contain both paired arm fits.")
                for arm_name, arm in arms.items():
                    _require_complete_readouts(
                        arm.get("readout_flags") if isinstance(arm, dict) else None,
                        f"{label} arm fit {arm_name}",
                    )
                    total_arm_records += 1
            control = output.get("no_isotope_control")
            if not isinstance(control, dict):
                raise ValueError(f"{label} must retain its matched no-isotope control.")
            for summary_key in ("primary_summary", "no_isotope_summary"):
                control_summary = control.get(summary_key)
                if (not isinstance(control_summary, dict)
                        or type(control_summary.get("n_pairs")) is not int
                        or control_summary["n_pairs"] != len(records)):
                    raise ValueError(
                        f"{label} {summary_key} must stay matched within this scenario/design."
                    )
            matching = control.get("matching")
            if not isinstance(matching, str) or "no_scenario_pooling" not in matching:
                raise ValueError(f"{label} no-isotope control must declare no scenario pooling.")
            if control.get("interpretation") != (
                    "structural_identifiability_diagnostic_not_an_assay_LOD_measurement"):
                raise ValueError(f"{label} no-isotope control must remain an identifiability diagnostic.")
            total_records += len(records)
    return {
        "schema_version": results["schema_version"],
        "scenarios": len(scenarios),
        "designs_per_scenario": len(DESIGN_NAMES),
        "scenario_design_summaries": len(scenarios) * len(DESIGN_NAMES),
        "primary_records": total_records,
        "arm_records": total_arm_records,
        "required_readouts": list(REQUIRED_READOUTS),
        "forbidden_fields_absent": sorted(FORBIDDEN_REPORTING_KEYS),
        "scenario_design_counts_separate": True,
        "isotope_readout_mandatory": True,
        "no_isotope_control": "diagnostic_only",
        "unknown_decision_statuses": 0,
    }


def _matched_comparison_counts(matches, cutoffs):
    """Reuse condition and strict-cutoff logic for total and per-system matches."""
    condition_counts = {}
    for field in DECISION_FIELDS:
        transitions = {}
        for _, before, after in matches:
            label = f"{_condition_state(before, field)}_to_{_condition_state(after, field)}"
            transitions[label] = transitions.get(label, 0) + 1
        condition_counts[field] = transitions
    ratios = [
        (key, before["symmetric_half_time_ratio"], after["symmetric_half_time_ratio"])
        for key, before, after in matches
        if before["status"] == after["status"] == "evaluable"
    ]
    return {
        "matched_pairs": len(matches),
        "ratio_change_evaluable_pairs": len(ratios),
        "conditions": condition_counts,
        "ratio_only_cutoff_sensitivity": _ratio_cutoff_sensitivity(ratios, cutoffs),
    }, ratios


def compare_nested_designs(results, *, additional_cutoffs=()):
    """Compare proposed conditions over exact system/replicate matches per scenario."""
    scenarios = _paired_scenarios(results)
    proposed_cutoff = results["proposed_decision_metadata"]["symmetric_half_time_ratio"]["threshold"]
    cutoffs = sorted({proposed_cutoff - 0.01, proposed_cutoff, proposed_cutoff + 0.01, *additional_cutoffs})
    comparisons = []
    three_design_agreement = []
    for scenario in scenarios:
        decisions = {
            name: _paired_decisions(scenario["designs"][name]["records"])
            for name in ("full", "reduced", "minimal")
        }
        for baseline, nested in NESTED_DESIGNS:
            parent = decisions[baseline]
            child = decisions[nested]
            if not child or child.keys() - parent.keys():
                raise ValueError(f"Expected {nested} pairs nested in {baseline} for {scenario['name']}")
            matches = [(key, parent[key], child[key]) for key in sorted(child, key=_pair_order)]
            matched_counts, ratios = _matched_comparison_counts(matches, cutoffs)
            changes = [abs(after - before) for _, before, after in ratios]
            matches_by_system = {}
            for match in matches:
                matches_by_system.setdefault(match[0][0], []).append(match)
            by_system = {}
            for system, system_parent in sorted(_decisions_by_system(parent).items()):
                system_matches = matches_by_system.get(system, [])
                system_counts, _ = _matched_comparison_counts(system_matches, cutoffs)
                by_system[system] = {
                    **system_counts,
                    "baseline_only_pairs": len(system_parent) - len(system_matches),
                }
            comparisons.append({
                "scenario": scenario["name"],
                "true_synthetic_ratio": scenario["half_time_ratio"],
                "baseline_design": baseline,
                "nested_design": nested,
                **matched_counts,
                "baseline_only_pairs": len(parent) - len(matches),
                "median_absolute_ratio_change": median(changes) if changes else None,
                "by_system": by_system,
            })
        three_design_agreement.append({"scenario": scenario["name"],
                                       **_three_design_agreement(decisions, cutoffs)})
    return {
        "interpretation": "descriptive matched synthetic fits per scenario",
        "three_design_ratio_agreement": three_design_agreement,
        "proposed_ratio_cutoff": proposed_cutoff,
        "comparisons": comparisons,
    }


def check():
    checked = 0
    for name, key in [
        ("feasibility-run-2026-10-17", "outputs"),
        ("exposure-run-2026-10-17", "outputs"),
        ("binding-benchmark-run-2026-10-17", "outputs"),
        ("ampyrone-data-run-2026-10-17", "outputs"),
        ("withdrawal-evidence-run-2026-10-17", "outputs"),
        ("recovery-identifiability-run-2026-10-17", "outputs"),
        ("kt939-comparison-run-2026-10-22", "outputs"),
        ("mst-cross-source-run-2026-12-11", "outputs"),
        ("hue-window-run-2026-10-26-calibrated", "outputs"),
        ("iris-atlas-run-2026-10-17", "outputs"),
        ("workbench-comparison-2026-10-17", "files"),
        ("target-snapshots-2026-10-17", None),
    ]:
        folder = ROOT / name
        receipt = load_unique_json((folder / "receipt.json").read_bytes())
        entries = ((row["file"], row) for row in receipt) if key is None else receipt[key].items()
        for relative, spec in entries:
            path = (folder / relative).resolve()
            if not path.is_relative_to(folder.resolve()):
                raise ValueError("Unexpected path outside receipt folder.")
            if not path.is_file() or path.stat().st_size != spec["bytes"] or digest(path) != spec["sha256"]:
                raise ValueError("Artifact mismatch: " + str(path))
            checked += 1
    model = load_unique_json((ROOT / "feasibility-run-2026-10-17" / "receipt.json").read_bytes())
    atlas = load_unique_json((ROOT / "iris-atlas-run-2026-10-17" / "receipt.json").read_bytes())
    if digest(ROOT / "simulate_feasibility.py") != model["script_sha256"]:
        raise ValueError("Model source differs from run receipt.")
    if digest(ROOT / "check_iris_targets.py") != atlas["script_sha256"]:
        raise ValueError("Iris analysis source differs from run receipt.")
    hue = load_unique_json((ROOT / "hue-window-run-2026-10-26-calibrated" / "receipt.json").read_bytes())
    if digest(ROOT / "simulate_hue_window.py") != hue["script_sha256"]:
        raise ValueError("Hue-window source differs from run receipt.")
    if load_unique_json((ROOT / "hue_window_assumptions.json").read_bytes()) != hue["assumptions"]:
        raise ValueError("Hue-window assumptions differ from run receipt.")
    for relative, spec in hue["inputs"].items():
        path = ROOT / relative
        if path.stat().st_size != spec["bytes"] or digest(path) != spec["sha256"]:
            raise ValueError("Hue-window input differs from run receipt: " + relative)
        checked += 1
    exposure = load_unique_json((ROOT / "exposure-run-2026-10-17" / "receipt.json").read_bytes())
    if digest(ROOT / "simulate_exposure.py") != exposure["script_sha256"]:
        raise ValueError("Exposure source differs from run receipt.")
    if load_unique_json((ROOT / "exposure_assumptions.json").read_bytes()) != exposure["assumptions"]:
        raise ValueError("Exposure assumptions differ from run receipt.")
    binding = load_unique_json((ROOT / "binding-benchmark-run-2026-10-17" / "receipt.json").read_bytes())
    if digest(ROOT / "build_binding_benchmark.py") != binding["script_sha256"]:
        raise ValueError("Binding benchmark source differs from run receipt.")
    if digest(ROOT / "binding_benchmark_inputs.json") != binding["input_sha256"]:
        raise ValueError("Binding benchmark inputs differ from run receipt.")
    ampyrone = load_unique_json((ROOT / "ampyrone-data-run-2026-10-17" / "receipt.json").read_bytes())
    for script, expected_hash in ampyrone["analysis_scripts"].items():
        if digest(ROOT / script) != expected_hash:
            raise ValueError("Ampyrone analysis source differs from receipt: " + script)
    for folder, script, input_file, input_key in [
        ("withdrawal-evidence-run-2026-10-17", "extract_withdrawal_evidence.py", "withdrawal_clinical_inputs.json", "clinical_inputs_sha256"),
        ("recovery-identifiability-run-2026-10-17", "demonstrate_recovery_identifiability.py", "recovery_identifiability_assumptions.json", "assumptions_sha256"),
    ]:
        run_receipt = load_unique_json((ROOT / folder / "receipt.json").read_bytes())
        if digest(ROOT / script) != run_receipt["script_sha256"] or digest(ROOT / input_file) != run_receipt[input_key]:
            raise ValueError("Recovery/withdrawal source or input differs from receipt: " + script)
    comparison = load_unique_json((ROOT / "kt939-comparison-run-2026-10-22" / "receipt.json").read_bytes())
    if digest(ROOT / "compare_kt939_thiamidol.py") != comparison["script_sha256"]:
        raise ValueError("KT-939 comparison script differs from run receipt.")
    reference = ROOT / "binding-benchmark-run-2026-10-17/pubchem/thiamidol.pubchem.json"
    if digest(reference) != comparison["reference_sha256"]:
        raise ValueError("KT-939 comparison reference differs from run receipt.")
    mst = load_unique_json((ROOT / "mst-cross-source-run-2026-12-11" / "receipt.json").read_bytes())
    if digest(ROOT / "compare_mst_sources_2026.py") != mst["script_sha256"]:
        raise ValueError("MST cross-source script differs from run receipt.")
    if digest(ROOT / "mst-cross-source-2026-assumptions.json") != mst["assumptions_sha256"]:
        raise ValueError("MST cross-source assumptions differ from run receipt.")
    for key in ("binding_benchmark_inputs_sha256", "source_table_rows_sha256"):
        if digest(ROOT / ("binding_benchmark_inputs.json" if key.startswith("binding") else
                          "binding-benchmark-run-2026-10-17/source_table_rows.json")) != mst["inputs"][key]:
            raise ValueError("MST cross-source input differs from run receipt: " + key)
    pinned = {"pdf": mst["sources"]["pdf"], "item_page": mst["sources"]["item_page"],
              "source_pin": mst["sources"]["source_pin"]}
    for name, spec in pinned.items():
        path = ROOT.parent / spec["file"]
        if path.stat().st_size != spec["bytes"] or digest(path) != spec["sha256"]:
            raise ValueError("MST cross-source pin differs from run receipt: " + name)
    for name, spec in mst["sources"]["pubchem"].items():
        path = ROOT.parent / spec["file"]
        if path.stat().st_size != spec["bytes"] or digest(path) != spec["sha256"]:
            raise ValueError("MST cross-source PubChem pin differs from run receipt: " + name)
    prior_sources = load_unique_json((ROOT / "withdrawal-evidence-run-2026-10-17/sources.json").read_bytes())
    if comparison["source_xml_sha256"] != next(row["sha256"] for row in prior_sources if row["file"] == "kt939.xml"):
        raise ValueError("KT-939 XML source hash differs from qualified withdrawal snapshot.")
    for name, receipt_name, script in [
        ("tyr-assay-audit-final-2026-10-17", "receipt.json", "audit_tyr_assays.py"),
        ("tyr-assay-audit-final-2026-10-17", "qualification_receipt.json", "qualify_tyr_records.py"),
        ("ip3r2-data-run-2026-10-17", "receipt.json", "extract_ip3r2_data.py"),
    ]:
        folder = ROOT / name
        receipt = load_unique_json((folder / receipt_name).read_bytes())
        entries = receipt["files"]
        if isinstance(entries, list):
            entries = {row["path"]: row for row in entries}
        for relative, spec in entries.items():
            path = (folder / relative).resolve()
            if not path.is_relative_to(folder.resolve()):
                raise ValueError("Unexpected path outside receipt folder.")
            if not path.is_file() or path.stat().st_size != spec["bytes"] or digest(path) != spec["sha256"]:
                raise ValueError("Artifact mismatch: " + str(path))
            checked += 1
        if digest(ROOT / script) != receipt["source_script_sha256"]:
            raise ValueError("Source differs from run receipt: " + script)
    print(json.dumps({"selected_artifacts_verified": checked, "analysis_scripts_match_receipts": True,
                      "scientific_validity": "not established by file hashes"}))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--paired-washout", type=Path, metavar="RUN_DIR",
                        help="Verify one paired synthetic washout run")
    parser.add_argument("--assumptions", type=Path,
                        help="Assumptions file used for the paired washout run")
    parser.add_argument("--receipt-sha256", metavar="SHA256",
                        help="Require this independently recorded receipt digest")
    parser.add_argument("--compare-nested", action="store_true",
                        help="Summarize matched changes between verified synthetic designs")
    parser.add_argument("--ratio-cutoff", type=float, action="append", default=[], metavar="RATIO",
                        help="Include an extra illustrative cutoff in the nested comparison (repeatable)")
    parser.add_argument("--scenario-summary", action="store_true",
                        help="Add descriptive per-scenario observed-pair counts (requires --compare-nested)")
    args = parser.parse_args(argv)
    if args.ratio_cutoff and not args.compare_nested:
        parser.error("--ratio-cutoff requires --compare-nested")
    if args.scenario_summary and not args.compare_nested:
        parser.error("--scenario-summary requires --compare-nested")
    if any(not isfinite(cutoff) or cutoff < 1 for cutoff in args.ratio_cutoff):
        parser.error("--ratio-cutoff must be finite and at least 1")
    if args.paired_washout is None:
        if args.assumptions is not None:
            parser.error("--assumptions requires --paired-washout")
        if args.receipt_sha256 is not None:
            parser.error("--receipt-sha256 requires --paired-washout")
        if args.compare_nested:
            parser.error("--compare-nested requires --paired-washout")
        check()
        return 0
    assumptions = args.assumptions or ROOT / "washout_design_assumptions.json"
    try:
        verified = verify_paired_washout(
            args.paired_washout, assumptions, expected_receipt_sha256=args.receipt_sha256,
        )
        if args.compare_nested:
            result_bytes = (args.paired_washout / "results.json").read_bytes()
            if hashlib.sha256(result_bytes).hexdigest() != verified["results_sha256"]:
                raise ValueError("Paired washout results changed after verification.")
            results = load_unique_json(result_bytes)
            verified["reporting_invariants"] = verify_reporting_invariants(results)
            verified["nested_design_comparison"] = compare_nested_designs(
                results, additional_cutoffs=args.ratio_cutoff,
            )
            if args.scenario_summary:
                verified["scenario_summary"] = scenario_summary(results)
    except (KeyError, OSError, TypeError, ValueError) as error:
        parser.exit(2, f"error: {error}\n")
    print(json.dumps(verified, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
