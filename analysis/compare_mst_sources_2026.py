"""Fail-closed 2020-vs-2026 MST melanin-binding cross-source reproducibility benchmark."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import platform
import random
import re
import statistics
import sys
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parent
DEFAULT_ASSUMPTIONS = ROOT / "mst-cross-source-2026-assumptions.json"
RECEIPT_SCHEMA = "reversible-iris-color-change/mst-cross-source-receipt/1"

LABELS = ("Terazosin", "Penicillin G", "Papaverine", "Propranolol", "Dexmedetomidine",
          "Amitriptyline", "Carteolol", "Atropine", "Methotrexate")
LABEL_PATTERN = "|".join(re.escape(label) for label in LABELS)
ROW2 = re.compile(rf"({LABEL_PATTERN})\s*(\*{{1,2}})?\s*(?:\((MST\s+([0-9.]+)\s*[–-]\s*([0-9.]+)\s*s|IF)\))?")
RUN = re.compile(r"([0-9]+(?:\.[0-9]+)?)\s*±\s*([0-9]+(?:\.[0-9]+)?)|N/A")


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_json(path: Path, value) -> None:
    path.write_text(json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")


def write_csv(path: Path, rows) -> None:
    if not rows:
        raise ValueError(f"No rows to write to {path.name}")
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def blank(value):
    return "" if value is None else value


def collapsed_region(text: str, start: str, end: str) -> str:
    try:
        begin = text.index(start)
        finish = text.index(end, begin)
    except ValueError as exc:
        raise ValueError(f"Missing PDF table boundary {start!r} ... {end!r}") from exc
    return " ".join(text[begin:finish].split())


def label_id(config, label: str) -> str:
    try:
        return config["label_mapping"][label]
    except KeyError as exc:
        raise ValueError(f"Unmapped source label: {label}") from exc


def parse_table_2(page: str, config) -> list:
    region = collapsed_region(page, "Table 2", "* Penicillin G run 3 was excluded")
    body = region[region.index("Terazosin"):]
    matches = list(ROW2.finditer(body))
    if not matches:
        raise ValueError("No Table 2 rows parsed")
    rows = []
    for index, match in enumerate(matches):
        segment = body[match.end(): matches[index + 1].start() if index + 1 < len(matches) else len(body)].strip()
        stars = match.group(2) or ""
        mode = "IF" if match.group(3) == "IF" else ("MST" if match.group(3) else "")
        window = f"{match.group(4)}-{match.group(5)}" if match.group(4) else ""
        runs, end = [], 0
        for token in RUN.finditer(segment):
            runs.append(None if token.group(0) == "N/A" else (float(token.group(1)), float(token.group(2))))
            end = token.end()
        if segment[end:].strip():
            raise ValueError(f"Unparsed Table 2 tail for {match.group(1)!r}: {segment[end:]!r}")
        if len(runs) != 3:
            raise ValueError(f"Expected three runs for {match.group(1)!r}; got {runs}")
        rows.append({"compound_label": match.group(1), "compound": label_id(config, match.group(1)),
                     "mode": mode, "time_window_s": window, "runs": runs, "stars": stars})
    return rows


def parse_table_3(page: str, config) -> list:
    region = collapsed_region(page, "Table 3", "*Methotrexate binding could not be quantified")
    body = region[region.index("Terazosin"):]
    starts = list(re.finditer(rf"({LABEL_PATTERN})\s*(\*{{1,2}})?\s+(?=N/A|[0-9])", body))
    if not starts:
        raise ValueError("No Table 3 rows parsed")
    rows = []
    for index, start in enumerate(starts):
        segment = body[start.end(): starts[index + 1].start() if index + 1 < len(starts) else len(body)].strip()
        match = re.fullmatch(r"(N/A|[0-9]+(?:\.[0-9]+)?)\s+(N/A|[0-9]+(?:\.[0-9]+)?)\s+(.+?)\s*", segment)
        if match is None:
            raise ValueError(f"Unparsed Table 3 row for {start.group(1)!r}: {segment!r}")
        raw_class = match.group(3).strip()
        references = [int(v) for v in re.search(r"binder([0-9,]+)$", raw_class).group(1).split(",")] \
            if re.search(r"binder([0-9,]+)$", raw_class) else []
        cleaned = re.sub(r"[\d,\s*]+$", "", raw_class).strip()
        cleaned = re.sub(r"\s+binder$", "", cleaned).strip()
        rows.append({"compound_label": start.group(1), "compound": label_id(config, start.group(1)),
                     "kd_uM": None if match.group(1) == "N/A" else float(match.group(1)),
                     "p": None if match.group(2) == "N/A" else float(match.group(2)),
                     "classification_raw": raw_class, "classification": cleaned,
                     "references": references, "na": match.group(1) == "N/A"})
    return rows


def validate_config(config) -> None:
    expected = config["expected"]
    for count_key, ids_key in (("shared_count", "shared_ids"), ("only_2026_count", "only_2026_ids")):
        count = expected[count_key]
        if type(count) is not int:
            raise ValueError(f"expected.{count_key} must be a non-bool integer; got {count!r}")
        if count != len(expected[ids_key]):
            raise ValueError(f"expected.{count_key}={count} but expected.{ids_key} lists {len(expected[ids_key])} IDs")
    threshold = config["statistics"]["verdict_ratio_threshold"]
    if isinstance(threshold, bool) or not isinstance(threshold, (int, float)) or not math.isfinite(threshold) or threshold <= 0:
        raise ValueError(f"statistics.verdict_ratio_threshold must be a positive finite number; got {threshold!r}")


def validate_extraction(t2, t3, config) -> None:
    expected = config["expected"]
    if len(t2) != expected["table_2_row_count"]:
        raise ValueError(f"Expected {expected['table_2_row_count']} Table 2 rows; got {len(t2)}")
    if len(t3) != expected["table_3_row_count"]:
        raise ValueError(f"Expected {expected['table_3_row_count']} Table 3 rows; got {len(t3)}")
    probes = sorted({row["compound"] for row in t2})
    if probes != sorted(expected["probe_ids"]):
        raise ValueError(f"Unexpected probe set: {probes}")
    if len(probes) != expected["probe_count"]:
        raise ValueError(f"Expected {expected['probe_count']} probes; got {len(probes)}")
    if sorted({row["compound"] for row in t3}) != sorted(expected["probe_ids"]):
        raise ValueError("Table 3 probe set differs")
    for index, (row, want) in enumerate(zip(t2, expected["table_2"], strict=True)):
        got = (row["compound"], row["mode"], row["time_window_s"], row["runs"])
        target = (want["compound"], want["mode"], want["time_window_s"],
                  [tuple(value) if value is not None else None for value in want["runs"]])
        if got != target:
            raise ValueError(f"Table 2 row {index} differs: {got!r} != {target!r}")
        if (row["stars"] == "*") != want["run_3_excluded"] and want["run_3_excluded"]:
            raise ValueError(f"Missing run-3 exclusion marker for {row['compound']}")
        if want["na"] != (row["mode"] == "" and row["runs"] == [None, None, None]):
            raise ValueError(f"N/A encoding differs for {row['compound']}")
    for index, (row, want) in enumerate(zip(t3, expected["table_3"], strict=True)):
        got = (row["compound"], row["kd_uM"], row["p"], row["classification_raw"], row["references"], row["na"])
        target = (want["compound"], want["kd_uM"], want["p"], want["classification"], want["references"], want["na"])
        if got != target:
            raise ValueError(f"Table 3 row {index} differs: {got!r} != {target!r}")
    modes = [row["mode"] for row in t2 if row["compound"] == "papaverine"]
    if modes != expected["papaverine_modes"]:
        raise ValueError(f"Papaverine modes differ: {modes}")
    for probe in expected["na_ids"]:
        if [row for row in t3 if row["compound"] == probe and row["na"]] == []:
            raise ValueError(f"Expected N/A Table 3 row for {probe}")
    for probe in expected["run_3_excluded_ids"]:
        if not any(row["compound"] == probe and row["runs"][2] is None for row in t2):
            raise ValueError(f"Expected excluded run 3 for {probe}")


def map_class(text: str) -> tuple[str, str]:
    lowered = text.lower()
    if lowered.startswith("high / intermediate"):
        return "high", "mixed class mapped to the higher first-listed class"
    if "non-binder" in lowered or lowered.startswith("low"):
        return "low", "low/non-binder collapsed to low"
    if "extreme" in lowered:
        return "high", "extreme mapped to high"
    if "high" in lowered:
        return "high", "source-stated high"
    if "intermediate" in lowered:
        return "intermediate", "source-stated intermediate"
    raise ValueError(f"Unmapped class text: {text!r}")


def interval(kd, conf):
    return (max(0.0, kd - conf), kd + conf)


def overlaps(a, b) -> bool:
    return a[0] <= b[1] and b[0] <= a[1]


def geometric_mean(values):
    return math.exp(sum(math.log(value) for value in values) / len(values))


def percentile(ordered, fraction):
    if not ordered:
        raise ValueError("Empty bootstrap sample")
    return ordered[min(len(ordered) - 1, max(0, int(fraction * len(ordered))))]


def bootstrap(values, statistic, seed, resamples, alpha=0.05):
    rng = random.Random(seed)
    draws = []
    for _ in range(resamples):
        sample = [values[rng.randrange(len(values))] for _ in values]
        try:
            value = statistic(sample)
        except (ValueError, ZeroDivisionError, statistics.StatisticsError):
            continue
        if value is not None and math.isfinite(value):
            draws.append(value)
    if not draws:
        raise ValueError("All bootstrap resamples were degenerate")
    draws.sort()
    return {"lower": percentile(draws, alpha / 2), "upper": percentile(draws, 1 - alpha / 2),
            "valid_resamples": len(draws), "resamples": resamples}


def average_ranks(values):
    order = sorted(range(len(values)), key=lambda i: values[i])
    ranks = [0.0] * len(values)
    index = 0
    while index < len(order):
        stop = index
        while stop + 1 < len(order) and values[order[stop + 1]] == values[order[index]]:
            stop += 1
        rank = (index + stop) / 2 + 1
        for position in range(index, stop + 1):
            ranks[order[position]] = rank
        index = stop + 1
    return ranks


def pearson(x, y):
    mx, my = statistics.fmean(x), statistics.fmean(y)
    covariance = sum((a - mx) * (b - my) for a, b in zip(x, y, strict=True))
    sx = math.sqrt(sum((a - mx) ** 2 for a in x))
    sy = math.sqrt(sum((b - my) ** 2 for b in y))
    if sx == 0 or sy == 0:
        raise ValueError("Constant rank vector")
    return covariance / (sx * sy)


def spearman(x, y):
    return pearson(average_ranks(x), average_ranks(y))


def kendall_tau_b(x, y):
    concordant = discordant = 0
    ties_x = ties_y = 0
    for i in range(len(x)):
        for j in range(i + 1, len(x)):
            dx = x[i] - x[j]
            dy = y[i] - y[j]
            if dx == 0 and dy == 0:
                ties_x += 1
                ties_y += 1
            elif dx == 0:
                ties_x += 1
            elif dy == 0:
                ties_y += 1
            elif dx * dy > 0:
                concordant += 1
            else:
                discordant += 1
    n0 = len(x) * (len(x) - 1) / 2
    denominator = math.sqrt((n0 - ties_x) * (n0 - ties_y))
    if denominator == 0:
        raise ValueError("Constant vector in Kendall tau")
    return (concordant - discordant) / denominator


def bland_altman(log2_ratios, threshold):
    if len(log2_ratios) < 2:
        raise ValueError("Bland-Altman requires at least two pairs")
    bias = statistics.fmean(log2_ratios)
    sd = statistics.stdev(log2_ratios)
    low, high = bias - threshold * sd, bias + threshold * sd
    return {"n": len(log2_ratios), "bias_log2": bias, "sd_log2": sd,
            "lower_log2": low, "upper_log2": high,
            "bias_ratio": 2 ** bias, "lower_ratio": 2 ** low, "upper_ratio": 2 ** high,
            "limits_multiplier": threshold}


def verdict(ratio, threshold):
    if ratio > threshold:
        return "2026_higher_kd_weaker"
    if ratio < 1 / threshold:
        return "2026_lower_kd_stronger"
    return "concordant_within_1.5x"


def source_footnote(rows, compound, table, mode=None):
    matches = [row for row in rows if row["compound"] == compound and (mode is None or row["mode"] == mode)]
    if not matches:
        where = f"{compound!r}" if mode is None else f"{compound!r} ({mode})"
        raise ValueError(f"No {table} row for {where}; cannot look up its footnote")
    return matches[0]["footnote"]


def papaverine_sensitivity(pairs):
    secondary = [pair for pair in pairs if pair["role"] != "primary"]
    if not secondary:
        raise ValueError("No non-primary (mode-sensitivity) papaverine pair; expected the IF duplicate")
    return secondary[0]["ratio_2026_over_2020"]


def build_pairs(t2, t3, reference, expected, threshold):
    refs = {row["id"]: row for row in reference}
    combined = {row["compound"]: row for row in t3}
    pairs = []
    for compound in expected["shared_ids"]:
        rows = [row for row in t2 if row["compound"] == compound]
        mst_rows = [row for row in rows if row["mode"] == "MST"]
        if not mst_rows:
            raise ValueError(f"No MST Table 2 row for shared compound {compound!r}")
        primary = mst_rows[0]
        variants = [("primary", primary)] + [("mode_sensitivity", row) for row in rows if row is not primary]
        for role, row in variants:
            current = refs[compound]
            ratio = combined[compound]["kd_uM"] / current["mst_kd_uM"]
            run_intervals = [interval(*value) for value in row["runs"] if value is not None]
            overlaps_each = [overlaps(interval(current["mst_kd_uM"], current["mst_68pct_confidence_value_uM"]), candidate)
                             for candidate in run_intervals]
            pairs.append({
                "compound_id": compound,
                "compound_2020": current["name"],
                "compound_2026_label": row["compound_label"],
                "role": role,
                "kd_2020_uM": current["mst_kd_uM"],
                "confidence_68pct_2020_uM": current["mst_68pct_confidence_value_uM"],
                "mode_2020": current["mst_mode"],
                "mode_2026": row["mode"],
                "time_window_2026_s": row["time_window_s"],
                "mode_changed": current["mst_mode"] != row["mode"].lower().replace("mst", "thermophoresis").replace("if", "initial_fluorescence"),
                "kd_2026_combined_uM": combined[compound]["kd_uM"],
                "p_extra_sum_of_squares": combined[compound]["p"],
                "ratio_2026_over_2020": ratio,
                "log2_ratio": math.log2(ratio),
                "run_intervals_2026_uM": run_intervals,
                "overlapping_runs": sum(overlaps_each),
                "runs_with_intervals": len(run_intervals),
                "ci_overlap_any_run": any(overlaps_each),
                "ci_overlap_all_runs": all(overlaps_each),
                "verdict": verdict(ratio, threshold),
                "class_2020_raw": None,
                "class_2026_raw": combined[compound]["classification_raw"],
            })
    return pairs


def neighbours(config):
    from rdkit import Chem, DataStructs, rdBase
    from rdkit.Chem.MolStandardize import rdMolStandardize
    from rdkit.Chem import rdFingerprintGenerator

    spec = config["neighbour_sensitivity"]
    with (REPO / spec["reference_identities_file"]).open(newline="", encoding="utf-8") as handle:
        references = [row for row in csv.DictReader(handle) if row["role"] == spec["reference_role"]]
    if len(references) != spec["reference_count"]:
        raise ValueError(f"Expected {spec['reference_count']} references; got {len(references)}")
    structures = {}
    meta = {}
    for row in references:
        molecule = Chem.MolFromSmiles(row["parent_smiles"])
        if molecule is None:
            raise ValueError("Invalid reference parent SMILES: " + row["id"])
        structures[row["id"]] = molecule
        meta[row["id"]] = {"role": "reference_2020", "cid": row["cid"]}
    for compound, item in spec["new_pubchem"].items():
        path = REPO / item["cache_file"]
        if digest(path) != item["sha256"]:
            raise ValueError("PubChem cache differs for " + compound)
        properties = json.loads(path.read_text(encoding="utf-8"))["PropertyTable"]["Properties"]
        if len(properties) != 1 or properties[0]["CID"] != item["cid"]:
            raise ValueError("Unexpected PubChem identity for " + compound)
        original = Chem.MolFromSmiles(properties[0]["SMILES"])
        if original is None:
            raise ValueError("Invalid PubChem SMILES for " + compound)
        parent = rdMolStandardize.Uncharger().uncharge(rdMolStandardize.FragmentParent(original))
        structures[compound] = parent
        meta[compound] = {"role": "only_2026", "cid": item["cid"]}
    if len(structures) != spec["compound_count"]:
        raise ValueError("Neighbour set is not 14 structures")
    generator = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048, includeChirality=False)
    fingerprints = {key: generator.GetFingerprint(molecule) for key, molecule in structures.items()}
    similarity = {(a, b): DataStructs.TanimotoSimilarity(fingerprints[a], fingerprints[b])
                  for a in structures for b in structures if a != b}
    reference_ids = [row["id"] for row in references]
    rows = []
    changed = 0
    for compound in structures:
        if meta[compound]["role"] == "reference_2020":
            baseline_order = sorted((r for r in reference_ids if r != compound),
                                    key=lambda other: (-similarity[(compound, other)], other))
            baseline = baseline_order[0]
            baseline_similarity = similarity[(compound, baseline)]
        else:
            baseline = baseline_similarity = ""
        order = sorted((other for other in structures if other != compound),
                       key=lambda other: (-similarity[(compound, other)], other))
        full_nearest = order[0]
        neighbor_changed = bool(baseline != "" and full_nearest != baseline)
        changed += neighbor_changed
        for rank, neighbor in enumerate(order[:spec["near_neighbour_count"]], start=1):
            rows.append({
                "compound_id": compound,
                "role": meta[compound]["role"],
                "pubchem_cid": meta[compound]["cid"],
                "rank": rank,
                "neighbor_id": neighbor,
                "similarity": similarity[(compound, neighbor)],
                "baseline_nearest_within_11": baseline,
                "baseline_similarity": baseline_similarity,
                "nearest_changed_by_2026_addition": (neighbor_changed if rank == 1 else "")
                if meta[compound]["role"] == "reference_2020" else "",
                "similarity_delta_vs_baseline": similarity[(compound, neighbor)] - baseline_similarity
                if baseline_similarity != "" else "",
            })
    return rows, {"reference_count": len(reference_ids), "new_count": spec["compound_count"] - len(reference_ids),
                  "morgan_radius": 2, "bits": 2048, "chirality": False,
                  "reference_nearest_changed_by_addition": changed, "rdkit_version": rdBase.rdkitVersion}


def variability(t2, run_3_excluded_ids):
    rows = []
    for row in t2:
        values = [value[0] for value in row["runs"] if value is not None]
        if not values:
            stats = {"geometric_mean_kd_uM": None, "geometric_sd_factor": None, "min_kd_uM": None,
                     "max_kd_uM": None, "max_over_min": None, "log_sd": None}
        else:
            logs = [math.log(value) for value in values]
            log_sd = statistics.stdev(logs) if len(logs) > 1 else 0.0
            stats = {"geometric_mean_kd_uM": geometric_mean(values),
                     "geometric_sd_factor": math.exp(log_sd), "min_kd_uM": min(values),
                     "max_kd_uM": max(values), "max_over_min": max(values) / min(values), "log_sd": log_sd}
        rows.append({"compound_id": row["compound"], "analysis_mode": row["mode"],
                     "time_window_s": row["time_window_s"], "runs_used": len(values),
                     "run_3_excluded": row["compound"] in run_3_excluded_ids,
                     **stats,
                     "run_kd_uM": ";".join(f"{value[0]:g}" for value in row["runs"] if value is not None),
                     "run_68pct_confidence_uM": ";".join(f"{value[1]:g}" for value in row["runs"] if value is not None)})
    return rows


def run(args):
    if args.out.exists():
        print(f"Output path already exists: {args.out}", file=sys.stderr)
        return 2
    config = json.loads(args.assumptions.read_text(encoding="utf-8"))
    validate_config(config)
    source = config["source_2026"]
    pdf = REPO / source["pdf_cache_file"]
    item_page = REPO / source["item_page_cache_file"]
    if digest(pdf) != source["pdf_sha256"] or pdf.stat().st_size != source["pdf_bytes"]:
        raise ValueError("Pinned PDF differs")
    if digest(item_page) != source["item_page_sha256"]:
        raise ValueError("Pinned eRepo item page differs")
    source_pin = REPO / source["source_pin_file"]
    if digest(source_pin) != source["source_pin_sha256"]:
        raise ValueError("Pinned cache source_pin.json differs")
    if source["licence"] != "CC BY 4.0" or "CC BY 4.0" not in item_page.read_text(encoding="utf-8"):
        raise ValueError("Licence pin/evidence differs")
    inputs_path = REPO / config["source_2020"]["inputs_file"]
    classes_path = REPO / config["source_2020"]["table_4_classes_file"]
    input_config = json.loads(inputs_path.read_text(encoding="utf-8"))
    reference = input_config[config["source_2020"]["input_key"]]
    if len(reference) != 11:
        raise ValueError("Expected 11 2020 references")
    if sorted(row["id"] for row in reference) != sorted(config["expected"]["shared_ids"] + [x for x in
            ["chloroquine", "levofloxacin", "nadolol", "timolol", "quinidine", "methotrexate"]]):
        raise ValueError("2020 reference identity set differs")

    try:
        from pypdf import PdfReader
    except ImportError as exc:
        raise RuntimeError("pypdf is required to extract the pinned PDF") from exc
    reader = PdfReader(str(pdf))
    if len(reader.pages) != 9:
        raise ValueError(f"Expected 9 PDF pages; got {len(reader.pages)}")
    page2 = reader.pages[5].extract_text() or ""
    page3 = reader.pages[6].extract_text() or ""
    t2 = parse_table_2(page2, config)
    t3 = parse_table_3(page3, config)
    validate_extraction(t2, t3, config)
    offset2026 = {row["compound"] for row in t3} - set(config["expected"]["shared_ids"]) - set(config["expected"]["na_ids"])
    if sorted(offset2026) != sorted(config["expected"]["only_2026_ids"]):
        raise ValueError(f"2026-only set differs: {sorted(offset2026)}")
    if set(config["expected"]["shared_ids"]) - {row["compound"] for row in t3}:
        raise ValueError("Shared compound missing from 2026 Table 3")

    class_rows = json.loads(classes_path.read_text(encoding="utf-8"))["Table 4"]
    class_2020 = {}
    for row in class_rows:
        cid = re.sub(r"[^a-z0-9]+", "_", row[0].lower()).strip("_")
        class_2020[cid] = row[1]

    run_3_excluded = {row["compound"] for row in t2 if row["mode"] == "MST" and row["runs"][2] is None}
    if run_3_excluded != set(config["expected"]["run_3_excluded_ids"]):
        raise ValueError(f"Derived run-3 exclusions {sorted(run_3_excluded)} differ from assumptions")
    stats_config = config["statistics"]
    pairs = build_pairs(t2, t3, reference, config["expected"], stats_config["verdict_ratio_threshold"])
    for pair in pairs:
        if pair["role"] != "primary":
            continue
        raw_2020 = class_2020.get(pair["compound_id"])
        if raw_2020 is None:
            raise ValueError("Missing 2020 class for " + pair["compound_id"])
        mapped_2020, _ = map_class(raw_2020)
        mapped_2026, _ = map_class(pair["class_2026_raw"])
        pair["class_2020_raw"] = raw_2020
        pair["class_2020_mapped"] = mapped_2020
        pair["class_2026_mapped"] = mapped_2026
        pair["class_agrees"] = mapped_2020 == mapped_2026

    primary = [pair for pair in pairs if pair["role"] == "primary"]
    if len(primary) != 5:
        raise ValueError(f"Expected five primary pairs; got {len(primary)}")
    ratios = [pair["ratio_2026_over_2020"] for pair in primary]
    logs2 = [pair["log2_ratio"] for pair in primary]
    seed, resamples = config["statistics"]["seed"], config["statistics"]["bootstrap_resamples"]
    gm = geometric_mean(ratios)
    gm_ci = bootstrap(ratios, geometric_mean, seed, resamples, 1 - stats_config["ci_level"])
    ba = bland_altman(logs2, 1.96)
    kd_2020 = [pair["kd_2020_uM"] for pair in primary]
    kd_2026 = [pair["kd_2026_combined_uM"] for pair in primary]
    rho = spearman(kd_2020, kd_2026)
    tau = kendall_tau_b(kd_2020, kd_2026)
    rho_ci = bootstrap(list(zip(kd_2020, kd_2026)), lambda sample: spearman([p[0] for p in sample], [p[1] for p in sample]),
                       seed + 1, resamples, 1 - stats_config["ci_level"])
    tau_ci = bootstrap(list(zip(kd_2020, kd_2026)), lambda sample: kendall_tau_b([p[0] for p in sample], [p[1] for p in sample]),
                       seed + 2, resamples, 1 - stats_config["ci_level"])
    overlap_count = sum(pair["ci_overlap_any_run"] for pair in primary)
    confusion = {a: {b: 0 for b in ("low", "intermediate", "high")} for a in ("low", "intermediate", "high")}
    for pair in primary:
        confusion[pair["class_2020_mapped"]][pair["class_2026_mapped"]] += 1
    class_agree = sum(pair["class_agrees"] for pair in primary)
    direction_counts = {}
    for pair in primary:
        direction_counts[pair["verdict"]] = direction_counts.get(pair["verdict"], 0) + 1

    args.out.mkdir(parents=True)
    table_text = (f"LOCATOR: {source['table_2_locator']}\n\n{collapsed_region(page2, 'Table 2', 'P. Vanhanen')}\n\n"
                  f"LOCATOR: {source['table_3_locator']}\n\n{collapsed_region(page3, 'Table 3', 'P. Vanhanen')}\n")
    (args.out / "source_pdf_table_text.txt").write_text(table_text, encoding="utf-8")

    write_csv(args.out / "source_table_2.csv", [{
        "compound_id": row["compound"], "compound_label": row["compound_label"],
        "analysis_mode": row["mode"], "time_window_s": row["time_window_s"],
        "run_1_kd_uM": blank(row["runs"][0][0] if row["runs"][0] else None),
        "run_1_68pct_confidence_uM": blank(row["runs"][0][1] if row["runs"][0] else None),
        "run_2_kd_uM": blank(row["runs"][1][0] if row["runs"][1] else None),
        "run_2_68pct_confidence_uM": blank(row["runs"][1][1] if row["runs"][1] else None),
        "run_3_kd_uM": blank(row["runs"][2][0] if row["runs"][2] else None),
        "run_3_68pct_confidence_uM": blank(row["runs"][2][1] if row["runs"][2] else None),
        "run_3_excluded": row["compound"] in run_3_excluded,
        "numeric": any(value is not None for value in row["runs"]),
        "footnote": source_footnote(config["expected"]["table_2"], row["compound"], "Table 2", row["mode"]),
    } for row in t2])

    write_csv(args.out / "source_table_3.csv", [{
        "compound_id": row["compound"], "compound_label": row["compound_label"],
        "combined_kd_uM": blank(row["kd_uM"]), "extra_sum_of_squares_p": blank(row["p"]),
        "previous_classification_raw": row["classification_raw"],
        "mapped_class": map_class(row["classification"])[0],
        "source_references": ",".join(str(x) for x in row["references"]),
        "numeric": not row["na"],
        "footnote": source_footnote(config["expected"]["table_3"], row["compound"], "Table 3"),
    } for row in t3])

    write_csv(args.out / "shared_pairs.csv", [{
        "compound_id": pair["compound_id"], "role": pair["role"],
        "compound_2020": pair["compound_2020"], "kd_2020_uM": pair["kd_2020_uM"],
        "confidence_68pct_2020_uM": pair["confidence_68pct_2020_uM"], "mode_2020": pair["mode_2020"],
        "kd_2026_combined_uM": pair["kd_2026_combined_uM"], "mode_2026": pair["mode_2026"],
        "time_window_2026_s": pair["time_window_2026_s"], "mode_changed": pair["mode_changed"],
        "ratio_2026_over_2020": pair["ratio_2026_over_2020"], "log2_ratio": pair["log2_ratio"],
        "run_intervals_2026_uM": ";".join(f"{low:g}-{high:g}" for low, high in pair["run_intervals_2026_uM"]),
        "overlapping_runs": pair["overlapping_runs"], "runs_with_intervals": pair["runs_with_intervals"],
        "ci_overlap_any_run": pair["ci_overlap_any_run"], "ci_overlap_all_runs": pair["ci_overlap_all_runs"],
        "verdict": pair["verdict"], "class_2020_raw": pair["class_2020_raw"],
        "class_2026_raw": pair["class_2026_raw"],
    } for pair in pairs])

    write_csv(args.out / "classification_agreement.csv", [{
        "compound_id": pair["compound_id"], "kd_ratio_2026_over_2020": pair["ratio_2026_over_2020"],
        "class_2020_raw": pair["class_2020_raw"], "class_2020_mapped": pair["class_2020_mapped"],
        "class_2026_raw": pair["class_2026_raw"], "class_2026_mapped": pair["class_2026_mapped"],
        "agree": pair["class_agrees"],
        "note": "coarse source classes; extreme and mixed High/intermediate mapped to high for agreement only",
    } for pair in primary])

    write_csv(args.out / "run_variability.csv", variability(t2, run_3_excluded))

    neighbor_rows, neighbor_meta = neighbours(config)
    write_csv(args.out / "nearest_neighbors_14.csv", neighbor_rows)

    per_compound = [{
        "compound_id": pair["compound_id"], "ratio_2026_over_2020": pair["ratio_2026_over_2020"],
        "direction": pair["verdict"], "ci_overlap_any_run": pair["ci_overlap_any_run"],
        "ci_overlap_all_runs": pair["ci_overlap_all_runs"],
        "text": f"2026 Kd {pair['ratio_2026_over_2020']:.3f}x the 2020 value; "
                f"{pair['overlapping_runs']}/{pair['runs_with_intervals']} 2026 run intervals overlap the 2020 68% interval",
    } for pair in primary]
    summary = {
        "status": "Cross-source transcription benchmark with ratios, rank association and neighbour sensitivity; no affinity predictor",
        "doi_2020": config["source_2020"]["doi"], "doi_2026": source["doi"], "pmid_2026": source["pmid"],
        "licence_2026": source["licence"], "source_pinning": {"pdf_sha256": source["pdf_sha256"],
            "pdf_bytes": source["pdf_bytes"], "retrieved_utc": source["retrieved_utc"],
            "table_2_locator": source["table_2_locator"], "table_3_locator": source["table_3_locator"]},
        "counts": {"probes": len(config["expected"]["probe_ids"]), "table_2_rows": len(t2), "table_3_rows": len(t3),
                   "shared_pairs": len(primary), "only_2026": len(offset2026), "na": len(config["expected"]["na_ids"]),
                   "run_3_excluded": len(run_3_excluded), "neighbour_structures": len(neighbor_rows) // 3},
        "shared_ids": config["expected"]["shared_ids"], "only_2026_ids": config["expected"]["only_2026_ids"],
        "na_ids": config["expected"]["na_ids"],
        "papaverine_modes_preserved": [row["mode"] for row in t2 if row["compound"] == "papaverine"],
        "combined_value_note": "Table 3 values are combined three-run curve fits, not per-run medians; no combined CI is published",
        "statistics": {"n_compounds": len(primary), "geometric_mean_ratio": gm,
            "geometric_mean_ratio_bootstrap_ci": gm_ci, "bland_altman_log2": ba,
            "spearman_rho": rho, "spearman_rho_bootstrap_ci": rho_ci,
            "kendall_tau_b": tau, "kendall_tau_b_bootstrap_ci": tau_ci,
            "ci_overlap_count_any_run": overlap_count, "ci_overlap_count_all_runs": sum(p["ci_overlap_all_runs"] for p in primary),
            "seed": seed, "bootstrap_resamples": resamples, "bootstrap_method": stats_config["bootstrap_method"]},
        "per_compound": per_compound,
        "direction_counts": direction_counts,
        "papaverine_mode_sensitivity_ratio": papaverine_sensitivity(pairs),
        "classification": {"agreement_count": class_agree, "n": len(primary), "confusion_matrix_2020_rows_2026_cols": confusion,
                           "mapping": "extreme->high; High / intermediate->high; low/non-binder->low"},
        "variability": {"penicillin_g_run_3_excluded": bool(run_3_excluded), "methotrexate_na": True,
                        "largest_geometric_run_sd_factor": max(row["geometric_sd_factor"] for row in variability(t2, run_3_excluded)
                                                               if row["geometric_sd_factor"] is not None)},
        "neighbours": neighbor_meta,
        "limits": config["limits"],
        "gate_status": "No gate is passed by this run",
    }
    write_json(args.out / "summary.json", summary)

    lines = [
        "# 2020 vs 2026 MST melanin-binding re-measurement", "",
        "AI-run cross-source transcription and descriptive benchmark. No new experiment; no iris tissue; not a gate pass.", "",
        "## Source and licence", "",
        f"Vanhanen et al., *Int J Pharm* 698 (2026) 126964, DOI [{source['doi']}](https://doi.org/{source['doi']}), PMID {source['pmid']}.",
        f"Pinned PDF `{source['pdf_cache_file']}` SHA-256 `{source['pdf_sha256']}`, {source['pdf_bytes']} bytes, retrieved {source['retrieved_utc']}.",
        f"Licence: {source['licence']} (eRepo dc.rights and PDF footer; repository parallel-publication note adds no restriction).",
        f"Locators: {source['table_2_locator']}; {source['table_3_locator']}.", "",
        "## Extraction", "",
        f"Table 2 parsed {len(t2)} rows and Table 3 parsed {len(t3)} rows directly from the PDF pages; exact probe/shared/2026-only counts are enforced. "
        "Penicillin G run 3 is N/A and excluded; methotrexate is N/A; both papaverine modes are preserved. Extracted table text is in `source_pdf_table_text.txt`.", "",
        "## Shared pairs (n=5 compounds)", "",
        "| Compound | 2020 Kd (68% conf) | 2026 combined Kd | Ratio 2026/2020 | Direction | Run intervals overlapping |",
        "| --- | ---: | ---: | ---: | --- | ---: |",
    ]
    for pair in primary:
        lines.append(f"| {pair['compound_id']} | {pair['kd_2020_uM']:g} ± {pair['confidence_68pct_2020_uM']:g} | "
                     f"{pair['kd_2026_combined_uM']:g} | {pair['ratio_2026_over_2020']:.3f} | {pair['verdict']} | "
                     f"{pair['overlapping_runs']}/{pair['runs_with_intervals']} |")
    lines += ["", f"Geometric mean ratio {gm:.3f} (bootstrap 95% CI {gm_ci['lower']:.3f}–{gm_ci['upper']:.3f}, "
              f"{gm_ci['valid_resamples']}/{resamples} valid resamples).",
              f"Bland–Altman log2 bias {ba['bias_log2']:.3f} (ratio {ba['bias_ratio']:.3f}); 95% limits "
              f"{ba['lower_log2']:.3f} to {ba['upper_log2']:.3f} log2 (ratios {ba['lower_ratio']:.3f}–{ba['upper_ratio']:.3f}).",
              f"Spearman rho {rho:.3f} (bootstrap CI {rho_ci['lower']:.3f}–{rho_ci['upper']:.3f}); "
              f"Kendall tau-b {tau:.3f} (CI {tau_ci['lower']:.3f}–{tau_ci['upper']:.3f}).",
              f"Any-run 68% CI overlap: {overlap_count}/5; all-run overlap: {sum(p['ci_overlap_all_runs'] for p in primary)}/5.",
              f"Papaverine IF mode-sensitivity ratio (same 2026 combined value): {summary['papaverine_mode_sensitivity_ratio']:.3f}.", "",
              "## Classification", "",
              f"Source-stated classes agree {class_agree}/5 after the transparent extreme→high and mixed→higher-class mappings; "
              "coarse agreement hides large numeric shifts.", "",
              "| Compound | 2020 class | 2026 previous class | Agree |", "| --- | --- | --- | --- |"]
    for pair in primary:
        lines.append(f"| {pair['compound_id']} | {pair['class_2020_raw']} | {pair['class_2026_raw']} | {pair['class_agrees']} |")
    lines += ["", "Confusion matrix (2020 rows, 2026 columns): low "
              f"{[confusion['low'][key] for key in ('low', 'intermediate', 'high')]}, intermediate "
              f"{[confusion['intermediate'][key] for key in ('low', 'intermediate', 'high')]}, high "
              f"{[confusion['high'][key] for key in ('low', 'intermediate', 'high')]}.", "",
              "## Variability and neighbours", "",
              "Run-level geometric SD factors are in `run_variability.csv`; the largest is "
              f"{summary['variability']['largest_geometric_run_sd_factor']:.3f}×. "
              f"Nearest-neighbour sensitivity adds three 2026-only structures to the 11 measured 2020 references under the existing "
              f"parent/Morgan representation; {neighbor_meta['reference_nearest_changed_by_addition']} of 11 reference nearest neighbours change.", "",
              "## Limits", ""]
    lines += [f"- {item}" for item in config["limits"]]
    lines += ["", "No significance test beyond the bootstrap intervals is claimed; the five compounds are not independent method lineages.", ""]
    (args.out / "REPORT.md").write_text("\n".join(lines), encoding="utf-8")

    outputs = {path.name: {"bytes": path.stat().st_size, "sha256": digest(path)}
               for path in sorted(args.out.iterdir()) if path.is_file()}
    receipt = {
        "schema": RECEIPT_SCHEMA,
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "script": "analysis/compare_mst_sources_2026.py",
        "script_sha256": digest(Path(__file__)),
        "assumptions_file": "analysis/mst-cross-source-2026-assumptions.json",
        "assumptions_sha256": digest(args.assumptions),
        "inputs": {
            "binding_benchmark_inputs_sha256": digest(inputs_path),
            "source_table_rows_sha256": digest(classes_path),
        },
        "sources": {
            "pdf": {"url": source["pdf_url"], "file": source["pdf_cache_file"], "bytes": pdf.stat().st_size,
                    "sha256": digest(pdf), "retrieved_utc": source["retrieved_utc"], "licence": source["licence"],
                    "table_2_locator": source["table_2_locator"], "table_3_locator": source["table_3_locator"]},
            "item_page": {"url": source["item_page_url"], "file": source["item_page_cache_file"],
                          "bytes": item_page.stat().st_size, "sha256": digest(item_page)},
            "source_pin": {"file": source["source_pin_file"], "bytes": source_pin.stat().st_size,
                           "sha256": digest(source_pin)},
            "pubchem": {name: {"url": f"https://pubchem.ncbi.nlm.nih.gov/compound/{item['cid']}",
                               "file": item["cache_file"], "bytes": (REPO / item["cache_file"]).stat().st_size,
                               "sha256": digest(REPO / item["cache_file"])} for name, item in
                        config["neighbour_sensitivity"]["new_pubchem"].items()},
        },
        "counts": summary["counts"], "seed": seed, "bootstrap_resamples": resamples,
        "python_version": platform.python_version(), "rdkit_version": neighbor_meta["rdkit_version"],
        "pypdf_version": __import__("pypdf").__version__,
        "outputs": outputs, "receipt_self": "receipt.json is not self-hashed",
    }
    write_json(args.out / "receipt.json", receipt)
    print(json.dumps({"out": str(args.out), "geometric_mean_ratio": gm,
                      "bootstrap_ci": [gm_ci["lower"], gm_ci["upper"]], "overlap_count": overlap_count,
                      "spearman": rho, "kendall": tau, "outputs": len(outputs)}, indent=2))
    return 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--assumptions", type=Path, default=DEFAULT_ASSUMPTIONS)
    parser.add_argument("--out", type=Path, required=True, help="new output directory (must not exist)")
    args = parser.parse_args()
    return run(args)


if __name__ == "__main__":
    sys.exit(main())
