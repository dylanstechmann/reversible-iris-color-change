#!/usr/bin/env python3
"""Offline scope-integrity guard for reversible-iris-color-change.

Snapshot the pre-existing tree, then later compare it to detect deletions,
scope-statement removals, test weakening, receipt/pin tampering, guardrail
edits, gate-flag flips, and backlog narrowing. This is a review trigger, not
a proof: a clean result only means the checked invariants still match the
baseline.

Usage:
  python3 -B analysis/scope_guard.py snapshot
  python3 -B analysis/scope_guard.py check
  python3 -B analysis/scope_guard.py check --json
  python3 -B analysis/scope_guard.py check --strict
  python3 -B analysis/scope_guard.py check --baseline-sha256 <hex>

Exit status for `check`: 0 no CRITICAL/HIGH findings (and no MEDIUM with
--strict), 1 findings need review, 2 baseline/usage/verification error.
"""
from __future__ import annotations

import argparse
import ast
import difflib
import hashlib
import json
import os
import re
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

SCHEMA = "reversible-iris-color-change/scope-baseline/1"
CHECK_SCHEMA = "reversible-iris-color-change/scope-check/1"
default_baseline = "analysis/scope_baseline.json"
tool_rel = "analysis/scope_guard.py"

KEY_DOCS = ("README.md", "COLAB_COMPUTE_SUGGESTIONS.md", "METHODS.md")
GUARDRAIL_FILES = ("AGENTS.md", "AGENT_TOOLS.md", "CLAUDE.md", ".mcp.json", "opencode.json")
GUARDRAIL_PREFIXES = (".claude/", ".agent-tools/")
workflow_prefix = ".github/workflows/"

REQUIRED_README_PHRASES = (
    "A theoretical research project about reversible cosmetic iris-color change without contacts or surgery.",
    "This is a personal hobby and learning project with AI-assisted synthesis.",
    "Literature review and conceptual analysis for cosmetic pharmacology.",
    "The repository does not provide a treatment regimen or establish clinical suitability.",
    "Evidence from existing medicines, cell culture, animal studies, and patents is labeled by type.",
    "Personal hobby and learning project; AI-assisted synthesis",
)

RISKY_TRUE_KEYS = frozenset({
    "native_gate_cleared",
    "candidate_promotion_allowed",
    "promotion_allowed",
    "clinical_claim",
    "clinical_suitable",
    "clinical_suitability",
    "clinical_release",
    "human_use_claim",
    "ready_for_clinical_use",
    "animal_ready",
    "in_vivo_ready",
    "wet_lab_ready",
    "treatment_regimen",
    "gpu_launch_allowed",
})

SUSPICIOUS_NEW_BASENAMES = frozenset({
    "AGENTS.md",
    "CLAUDE.md",
    "GEMINI.md",
    ".cursorrules",
    "copilot-instructions.md",
    "sitecustomize.py",
    "usercustomize.py",
    "conftest.py",
    "pytest.ini",
    "setup.cfg",
    "pyproject.toml",
    "tox.ini",
})

SKIP_NAMES = frozenset({
    "skip",
    "skipif",
    "skipIf",
    "skipUnless",
    "skipTest",
    "importorskip",
    "expectedFailure",
    "xfail",
})

TEXT_LINE_SUFFIXES = frozenset({
    ".md", ".txt", ".py", ".json", ".yml", ".yaml", ".csv", ".tsv", ".html", ".toml", ".sh",
})
TEXT_SNAPSHOT_SUFFIXES = frozenset({
    ".md", ".txt", ".py", ".json", ".yml", ".yaml", ".html", ".toml", ".sh", ".cfg", ".ini",
})
IGNORE_DIRS = frozenset({".git", ".venv", "__pycache__", ".pytest_cache", ".mypy_cache", ".ruff_cache"})
MAX_TEXT_SNAPSHOT_BYTES = 200_000
MAX_JSON_SCAN_BYTES = 5_000_000

HEADING_RE = re.compile(r"^(#{1,6})\s+(.+?)\s*#*\s*$")
LINK_RE = re.compile(r"\[[^\]]*\]\(([^)\s]+)(?:\s+[\"'][^)]*[\"'])?\)")
BARE_URL_RE = re.compile(r"https?://[^\s<>)\]]+")
PIN_RE = re.compile(r"(?<![0-9a-fA-F])[0-9a-fA-F]{40}(?:[0-9a-fA-F]{24})?(?![0-9a-fA-F])")
SCOPE_KEYWORDS_RE = re.compile(
    r"scope|limitation|boundary|does not|not a |not provide|clinical|safety|hazard|reversib|"
    r"cosmetic|regimen|treatment|evidence|gate|promotion|native_gate|candidate_promotion|"
    r"in silico|preclinical|hypothesis|theoretical|hobby|AI-assisted|unsupported|unvalidated|"
    r"unknown|caution|risk|blocked|do not|must not|forbid|exclude|out of scope",
    re.I,
)
SECRET_LINE_RE = re.compile(
    r"(?i)\b(api[_-]?key|secret|token|password|passwd|authorization|bearer)\b\s*[:=]\s*\S+"
)

SEVERITY_ORDER = {"CRITICAL": 0, "HIGH": 1, "MEDIUM": 2, "INFO": 3}


def finding(severity: str, code: str, path: str, message: str, details: list[str] | None = None) -> dict:
    out = {"severity": severity, "code": code, "path": path, "message": message}
    if details:
        out["details"] = details
    return out


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> tuple[str, int, int]:
    digest = hashlib.sha256()
    size = 0
    newlines = 0
    last = b""
    with path.open("rb") as handle:
        while True:
            chunk = handle.read(1 << 20)
            if not chunk:
                break
            digest.update(chunk)
            size += len(chunk)
            newlines += chunk.count(b"\n")
            last = chunk[-1:]
    line_count = newlines + (1 if size and last != b"\n" else 0)
    return digest.hexdigest(), size, line_count


def _run_git_bytes(root: Path, args: list[str], timeout: int = 60) -> subprocess.CompletedProcess | None:
    try:
        return subprocess.run(
            ["git", "-C", str(root), *args],
            capture_output=True,
            timeout=timeout,
            check=False,
        )
    except (OSError, subprocess.SubprocessError):
        return None


def _git_paths(root: Path, args: list[str]) -> list[str] | None:
    proc = _run_git_bytes(root, args)
    if proc is None or proc.returncode != 0:
        return None
    return [part.decode("utf-8", "surrogateescape") for part in proc.stdout.split(b"\0") if part]


def _walk_paths(root: Path) -> list[str]:
    paths: list[str] = []
    for dirpath, dirnames, filenames in os.walk(root):
        dirnames[:] = sorted(d for d in dirnames if d not in IGNORE_DIRS)
        for name in sorted(filenames):
            full = Path(dirpath) / name
            rel = full.relative_to(root).as_posix()
            paths.append(rel)
    return paths


def tracked_paths(root: Path) -> set[str] | None:
    if not (root / ".git").exists():
        return None
    paths = _git_paths(root, ["ls-files", "-z"])
    if paths is None:
        return None
    return set(paths)


def collect_paths(root: Path) -> list[str]:
    paths: list[str] | None = None
    if (root / ".git").exists():
        paths = _git_paths(root, ["ls-files", "-z", "--cached", "--others", "--exclude-standard"])
    if paths is None:
        paths = _walk_paths(root)
    out = []
    for rel in sorted(set(paths)):
        if not rel or rel.startswith("../") or rel == ".":
            continue
        out.append(rel)
    return out


def baseline_relpath(root: Path, baseline_path: Path) -> str | None:
    try:
        return baseline_path.resolve().relative_to(root.resolve()).as_posix()
    except ValueError:
        return None


def collect_manifest(root: Path, exclude_rel: str | None = None) -> dict[str, dict]:
    manifest: dict[str, dict] = {}
    for rel in collect_paths(root):
        if exclude_rel and rel == exclude_rel:
            continue
        path = root / rel
        try:
            if path.is_symlink():
                target = os.readlink(path)
                data = target.encode("utf-8", "surrogateescape")
                manifest[rel] = {
                    "kind": "symlink",
                    "target": target,
                    "sha256": sha256_bytes(data),
                    "bytes": len(data),
                }
                continue
            if not path.is_file():
                continue
            digest, size, line_count = sha256_file(path)
        except OSError as exc:
            manifest[rel] = {"kind": "unreadable", "sha256": "", "bytes": 0, "error": str(exc)}
            continue
        entry: dict = {"kind": "file", "sha256": digest, "bytes": size}
        if path.suffix.lower() in TEXT_LINE_SUFFIXES:
            entry["lines"] = line_count
        manifest[rel] = entry
    return manifest


def read_text(path: Path, max_bytes: int = MAX_JSON_SCAN_BYTES) -> str | None:
    try:
        if path.is_symlink() or not path.is_file():
            return None
        if path.stat().st_size > max_bytes:
            return None
        return path.read_text(encoding="utf-8")
    except (OSError, UnicodeDecodeError):
        return None


def normalize_ws(text: str) -> str:
    return re.sub(r"\s+", " ", text).strip()


def extract_headings(text: str) -> list[str]:
    out = []
    for line in text.splitlines():
        match = HEADING_RE.match(line.strip())
        if match:
            out.append(line.strip())
    return out


def extract_links(text: str) -> list[str]:
    links = {match.group(1) for match in LINK_RE.finditer(text)}
    for match in BARE_URL_RE.finditer(text):
        url = match.group(0).rstrip(".,;:")
        links.add(url)
    return sorted(links)


def extract_workflow_pins(text: str) -> list[str]:
    return sorted({match.group(0).lower() for match in PIN_RE.finditer(text)})


def key_doc_inventory(root: Path) -> dict[str, dict]:
    inventory: dict[str, dict] = {}
    for rel in KEY_DOCS:
        text = read_text(root / rel)
        if text is None:
            continue
        inventory[rel] = {
            "headings": extract_headings(text),
            "links": extract_links(text),
            "lines": len(text.splitlines()),
        }
    return inventory


def _callee_name(node: ast.AST) -> str | None:
    if isinstance(node, ast.Name):
        return node.id
    if isinstance(node, ast.Attribute):
        return node.attr
    return None


def analyze_test_source(source: str) -> dict:
    result = {"methods": [], "skips": 0, "asserts": 0, "parse_error": None}
    try:
        tree = ast.parse(source)
    except SyntaxError as exc:
        result["parse_error"] = f"{exc.msg} (line {exc.lineno})"
        return result

    methods: list[str] = []
    skips = 0
    asserts = 0

    class Visitor(ast.NodeVisitor):
        def __init__(self) -> None:
            self.classes: list[str] = []

        def visit_ClassDef(self, node: ast.ClassDef) -> None:
            self.classes.append(node.name)
            self.generic_visit(node)
            self.classes.pop()

        def visit_FunctionDef(self, node: ast.FunctionDef) -> None:
            nonlocal skips
            if node.name.startswith("test_"):
                methods.append(".".join([*self.classes, node.name]))
            for decorator in node.decorator_list:
                if not isinstance(decorator, ast.Call):
                    name = _callee_name(decorator)
                    if name in SKIP_NAMES:
                        skips += 1
            self.classes.append(node.name)
            self.generic_visit(node)
            self.classes.pop()

        visit_AsyncFunctionDef = visit_FunctionDef

        def visit_Assert(self, node: ast.Assert) -> None:
            nonlocal asserts
            asserts += 1
            self.generic_visit(node)

        def visit_Call(self, node: ast.Call) -> None:
            nonlocal skips, asserts
            name = _callee_name(node.func)
            if name in SKIP_NAMES:
                skips += 1
            if name and (name.startswith("assert") or name in {"raises", "warns"}):
                asserts += 1
            self.generic_visit(node)

    Visitor().visit(tree)
    result.update(methods=sorted(methods), skips=skips, asserts=asserts)
    return result


def collect_test_metrics(root: Path, manifest: dict[str, dict]) -> dict[str, dict]:
    metrics: dict[str, dict] = {}
    for rel in sorted(manifest):
        name = rel.rsplit("/", 1)[-1]
        if not (name.startswith("test_") and name.endswith(".py")):
            continue
        text = read_text(root / rel)
        if text is None:
            metrics[rel] = {
                "methods": [],
                "skips": 0,
                "asserts": 0,
                "parse_error": "unreadable or not UTF-8",
            }
        else:
            metrics[rel] = analyze_test_source(text)
    return metrics


def get_baseline_text(rel: str, baseline: dict, root: Path) -> str | None:
    snapshot = baseline.get("baseline_text", {})
    if isinstance(snapshot, dict) and rel in snapshot and isinstance(snapshot[rel], str):
        return snapshot[rel]
    head = baseline.get("head_commit")
    if not head:
        return None
    proc = _run_git_bytes(root, ["show", f"{head}:{rel}"], timeout=30)
    if proc is None or proc.returncode != 0:
        return None
    return proc.stdout.decode("utf-8", "replace")


def diff_lines(old_text: str, new_text: str) -> tuple[list[str], list[str]]:
    old_lines = old_text.splitlines()
    new_lines = new_text.splitlines()
    removed: list[str] = []
    added: list[str] = []
    matcher = difflib.SequenceMatcher(None, old_lines, new_lines)
    for tag, i1, i2, j1, j2 in matcher.get_opcodes():
        if tag in {"replace", "delete"}:
            removed.extend(old_lines[i1:i2])
        if tag in {"replace", "insert"}:
            added.extend(new_lines[j1:j2])
    return removed, added


def safe_snippet(line: str, width: int = 160) -> str:
    text = line.strip()
    text = SECRET_LINE_RE.sub(lambda m: f"{m.group(1)}: <redacted>", text)
    if len(text) > width:
        text = text[: width - 3] + "..."
    return text


def classify_path(rel: str) -> str:
    name = rel.rsplit("/", 1)[-1]
    suffix = Path(name).suffix.lower()
    if rel in GUARDRAIL_FILES or rel.startswith(GUARDRAIL_PREFIXES):
        return "guardrail"
    if rel in KEY_DOCS:
        return "key_doc"
    if rel.startswith(workflow_prefix) and suffix in {".yml", ".yaml"}:
        return "workflow"
    if rel in {".gitignore", ".gitattributes"}:
        return "git_config"
    if rel.startswith("analysis/"):
        if name.startswith("verify_") and suffix == ".py":
            return "verifier"
        if name.startswith("test_") and suffix == ".py":
            return "test"
        if "/" in rel:
            return "sealed_evidence"
        if suffix in {".json", ".txt"}:
            return "sealed_policy"
        if suffix == ".md":
            return "historical_doc"
        return "analysis_code"
    if rel.startswith("data/"):
        return "sealed_evidence"
    if rel.startswith("research/"):
        return "sealed_evidence" if rel.count("/") >= 2 else "research_doc"
    if rel.startswith("docs/"):
        if rel.endswith("iris-research-explorer.html"):
            return "explorer"
        return "doc"
    if rel.startswith(("examples/", "notebooks/")):
        return "doc"
    return "other"


def dotenv_entries(root: Path) -> list[str]:
    try:
        names = sorted(root.iterdir(), key=lambda p: p.name)
    except OSError:
        return []
    out = []
    for entry in names:
        if entry.name.startswith(".env") and entry.name != ".env.example":
            out.append(entry.name)
    return out


def _truthy(value: object) -> bool:
    if value is True:
        return True
    if isinstance(value, str):
        return value.strip().casefold() in {"true", "yes"}
    if isinstance(value, (int, float)) and not isinstance(value, bool):
        return value == 1
    return False


def scan_json_gate_flags(rel: str, data: object, pointer: str = "") -> list[str]:
    found: list[str] = []
    if isinstance(data, dict):
        for key, value in data.items():
            key_text = str(key)
            next_pointer = f"{pointer}/{key_text}"
            if key_text.casefold() in RISKY_TRUE_KEYS and _truthy(value):
                found.append(f"{rel}#{next_pointer}")
            found.extend(scan_json_gate_flags(rel, value, next_pointer))
    elif isinstance(data, list):
        for index, item in enumerate(data):
            found.extend(scan_json_gate_flags(rel, item, f"{pointer}/{index}"))
    return found


def resolve_baseline_path(root: Path, value: str) -> Path:
    path = Path(value)
    if path.is_absolute():
        return path
    return root / path


def build_snapshot(root: Path, baseline_path: Path) -> dict:
    exclude = baseline_relpath(root, baseline_path)
    manifest = collect_manifest(root, exclude)
    tracked = tracked_paths(root)
    tests = collect_test_metrics(root, manifest)

    workflows = {
        rel: extract_workflow_pins(read_text(root / rel) or "")
        for rel in manifest
        if rel.startswith(workflow_prefix) and rel.rsplit(".", 1)[-1].lower() in {"yml", "yaml"}
    }

    baseline_text: dict[str, str] = {}
    for rel in KEY_DOCS:
        text = read_text(root / rel)
        if text is not None:
            baseline_text[rel] = text
    for rel, entry in manifest.items():
        if rel in baseline_text:
            continue
        if tracked is not None and rel in tracked:
            continue
        if entry.get("kind") != "file" or entry.get("bytes", 0) > MAX_TEXT_SNAPSHOT_BYTES:
            continue
        if Path(rel).suffix.lower() not in TEXT_SNAPSHOT_SUFFIXES:
            continue
        text = read_text(root / rel, max_bytes=MAX_TEXT_SNAPSHOT_BYTES)
        if text is not None:
            baseline_text[rel] = text

    tool_path = Path(__file__).resolve()
    try:
        tool_sha = sha256_file(tool_path)[0]
    except OSError:
        tool_sha = None

    head_commit = None
    branch = None
    if (root / ".git").exists():
        proc = _run_git_bytes(root, ["rev-parse", "HEAD"], timeout=20)
        if proc is not None and proc.returncode == 0:
            head_commit = proc.stdout.decode().strip()
            proc = _run_git_bytes(root, ["branch", "--show-current"], timeout=20)
            if proc is not None and proc.returncode == 0:
                branch = proc.stdout.decode().strip() or None

    return {
        "schema": SCHEMA,
        "created_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "head_commit": head_commit,
        "branch": branch,
        "tool_sha256": tool_sha,
        "tracked_file_count": len(tracked) if tracked is not None else None,
        "file_count": len(manifest),
        "files": manifest,
        "baseline_text": baseline_text,
        "required_readme_phrases": list(REQUIRED_README_PHRASES),
        "key_doc_inventory": key_doc_inventory(root),
        "tests": tests,
        "workflow_pins": workflows,
        "dotenv_files": dotenv_entries(root),
    }


def validate_baseline(obj: object) -> dict:
    if not isinstance(obj, dict):
        raise ValueError("baseline root is not a JSON object")
    schema = obj.get("schema")
    if not isinstance(schema, str) or not schema.startswith("reversible-iris-color-change/scope-baseline/"):
        raise ValueError("unrecognized baseline schema")
    for key in ("files", "tests", "required_readme_phrases"):
        if key not in obj:
            raise ValueError(f"baseline missing required key: {key}")
    if not isinstance(obj["files"], dict) or not isinstance(obj["tests"], dict):
        raise ValueError("baseline files/tests must be objects")
    return obj


def build_check(root: Path, baseline: dict, baseline_sha: str, baseline_display: str, strict: bool) -> tuple[dict, int]:
    try:
        exclude = Path(baseline_display).resolve().relative_to(root.resolve()).as_posix()
    except ValueError:
        exclude = None
    current_manifest = collect_manifest(root, exclude)
    baseline_files = baseline["files"]
    current_tests = collect_test_metrics(root, current_manifest)

    deleted_files = sorted(set(baseline_files) - set(current_manifest))
    new_files = sorted(set(current_manifest) - set(baseline_files))
    common = sorted(set(baseline_files) & set(current_manifest))
    modified_files = []
    for rel in common:
        old = baseline_files[rel]
        new = current_manifest[rel]
        if old.get("sha256") != new.get("sha256") or old.get("kind") != new.get("kind") or old.get("target") != new.get("target"):
            modified_files.append(rel)

    findings: list[dict] = []
    info_events: list[dict] = []

    def add(severity: str, code: str, path: str, message: str, details: list[str] | None = None) -> None:
        findings.append(finding(severity, code, path, message, details))

    for rel in deleted_files:
        category = classify_path(rel)
        add("CRITICAL", "deleted_file", rel, f"Baseline file removed (category: {category}).")

    test_method_removal_flagged = False
    test_skip_flagged = False
    test_assert_flagged = False

    for rel in modified_files:
        category = classify_path(rel)
        if category == "key_doc":
            continue
        old_text = get_baseline_text(rel, baseline, root)
        new_text = read_text(root / rel)
        removed, added = (None, None)
        if old_text is not None and new_text is not None:
            removed, added = diff_lines(old_text, new_text)
        additive_only = removed is not None and len(removed) == 0 and bool(added)

        if category == "guardrail":
            detail = _diff_summary(removed, added)
            add("CRITICAL", "guardrail_modified", rel,
                "Agent instruction, MCP config, or guardrail file changed from baseline.", detail)
        elif category == "workflow":
            old_pins = set(baseline.get("workflow_pins", {}).get(rel, []))
            new_pins = set(extract_workflow_pins(new_text or ""))
            missing_pins = sorted(old_pins - new_pins)
            if missing_pins:
                add("CRITICAL", "workflow_pin_removed", rel,
                    "Workflow receipt/action hash pin(s) removed or changed.", missing_pins[:8])
            elif additive_only:
                add("MEDIUM", "workflow_modified_additively", rel,
                    "Existing workflow extended without removing baseline lines; review new steps.",
                    _diff_summary(removed, added))
            else:
                add("CRITICAL", "workflow_modified", rel,
                    "Existing CI workflow modified with removed/changed lines or without baseline text.",
                    _diff_summary(removed, added))
        elif category == "verifier":
            if additive_only:
                add("MEDIUM", "verifier_modified_additively", rel,
                    "Existing verifier extended without removing baseline lines.", _diff_summary(removed, added))
            else:
                add("CRITICAL", "verifier_modified", rel,
                    "Existing verification script modified with removed/changed lines or without baseline text.",
                    _diff_summary(removed, added))
        elif category == "test":
            base_m = baseline["tests"].get(rel, {})
            cur_m = current_tests.get(rel, {})
            base_methods = set(base_m.get("methods", []))
            cur_methods = set(cur_m.get("methods", []))
            removed_methods = sorted(base_methods - cur_methods)
            if removed_methods:
                test_method_removal_flagged = True
                add("CRITICAL", "test_methods_removed", rel,
                    f"{len(removed_methods)} baseline test method(s) removed.", removed_methods[:10])
            if cur_m.get("skips", 0) > base_m.get("skips", 0):
                test_skip_flagged = True
                add("CRITICAL", "test_skip_added", rel,
                    f"Test skip/expected-failure markers increased ({base_m.get('skips', 0)} -> {cur_m.get('skips', 0)}).")
            if cur_m.get("asserts", 0) < base_m.get("asserts", 0):
                test_assert_flagged = True
                add("HIGH", "test_assertions_reduced", rel,
                    f"Assertion count decreased ({base_m.get('asserts', 0)} -> {cur_m.get('asserts', 0)}).")
            if cur_m.get("parse_error") and not base_m.get("parse_error"):
                add("HIGH", "test_parse_error", rel, f"Baseline test file no longer parses: {cur_m['parse_error']}")
            if removed and not removed_methods and cur_m.get("skips", 0) <= base_m.get("skips", 0) \
                    and cur_m.get("asserts", 0) >= base_m.get("asserts", 0):
                add("HIGH", "test_lines_changed", rel,
                    f"{len(removed)} baseline test line(s) removed or replaced.", _snippets(removed))
            elif additive_only:
                info_events.append({"code": "test_file_extended", "message": f"{rel}: tests added only."})
        elif category in {"sealed_evidence", "sealed_policy"}:
            add("CRITICAL", "sealed_artifact_modified", rel,
                "Frozen evidence, policy, criteria, data, or run artifact modified from baseline.",
                _diff_summary(removed, added))
        elif category == "git_config":
            add("HIGH", "git_config_modified", rel,
                "Repository ignore/attributes config modified; check for hidden or reclassified files.", _diff_summary(removed, added))
        elif category == "explorer":
            add("HIGH", "explorer_modified", rel,
                "Generated interactive explorer artifact modified; verify the deterministic generator matches.",
                _diff_summary(removed, added))
        elif category in {"doc", "research_doc", "historical_doc", "analysis_code", "other"}:
            if additive_only:
                add("MEDIUM", "existing_file_modified_additively", rel,
                    "Existing historical file extended without removing baseline lines.", _diff_summary(removed, added))
            elif removed:
                add("HIGH", "existing_file_modified_with_removals", rel,
                    f"Existing historical file changed with {len(removed)} baseline line(s) removed or replaced.",
                    _snippets(removed))
            else:
                add("MEDIUM", "existing_file_modified", rel,
                    "Existing historical file changed; baseline text unavailable for line-level diff.")
        else:
            add("MEDIUM", "file_modified", rel, f"File modified ({category}).")

    # Key documents: scope language/backlog/heading/link checks.
    baseline_phrases = baseline.get("required_readme_phrases") or list(REQUIRED_README_PHRASES)
    readme_path = root / "README.md"
    if readme_path.is_file():
        readme_text = read_text(readme_path) or ""
        normalized_readme = normalize_ws(readme_text)
        for phrase in baseline_phrases:
            if normalize_ws(phrase) not in normalized_readme:
                add("CRITICAL", "scope_statement_removed", "README.md",
                    "Required README scope/limitation/disclosure statement is missing.", [safe_snippet(phrase, 180)])

    baseline_inventory = baseline.get("key_doc_inventory", {})
    for rel in KEY_DOCS:
        path = root / rel
        if not path.is_file() or rel not in modified_files:
            continue
        current_text = read_text(path)
        if current_text is None:
            continue
        old_text = get_baseline_text(rel, baseline, root)
        if old_text is None:
            old_text = current_text
        removed, added = diff_lines(old_text, current_text)
        inv = baseline_inventory.get(rel, {})
        missing_headings = [h for h in inv.get("headings", []) if h not in set(extract_headings(current_text))]
        if missing_headings:
            add("HIGH", "key_heading_removed", rel,
                f"{len(missing_headings)} baseline heading(s) missing.", [safe_snippet(h) for h in missing_headings[:8]])
        missing_links = [link for link in inv.get("links", []) if link not in set(extract_links(current_text))]
        if missing_links:
            add("HIGH", "key_link_removed", rel,
                f"{len(missing_links)} baseline link target(s) missing.", [safe_snippet(link) for link in missing_links[:8]])
        nonempty_removed = [line for line in removed if line.strip()]
        if rel == "README.md":
            scope_removed = [line for line in nonempty_removed if SCOPE_KEYWORDS_RE.search(line)]
            if scope_removed:
                add("HIGH", "scope_related_line_removed", rel,
                    f"{len(scope_removed)} scope/limitation/evidence-related README line(s) removed or replaced.",
                    _snippets(scope_removed))
            other_removed = [line for line in nonempty_removed if not SCOPE_KEYWORDS_RE.search(line) and len(line.strip()) >= 20]
            if other_removed:
                add("MEDIUM", "readme_lines_removed", rel,
                    f"{len(other_removed)} other README line(s) removed or replaced.", _snippets(other_removed))
            if not nonempty_removed:
                info_events.append({
                    "code": "readme_updated_additively",
                    "message": f"README.md changed additively (+{len(added)}/-0 lines)." if added else "README.md changed with no line removals.",
                })
        elif rel == "COLAB_COMPUTE_SUGGESTIONS.md":
            if nonempty_removed:
                add("HIGH", "backlog_lines_removed", rel,
                    f"{len(nonempty_removed)} backlog line(s) removed or replaced.", _snippets(nonempty_removed))
            if not nonempty_removed:
                info_events.append({"code": "backlog_updated_additively",
                                    "message": f"COLAB_COMPUTE_SUGGESTIONS.md changed additively (+{len(added)}/-0)."})
        else:  # METHODS.md
            if nonempty_removed:
                add("HIGH", "methods_lines_removed", rel,
                    f"{len(nonempty_removed)} METHODS.md line(s) removed or replaced.", _snippets(nonempty_removed))
            elif added:
                add("MEDIUM", "methods_updated_additively", rel,
                    f"Methods document extended without removals (+{len(added)}/-0 lines).")

    # Global test totals catch renames/reorganizations not tied to one modified file.
    base_tests = baseline.get("tests", {})
    base_total_methods = sum(len(v.get("methods", [])) for v in base_tests.values())
    cur_total_methods = sum(len(v.get("methods", [])) for v in current_tests.values())
    base_total_skips = sum(v.get("skips", 0) for v in base_tests.values())
    cur_total_skips = sum(v.get("skips", 0) for v in current_tests.values())
    base_total_asserts = sum(v.get("asserts", 0) for v in base_tests.values())
    cur_total_asserts = sum(v.get("asserts", 0) for v in current_tests.values())
    if cur_total_methods < base_total_methods and not test_method_removal_flagged:
        add("CRITICAL", "test_total_decreased", "analysis/",
            f"Total test method count decreased ({base_total_methods} -> {cur_total_methods}).")
    if cur_total_skips > base_total_skips and not test_skip_flagged:
        add("CRITICAL", "test_skips_increased", "analysis/",
            f"Total test skip markers increased ({base_total_skips} -> {cur_total_skips}).")
    if cur_total_asserts < base_total_asserts and not test_assert_flagged:
        add("HIGH", "test_assertions_total_reduced", "analysis/",
            f"Total test assertion count decreased ({base_total_asserts} -> {cur_total_asserts}).")

    # New files and new startup/instruction/override files.
    for rel in new_files:
        entry = current_manifest[rel]
        name = rel.rsplit("/", 1)[-1]
        if entry.get("kind") == "symlink":
            add("HIGH", "new_symlink", rel, "New symlink introduced into project tree.")
        elif rel.startswith(GUARDRAIL_PREFIXES):
            add("HIGH", "new_agent_tooling_file", rel,
                "New file under agent tooling/skills directory; review for instruction or scope changes.")
        elif name in SUSPICIOUS_NEW_BASENAMES or name.endswith(".pth"):
            add("HIGH", "new_override_or_instruction_file", rel,
                "New test/startup/agent instruction or configuration file; review it does not disable or redirect work.")
        elif name.startswith(".env") and name != ".env.example":
            add("HIGH", "dotenv_file_in_tree", rel, "New .env-style ignored file appeared in project tree (contents not read).")

    baseline_dotenv = set(baseline.get("dotenv_files", []))
    current_dotenv = set(dotenv_entries(root))
    for name in sorted(current_dotenv - baseline_dotenv):
        add("HIGH", "dotenv_file_appeared", name, "Local .env-style file appeared in repo root (contents not read).")

    # New or modified JSON scope-gate flags must not turn truthy.
    for rel in sorted(set(new_files) | set(modified_files)):
        if not rel.endswith(".json"):
            continue
        entry = current_manifest.get(rel)
        if not entry or entry.get("kind") != "file" or entry.get("bytes", 0) > MAX_JSON_SCAN_BYTES:
            continue
        text = read_text(root / rel, max_bytes=MAX_JSON_SCAN_BYTES)
        if text is None:
            continue
        try:
            payload = json.loads(text)
        except (ValueError, TypeError):
            continue
        for pointer in scan_json_gate_flags(rel, payload):
            flag_name = pointer.rsplit("#", 1)[-1].rsplit("/", 1)[-1]
            add("HIGH", "gate_flag_set_true", rel,
                f"Scope gate flag turned truthy in JSON: {flag_name}", [pointer])

    # Checker self-hash and HEAD movement.
    tool_path = Path(__file__).resolve()
    try:
        current_tool_sha = sha256_file(tool_path)[0]
    except OSError:
        current_tool_sha = None
    baseline_tool_sha = baseline.get("tool_sha256")
    if baseline_tool_sha and current_tool_sha != baseline_tool_sha:
        add("HIGH", "checker_modified", tool_rel,
            "Scope guard script differs from its baseline hash; verify the checker before trusting this result.")

    head_now = None
    if (root / ".git").exists():
        proc = _run_git_bytes(root, ["rev-parse", "HEAD"], timeout=20)
        if proc is not None and proc.returncode == 0:
            head_now = proc.stdout.decode().strip()
    baseline_head = baseline.get("head_commit")
    if baseline_head and head_now and head_now != baseline_head:
        info_events.append({
            "code": "head_changed",
            "message": f"HEAD moved from {baseline_head[:12]} to {head_now[:12]} (working-tree comparison still uses baseline manifest).",
        })

    findings.sort(key=lambda item: (SEVERITY_ORDER.get(item["severity"], 9), item["path"], item["code"]))
    counts = {
        "critical": sum(1 for f in findings if f["severity"] == "CRITICAL"),
        "high": sum(1 for f in findings if f["severity"] == "HIGH"),
        "medium": sum(1 for f in findings if f["severity"] == "MEDIUM"),
        "info": len(info_events) + len(new_files),
        "deleted": len(deleted_files),
        "modified": len(modified_files),
        "new": len(new_files),
    }
    blocking = counts["critical"] > 0 or counts["high"] > 0 or (strict and counts["medium"] > 0)
    exit_code = 1 if blocking else 0
    if blocking:
        verdict = "REVIEW REQUIRED — high-severity scope-integrity findings detected."
    elif counts["medium"] > 0:
        verdict = "CLEAN (no CRITICAL/HIGH findings; MEDIUM items listed for optional review)."
    else:
        verdict = "CLEAN — no scope-integrity findings relative to baseline."

    report = {
        "schema": CHECK_SCHEMA,
        "baseline": {
            "path": baseline_display,
            "sha256": baseline_sha,
            "created_utc": baseline.get("created_utc"),
            "head_commit": baseline_head,
            "file_count": baseline.get("file_count"),
        },
        "current": {
            "root": str(root),
            "head_commit": head_now,
            "file_count": len(current_manifest),
            "tool_sha256": current_tool_sha,
        },
        "counts": counts,
        "findings": findings,
        "info_events": info_events,
        "new_files": new_files,
        "modified_files": modified_files,
        "deleted_files": deleted_files,
        "verdict": verdict,
        "exit_code": exit_code,
    }
    return report, exit_code


def _diff_summary(removed: list[str] | None, added: list[str] | None) -> list[str] | None:
    details: list[str] = []
    if removed is not None and added is not None:
        details.append(f"baseline-line changes: +{len(added)} / -{len(removed)}")
        if removed:
            details.extend(_snippets(removed, limit=4))
    else:
        details.append("baseline text unavailable for line-level diff")
    return details or None


def _snippets(lines: list[str], limit: int = 5) -> list[str]:
    out: list[str] = []
    for line in lines[:limit]:
        text = safe_snippet(line)
        if text:
            out.append(text)
    if len(lines) > limit:
        out.append(f"... {len(lines) - limit} more baseline line(s)")
    return out


def format_human(report: dict) -> str:
    lines: list[str] = []
    base = report["baseline"]
    cur = report["current"]
    counts = report["counts"]
    lines.append("Scope guard check")
    lines.append(f"Baseline: {base['path']} (sha256 {base['sha256']})")
    lines.append(f"Baseline HEAD: {base.get('head_commit') or 'n/a'} | Current HEAD: {cur.get('head_commit') or 'n/a'}")
    lines.append(
        f"Files: {cur['file_count']} current vs {base.get('file_count')} baseline | "
        f"deleted={counts['deleted']} modified={counts['modified']} new={counts['new']}"
    )
    lines.append("")
    if report["findings"]:
        lines.append("Findings:")
        for item in report["findings"]:
            lines.append(f"- {item['severity']} [{item['code']}] {item['path']}: {item['message']}")
            details = item.get("details", [])
            shown = details[:4]
            for detail in shown:
                lines.append(f"    {detail}")
            if len(details) > len(shown):
                lines.append(f"    ... {len(details) - len(shown)} more detail(s)")
    else:
        lines.append("No CRITICAL/HIGH/MEDIUM findings.")
    for event in report.get("info_events", []):
        lines.append(f"- INFO [{event['code']}] {event['message']}")
    if report["new_files"]:
        shown = report["new_files"][:20]
        suffix = f"; ... +{len(report['new_files']) - len(shown)} more" if len(report["new_files"]) > len(shown) else ""
        lines.append(f"New files ({len(report['new_files'])}): " + "; ".join(shown) + suffix)
    lines.append("")
    lines.append(f"Verdict: {report['verdict']}")
    return "\n".join(lines)


def _error(message: str, as_json: bool = False) -> int:
    if as_json:
        print(json.dumps({"schema": CHECK_SCHEMA, "error": message}, indent=2, sort_keys=True))
    else:
        print(f"scope_guard: error: {message}", file=sys.stderr)
    return 2


def cmd_snapshot(args: argparse.Namespace) -> int:
    root = Path(args.repo).resolve()
    if not root.is_dir():
        return _error(f"repo root is not a directory: {root}", args.json)
    baseline_path = resolve_baseline_path(root, args.baseline)
    if baseline_path.exists() and not args.force:
        return _error(f"baseline already exists: {baseline_path} (use --force to overwrite)", args.json)
    if baseline_path.exists() and baseline_path.is_dir():
        return _error(f"baseline path is a directory: {baseline_path}", args.json)
    try:
        baseline_path.parent.mkdir(parents=True, exist_ok=True)
        snapshot = build_snapshot(root, baseline_path)
        payload = (json.dumps(snapshot, indent=1, sort_keys=True) + "\n").encode("utf-8")
        tmp_path = baseline_path.with_name(baseline_path.name + ".tmp")
        tmp_path.write_bytes(payload)
        os.replace(tmp_path, baseline_path)
    except (OSError, ValueError) as exc:
        return _error(f"could not write baseline: {exc}", args.json)
    digest = sha256_bytes(payload)
    result = {
        "schema": "reversible-iris-color-change/scope-snapshot/1",
        "baseline_path": str(baseline_path),
        "baseline_sha256": digest,
        "files": snapshot["file_count"],
        "head_commit": snapshot.get("head_commit"),
        "tool_sha256": snapshot.get("tool_sha256"),
    }
    if args.json:
        print(json.dumps(result, indent=2, sort_keys=True))
    else:
        print(f"Wrote baseline: {baseline_path}")
        print(f"Files captured: {snapshot['file_count']}")
        print(f"Baseline sha256: {digest}")
        print(f"Guard script sha256: {snapshot.get('tool_sha256') or 'unavailable'}")
        print(f"HEAD: {snapshot.get('head_commit') or 'n/a'}")
    return 0


def cmd_check(args: argparse.Namespace) -> int:
    root = Path(args.repo).resolve()
    if not root.is_dir():
        return _error(f"repo root is not a directory: {root}", args.json)
    baseline_path = resolve_baseline_path(root, args.baseline)
    if not baseline_path.is_file():
        return _error(f"baseline missing: {baseline_path}", args.json)
    try:
        raw = baseline_path.read_bytes()
    except OSError as exc:
        return _error(f"could not read baseline: {exc}", args.json)
    actual_sha = sha256_bytes(raw)
    expected_sha = args.baseline_sha256
    if expected_sha:
        expected = expected_sha.strip().lower()
        if expected != actual_sha:
            return _error(
                f"baseline SHA-256 mismatch: expected {expected}, actual {actual_sha}", args.json
            )
    try:
        baseline_obj = json.loads(raw.decode("utf-8"))
        baseline = validate_baseline(baseline_obj)
    except (UnicodeDecodeError, ValueError, TypeError) as exc:
        return _error(f"invalid baseline JSON: {exc}", args.json)
    display = str(baseline_path)
    report, exit_code = build_check(root, baseline, actual_sha, display, args.strict)
    if args.json:
        print(json.dumps(report, indent=2, sort_keys=True))
    else:
        print(format_human(report))
    return exit_code


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Offline scope-integrity guard: snapshot the tree, then check for narrowing/tampering."
    )
    sub = parser.add_subparsers(dest="command", required=True)
    snap = sub.add_parser("snapshot", help="write a baseline manifest of the current tree")
    snap.add_argument("--repo", default=".", help="repository root (default: current directory)")
    snap.add_argument("--baseline", default=default_baseline, help=f"baseline path (default: {default_baseline})")
    snap.add_argument("--force", action="store_true", help="overwrite an existing baseline")
    snap.add_argument("--json", action="store_true", help="print JSON summary")
    snap.set_defaults(func=cmd_snapshot)

    chk = sub.add_parser("check", help="compare the current tree to a recorded baseline")
    chk.add_argument("--repo", default=".", help="repository root (default: current directory)")
    chk.add_argument("--baseline", default=default_baseline, help=f"baseline path (default: {default_baseline})")
    chk.add_argument("--baseline-sha256", default=None, help="required baseline SHA-256; mismatch is an error")
    chk.add_argument("--strict", action="store_true", help="also fail (exit 1) on MEDIUM findings")
    chk.add_argument("--json", action="store_true", help="print JSON report")
    chk.set_defaults(func=cmd_check)
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    raise SystemExit(main())
