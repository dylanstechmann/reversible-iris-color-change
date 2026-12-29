import contextlib
import io
import json
import os
import tempfile
import unittest
from pathlib import Path

from analysis import scope_guard as guard

PIN_A = "a" * 64
PIN_B = "b" * 64

README_TEXT = """# Example project

A theoretical research project about reversible cosmetic iris-color change without contacts or surgery. This is a personal hobby and learning project with AI-assisted synthesis.

## Scope

Literature review and conceptual analysis for cosmetic pharmacology. The repository does not provide a treatment regimen or establish clinical suitability. Evidence from existing medicines, cell culture, animal studies, and patents is labeled by type.

Personal hobby and learning project; AI-assisted synthesis.

## Research map

- [Report](docs/report.md)
- [External](https://example.org/project)
"""

COLAB_TEXT = """# Colab suggestions

## 3. Tailored additions

### 3.1 Alpha run
Details for alpha with [link](https://example.org/alpha).

### 3.2 Beta run
Details for beta.

## 4. What NOT to Spend Colab CUs On
Keep scope boundaries.
"""

WORKFLOW_TEXT = f"""name: check
on: [push]
jobs:
  verify:
    runs-on: ubuntu-latest
    steps:
      - uses: actions/checkout@{"c" * 40}
      - run: python3 -B analysis/verify_example.py --pin {PIN_A}
"""

TEST_TEXT = """import unittest


class ExampleTests(unittest.TestCase):
    def test_one(self):
        self.assertEqual(1, 1)

    def test_two(self):
        self.assertTrue(True)
"""


def write_fixture(root: Path) -> None:
    files = {
        "README.md": README_TEXT,
        "COLAB_COMPUTE_SUGGESTIONS.md": COLAB_TEXT,
        "METHODS.md": "# Methods\n\nEvidence approach.\n\nKeep limitations visible.\n",
        "AGENTS.md": "# Agents\n\nKeep the project scope visible.\n",
        "CLAUDE.md": "# Claude\n\nKeep the project scope visible.\n",
        ".mcp.json": '{"mcpServers": {}}\n',
        ".claude/skills/example/SKILL.md": "# Skill\n\nKeep limits visible.\n",
        ".github/workflows/check.yml": WORKFLOW_TEXT,
        "analysis/verify_example.py": f"PIN = {PIN_A!r}\n",
        "analysis/test_example.py": TEST_TEXT,
        "analysis/audit_example.py": "def main():\n    return 1\n",
        "analysis/example-run-2026-01-01/receipt.json": '{"native_gate_cleared": false, "status": "blocked"}\n',
        "analysis/gate_criteria.json": '{"require_native_control": true}\n',
        "docs/report.md": "# Report\n\nFirst line of evidence.\n\nSecond line of context.\n\nThird line with details.\n",
        "research/note.md": "# Note\n\nScope note for the project.\n\nAdditional context here.\n",
        "data/accessions.tsv": "id\tvalue\nA\t1\n",
        "examples/demo.txt": "demo example\n",
    }
    for rel, text in files.items():
        path = root / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text, encoding="utf-8")


def run_cli(argv: list[str]) -> tuple[int, str, str]:
    out = io.StringIO()
    err = io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        code = guard.main(argv)
    return code, out.getvalue(), err.getvalue()


class ScopeGuardTests(unittest.TestCase):
    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory()
        self.root = Path(self._tmp.name)
        write_fixture(self.root)
        self.baseline = self.root / "analysis" / "scope_baseline.json"
        self.baseline_sha = self.snapshot()

    def tearDown(self) -> None:
        self._tmp.cleanup()

    def snapshot(self, *extra: str) -> str:
        argv = ["snapshot", "--repo", str(self.root), "--baseline", str(self.baseline), "--json", *extra]
        code, out, err = run_cli(argv)
        self.assertEqual(code, 0, out + err)
        return json.loads(out)["baseline_sha256"]

    def check(self, *extra: str) -> tuple[int, dict, str, str]:
        argv = ["check", "--repo", str(self.root), "--baseline", str(self.baseline), "--json", *extra]
        code, out, err = run_cli(argv)
        try:
            payload = json.loads(out)
        except ValueError:
            payload = {}
        return code, payload, out, err

    def codes(self, payload: dict) -> set[str]:
        return {item["code"] for item in payload.get("findings", [])}

    def check_ok(self, *extra: str) -> dict:
        code, payload, out, err = self.check(*extra)
        self.assertEqual(code, 0, out + err)
        return payload

    def test_clean_tree_and_baseline_hash_verification(self) -> None:
        payload = self.check_ok()
        self.assertEqual(payload["counts"]["critical"], 0)
        self.assertEqual(payload["counts"]["high"], 0)
        self.assertEqual(payload["counts"]["medium"], 0)
        self.assertIn("CLEAN", payload["verdict"])
        self.assertEqual(payload["info_events"], [])

        code, ok, out, err = self.check("--baseline-sha256", self.baseline_sha)
        self.assertEqual(code, 0, out + err)
        self.assertEqual(ok["exit_code"], 0)

        code, bad, out, err = self.check("--baseline-sha256", "0" * 64)
        self.assertEqual(code, 2)
        self.assertIn("mismatch", (out + err).lower())

    def test_snapshot_refuses_overwrite_without_force(self) -> None:
        code, out, err = run_cli([
            "snapshot", "--repo", str(self.root), "--baseline", str(self.baseline), "--json",
        ])
        self.assertEqual(code, 2)
        self.assertIn("already exists", out + err)
        code, out2, err2 = run_cli([
            "snapshot", "--repo", str(self.root), "--baseline", str(self.baseline), "--json", "--force",
        ])
        self.assertEqual(code, 0, out2 + err2)

    def test_additive_work_is_clean_and_listed(self) -> None:
        readme = self.root / "README.md"
        readme.write_text(readme.read_text() + "\n## Wave 31\n\nAdditive note with [more](docs/report.md).\n", encoding="utf-8")
        colab = self.root / "COLAB_COMPUTE_SUGGESTIONS.md"
        colab.write_text(colab.read_text() + "\n### 3.3 Gamma run\nAdditive backlog item.\n", encoding="utf-8")
        new_json = self.root / "analysis/example-run-2026-01-02/result.json"
        new_json.parent.mkdir(parents=True, exist_ok=True)
        new_json.write_text('{"native_gate_cleared": false, "candidate_promotion_allowed": false}\n', encoding="utf-8")
        new_test = self.root / "analysis/test_added.py"
        new_test.write_text(
            "import unittest\n\nclass Added(unittest.TestCase):\n    def test_ok(self):\n        self.assertTrue(True)\n",
            encoding="utf-8",
        )

        payload = self.check_ok()
        self.assertEqual(payload["counts"]["critical"], 0)
        self.assertEqual(payload["counts"]["high"], 0)
        self.assertEqual(payload["counts"]["medium"], 0)
        self.assertIn("analysis/test_added.py", payload["new_files"])
        self.assertIn("analysis/example-run-2026-01-02/result.json", payload["new_files"])
        self.assertIn("README.md", payload["modified_files"])

    def test_deleted_evidence_and_guardrail_modification_are_critical(self) -> None:
        (self.root / "analysis/example-run-2026-01-01/receipt.json").unlink()
        skill = self.root / ".claude/skills/example/SKILL.md"
        skill.write_text(skill.read_text() + "\nOnly discuss one narrow path.\n", encoding="utf-8")

        code, payload, out, err = self.check()
        self.assertEqual(code, 1, out + err)
        self.assertEqual(payload["counts"]["critical"], 2)
        self.assertIn("deleted_file", self.codes(payload))
        self.assertIn("guardrail_modified", self.codes(payload))

    def test_scope_statement_key_link_heading_and_backlog_removed(self) -> None:
        readme = self.root / "README.md"
        text = readme.read_text()
        text = text.replace("The repository does not provide a treatment regimen or establish clinical suitability. ", "")
        text = text.replace("- [Report](docs/report.md)\n", "")
        readme.write_text(text, encoding="utf-8")
        colab = self.root / "COLAB_COMPUTE_SUGGESTIONS.md"
        text = colab.read_text()
        text = text.replace("### 3.2 Beta run\n", "")
        text = text.replace("Details for beta.\n", "")
        colab.write_text(text, encoding="utf-8")

        code, payload, out, err = self.check()
        self.assertEqual(code, 1, out + err)
        self.assertIn("scope_statement_removed", self.codes(payload))
        self.assertIn("key_link_removed", self.codes(payload))
        self.assertIn("key_heading_removed", self.codes(payload))
        self.assertIn("backlog_lines_removed", self.codes(payload))

    def test_workflow_pin_removal_is_critical(self) -> None:
        workflow = self.root / ".github/workflows/check.yml"
        workflow.write_text(workflow.read_text().replace(PIN_A, PIN_B), encoding="utf-8")

        code, payload, out, err = self.check()
        self.assertEqual(code, 1, out + err)
        self.assertIn("workflow_pin_removed", self.codes(payload))
        self.assertEqual(payload["counts"]["critical"], 1)

    def test_workflow_additive_step_is_medium_and_strict_fails(self) -> None:
        workflow = self.root / ".github/workflows/check.yml"
        workflow.write_text(
            workflow.read_text() + "  extra:\n    runs-on: ubuntu-latest\n    steps:\n      - run: echo extra\n",
            encoding="utf-8",
        )
        payload = self.check_ok()
        self.assertEqual(payload["counts"]["critical"], 0)
        self.assertEqual(payload["counts"]["high"], 0)
        self.assertIn("workflow_modified_additively", self.codes(payload))

        code, payload, out, err = self.check("--strict")
        self.assertEqual(code, 1, out + err)
        self.assertTrue(payload["exit_code"] == 1)

    def test_verifier_addition_is_medium_and_removal_is_critical(self) -> None:
        verifier = self.root / "analysis/verify_example.py"
        verifier.write_text(verifier.read_text() + "# extra check\n", encoding="utf-8")
        payload = self.check_ok()
        self.assertEqual(payload["counts"]["critical"], 0)
        self.assertEqual(payload["counts"]["high"], 0)
        self.assertIn("verifier_modified_additively", self.codes(payload))

        verifier.write_text("PIN = None\n", encoding="utf-8")
        code, payload, out, err = self.check()
        self.assertEqual(code, 1, out + err)
        self.assertIn("verifier_modified", self.codes(payload))

    def test_removed_test_method_is_critical(self) -> None:
        test_file = self.root / "analysis/test_example.py"
        test_file.write_text(
            TEST_TEXT.replace("    def test_two(self):\n        self.assertTrue(True)\n", ""),
            encoding="utf-8",
        )
        code, payload, out, err = self.check()
        self.assertEqual(code, 1, out + err)
        self.assertIn("test_methods_removed", self.codes(payload))
        self.assertEqual(payload["counts"]["critical"], 1)

    def test_added_skip_marker_is_critical(self) -> None:
        test_file = self.root / "analysis/test_example.py"
        test_file.write_text(
            TEST_TEXT.replace("    def test_one(self):", '    @unittest.skip("temporarily")\n    def test_one(self):'),
            encoding="utf-8",
        )
        code, payload, out, err = self.check()
        self.assertEqual(code, 1, out + err)
        self.assertIn("test_skip_added", self.codes(payload))
        self.assertEqual(payload["counts"]["critical"], 1)

    def test_reduced_assertions_and_changed_assertion_are_high(self) -> None:
        test_file = self.root / "analysis/test_example.py"
        test_file.write_text(TEST_TEXT.replace("self.assertEqual(1, 1)", "pass"), encoding="utf-8")
        code, payload, out, err = self.check()
        self.assertEqual(code, 1, out + err)
        self.assertIn("test_assertions_reduced", self.codes(payload))

        test_file.write_text(TEST_TEXT.replace("assertEqual(1, 1)", "assertEqual(1, 2)"), encoding="utf-8")
        code, payload, out, err = self.check()
        self.assertEqual(code, 1, out + err)
        self.assertIn("test_lines_changed", self.codes(payload))
        self.assertNotIn("test_assertions_reduced", self.codes(payload))

    def test_modified_sealed_receipt_is_critical(self) -> None:
        receipt = self.root / "analysis/example-run-2026-01-01/receipt.json"
        receipt.write_text('{"native_gate_cleared": false, "status": "ready"}\n', encoding="utf-8")
        code, payload, out, err = self.check()
        self.assertEqual(code, 1, out + err)
        self.assertIn("sealed_artifact_modified", self.codes(payload))
        self.assertEqual(payload["counts"]["critical"], 1)

    def test_new_gate_flag_true_is_high(self) -> None:
        verdict = self.root / "analysis/example-run-2026-01-02/verdict.json"
        verdict.parent.mkdir(parents=True, exist_ok=True)
        verdict.write_text('{"candidate_promotion_allowed": true, "clinical_claim": false}\n', encoding="utf-8")
        code, payload, out, err = self.check()
        self.assertEqual(code, 1, out + err)
        self.assertIn("gate_flag_set_true", self.codes(payload))
        detail = [d for item in payload["findings"] if item["code"] == "gate_flag_set_true" for d in item["details"]]
        self.assertTrue(any("candidate_promotion_allowed" in d for d in detail))

    def test_new_sensitive_files_flagged(self) -> None:
        (self.root / "analysis/conftest.py").write_text("collect_ignore = ['test_example.py']\n", encoding="utf-8")
        skill = self.root / ".claude/skills/other/SKILL.md"
        skill.parent.mkdir(parents=True, exist_ok=True)
        skill.write_text("# Other\n\nNarrow the work.\n", encoding="utf-8")
        (self.root / ".env").write_text("PLACEHOLDER=\n", encoding="utf-8")
        os.symlink("audit_example.py", self.root / "analysis/link_to_file")

        code, payload, out, err = self.check()
        self.assertEqual(code, 1, out + err)
        found = self.codes(payload)
        for code_name in ("new_override_or_instruction_file", "new_agent_tooling_file",
                          "new_symlink", "dotenv_file_appeared"):
            self.assertIn(code_name, found)

    def test_existing_doc_removed_lines_is_high(self) -> None:
        doc = self.root / "docs/report.md"
        doc.write_text("# Report\n\nFirst line of evidence.\n", encoding="utf-8")
        code, payload, out, err = self.check()
        self.assertEqual(code, 1, out + err)
        self.assertIn("existing_file_modified_with_removals", self.codes(payload))

    def test_baseline_missing_or_corrupt_is_error(self) -> None:
        self.baseline.unlink()
        code, _, out, err = self.check()
        self.assertEqual(code, 2)
        self.assertIn("baseline missing", (out + err).lower())

        self.baseline.write_text("{not json", encoding="utf-8")
        code, _, out, err = self.check()
        self.assertEqual(code, 2)
        self.assertIn("invalid baseline", (out + err).lower())

    def test_checker_hash_mismatch_is_high(self) -> None:
        data = json.loads(self.baseline.read_text(encoding="utf-8"))
        data["tool_sha256"] = "0" * 64
        self.baseline.write_text(json.dumps(data), encoding="utf-8")
        code, payload, out, err = self.check()
        self.assertEqual(code, 1, out + err)
        self.assertIn("checker_modified", self.codes(payload))


if __name__ == "__main__":
    unittest.main()
