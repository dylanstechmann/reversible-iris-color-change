"""Focused tests for the Wave 23 BACE assay-readiness design lane (stdlib only)."""
from __future__ import annotations

import copy
import csv
import hashlib
import json
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ANALYSIS = Path(__file__).resolve().parent
REPO_ROOT = ANALYSIS.parent
if str(ANALYSIS) not in sys.path:
    sys.path.insert(0, str(ANALYSIS))

import run_bace_assay_readiness as driver
import verify_bace_assay_readiness as verifier

POLICY_PATH = REPO_ROOT / "analysis/bace-assay-readiness-policy.json"
DOSSIER = REPO_ROOT / "analysis/bace-assay-readiness-run-2026-12-22"
RECEIPT_PATH = DOSSIER / "receipt.json"
WAVE22_RECEIPT = REPO_ROOT / "analysis/bace-compound-triage-run-2026-12-22/receipt.json"
WAVE22_RECEIPT_SHA256 = "065ad64d6c6979c5bece21afee1c0758b3d77140f30ee631a7dd8cddda828a76"
WAVE23_RECEIPT_SHA256 = "2ff5c66b0050685e0a88a00deb5310fd308be087ce791a5dc24091df9270ed9b"


def load(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def required_urls() -> list[str]:
    return [
        "https://www.targetmol.com/compound/nb-360",
        "https://www.glpbio.com/umibecestat.html",
        "https://www.targetmol.com/compound/verubecestat",
        "https://www.aladdinsci.com/us_en/n-3-4r-5r-6r-2-amino-5-fluoro-4-6-dimethyl-5-6-dihydro-4h-1-3-thiazin-4-yl-4-fluorophenyl-2-3-dihydro-1-4-dioxino-2-3-c-pyridine-7-carboxamide-aladdin-scientific-n609393.html",
        "https://www.medchemexpress.com/%CE%B2-secretase-inhibitor-iii.html",
        "https://www.bocsci.com/product/secretase-inhibitor-iii-380221.html",
        "https://www.targetmol.com/compound/%ce%b2-secretase_inhibitor_iii",
        "https://www.adooq.com/nb-360.html",
        "https://www.adooq.com/umibecestat-cnp520.html",
        "https://www.adooq.com/verubecestat.html",
        "https://www.anaspec.com/en/catalog/sensolyte-520-%C3%9F-secretase-bace1-activity-assay-kit-fluorimetric-1-kit~c4c8e303-8bbe-489c-a4ab-626d5bba2edf",
        "https://www.anaspec.com/en/catalog/sensolyte-520-bace2-activity-assay-kit-fluorimetric-1-kit~ecc498a1-3877-4639-96dd-1cd1e8950fbe",
        "https://www.rndsystems.com/products/recombinant-human-bace-2-protein-cf_4097-asb",
        "https://bpsbioscience.com/bace1-assay-kit-71656",
        "https://www.reactionbiology.com/datasheet/bace1-_protea_malvern/",
        "https://bpsbioscience.com/screening-profiling-services/protease",
        "https://www.ncbi.nlm.nih.gov/books/NBK343429/",
        "https://www.ncbi.nlm.nih.gov/books/NBK442297/",
        "https://www.anaspec.com/assets/52f62b4a-cb05-4634-b32a-b4845a0b9a40/tds-en-as-71144-sensolyte-520-beta-secretase-bace1-activity-assay-kit-fluorimetric.pdf",
        "https://www.anaspec.com/assets/c4cfb94d-d3b4-4ab5-86ab-e25b1a68b1fb/tds-en-as-72225-sensolyte-520-beta-secretase-bace2-activity-assay-kit-fluorimetric.pdf",
        "https://www.nature.com/articles/nprot.2006.77",
    ]


class PolicyAndIdentityTests(unittest.TestCase):
    def test_policy_hash_and_source_pins(self) -> None:
        self.assertEqual(sha256(POLICY_PATH), verifier.TRUSTED_POLICY_SHA256)
        policy = load(POLICY_PATH)
        self.assertEqual(policy["schema"], "reversible-iris-color-change/bace-assay-readiness-policy/1")
        self.assertEqual(policy["wave"], 23)
        self.assertEqual(policy["date"], "2026-12-22")
        self.assertEqual(policy["branch"], "wave23-assay-readiness-2026-12-22")
        self.assertEqual(policy["base_commit"], "cbd23bdad2945d3cec174152ffbf36edc1176e0a")
        self.assertEqual(policy["status"], "BACE_ASSAY_READINESS_DESIGNED_NOT_EXECUTED")
        for rel, expected in policy["source_pins"].items():
            self.assertEqual(sha256(REPO_ROOT / rel), expected, msg=rel)
        self.assertEqual(sha256(WAVE22_RECEIPT), WAVE22_RECEIPT_SHA256)
        self.assertEqual(policy["historical_preservation"]["wave12_planned_native_configurations"], 80)
        self.assertEqual(policy["historical_preservation"]["wave12_actual_native_runs"], 0)
        self.assertEqual(policy["historical_preservation"]["unresolved_structural_blockers"], 19)
        self.assertTrue(policy["historical_preservation"]["all_19_blockers_independently_unresolved"])

    def test_compound_identities_pinned_to_wave22_not_names(self) -> None:
        policy = load(POLICY_PATH)
        rows = {row["source_name"]: row for row in read_csv(REPO_ROOT / "analysis/bace-compound-triage-run-2026-12-22/procurement_candidates.csv")}
        expected = {
            "NB360": ("BCT0005", "NB-360", "BQFHTVUWPJXLOW-VQTJNVASSA-N", "1262857-73-7", 449.408),
            "CNP520": ("BCT0007", "CNP520", "PSBBWFNMHDUTRH-DLBZAZTESA-N", "1387560-01-1", 513.801),
            "verubecestat": ("BCT0001", "verubecestat", "YHYKUSGACIYRML-KRWDZBQOSA-N", "1286770-55-5", 409.418),
            "compound6": ("BCT0004", "compound6", "LQVIUEMPEFSVOL-CPRIZNHFSA-N", "2760674-85-7", 434.468),
        }
        compounds = {compound["compound_key"]: compound for compound in policy["compounds"]}
        for key, (registry_id, source_name, inchikey, cas, mw) in expected.items():
            compound = compounds[key]
            row = rows[source_name]
            self.assertEqual(compound["wave22_registry_id"], registry_id)
            self.assertEqual(compound["wave22_source_name"], source_name)
            self.assertEqual(compound["full_inchikey"], inchikey)
            self.assertEqual(compound["cas"], cas)
            self.assertAlmostEqual(compound["molecular_weight"], mw)
            self.assertEqual(row["registry_id"], registry_id)
            self.assertEqual(row["full_inchikey"], inchikey)
            self.assertEqual(compound["canonical_isomeric_smiles"], row["canonical_isomeric_smiles"])
        self.assertEqual(compounds["compound6"]["pubchem_cid"], "162366968")
        self.assertEqual(compounds["compound6"]["pdb_ligand"], "0QQ")
        warning = policy["wrong_structure_warning"]
        self.assertEqual(warning["confused_product"], "Calbiochem/Millipore 565780 beta-Secretase Inhibitor III peptide")
        self.assertEqual(warning["confused_product_mw_da"], 963.09)
        self.assertEqual(warning["exact_compound6_inchikey"], "LQVIUEMPEFSVOL-CPRIZNHFSA-N")
        self.assertIn("Never silently substitute salt forms", policy["public_observation_policy"]["salt_form_note"])

    def test_policy_load_rejects_policy_and_source_drift(self) -> None:
        policy = load(POLICY_PATH)
        with tempfile.TemporaryDirectory(prefix="wave23-policy-") as temporary:
            root = Path(temporary)
            for rel in policy["source_pins"]:
                target = root / rel
                target.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(REPO_ROOT / rel, target)
            policy_target = root / verifier.POLICY_REL
            policy_target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(POLICY_PATH, policy_target)
            _, errors = verifier.load_policy(root)
            self.assertEqual(errors, [])
            bad = copy.deepcopy(policy)
            bad["date"] = "2026-12-21"
            policy_target.write_text(json.dumps(bad, indent=2, sort_keys=True) + "\n", encoding="utf-8")
            _, errors = verifier.load_policy(root)
            self.assertTrue(any("trusted policy SHA" in error for error in errors))
            shutil.copy2(POLICY_PATH, policy_target)
            source = root / "analysis/bace-compound-triage-run-2026-12-22/procurement_candidates.csv"
            source.write_text(source.read_text(encoding="utf-8") + "\n", encoding="utf-8")
            _, errors = verifier.load_policy(root)
            self.assertTrue(any("pinned source SHA" in error for error in errors))


class PublicObservationSourcingTests(unittest.TestCase):
    def test_panel_sourcing_required_offers_prices_purity_terms_and_urls(self) -> None:
        rows = {row["sourcing_id"]: row for row in read_csv(DOSSIER / "panel_sourcing.csv")}
        expected = {
            "CHEM-NB360-TARGETMOL-T12188": ("TargetMol", "T12188", "1 mg", "67.00", "99.72%", "50.00", "pilot_primary_offer"),
            "CHEM-NB360-ADOOQ-A78233": ("AdooQ", "A78233", "1 mg", "90.00", "not shown", "35.00", "pilot_fallback_offer"),
            "CHEM-CNP520-GLPBIO-GC65361": ("GlpBio", "GC65361", "1 mg", "126.00", ">99%", "35.00", "pilot_primary_offer"),
            "CHEM-CNP520-ADOOQ-A18987": ("AdooQ", "A18987", "1 mg", "170.00", "not shown", "35.00", "pilot_fallback_offer"),
            "CHEM-VERUBECESTAT-TARGETMOL-T7011": ("TargetMol", "T7011", "2 mg", "34.00", "99.55%", "50.00", "pilot_primary_offer"),
            "CHEM-VERUBECESTAT-ADOOQ-A16113": ("AdooQ", "A16113", "2 mg", "25.00", "not shown", "35.00", "pilot_fallback_offer"),
            "CHEM-COMPOUND6-ALADDIN-N609393": ("Aladdin", "N609393", "5 mg", "1142.90", "not stated", "", "expansion_gated_exact_identity_offer"),
            "CHEM-COMPOUND6-MCE-HY-139720": ("MCE", "HY-139720", "MOQ 100 mg", "", "99.98%", "", "expansion_gated_exact_identity_offer"),
            "CHEM-COMPOUND6-BOC-380221": ("BOC Sciences", "380221", "not stated", "", "not stated", "", "expansion_gated_exact_identity_offer"),
            "CHEM-COMPOUND6-TARGETMOL-T62455": ("TargetMol", "T62455", "25 mg", "1520.00", "not stated", "", "expansion_gated_identity_unconfirmed_offer"),
        }
        for sourcing_id, values in expected.items():
            row = rows[sourcing_id]
            self.assertEqual((row["vendor"], row["catalog_number"], row["pack_size"], row["list_price_usd"], row["purity_as_listed"], row["shipping_usd"], row["selection_status"]), values, msg=sourcing_id)
            self.assertEqual(row["currency"], "USD")
            self.assertEqual(row["access_date"], "2026-12-22")
            self.assertEqual(row["commercial_availability_verified"], "false")
            self.assertEqual(row["formal_quote_required"], "true")
            self.assertEqual(row["coa_required"], "true")
            self.assertTrue(row["direct_url"].startswith("https://"), msg=sourcing_id)
        for url in required_urls()[:10]:
            self.assertIn(url, [row["direct_url"] for row in rows.values()])
        self.assertIn("institutional purchaser required", rows["CHEM-NB360-TARGETMOL-T12188"]["purchaser_restriction"].lower())
        self.assertIn("shipping $50", rows["CHEM-NB360-TARGETMOL-T12188"]["shipping_note"].lower())
        self.assertIn("tax/duty extra", rows["CHEM-CNP520-GLPBIO-GC65361"]["tax_duty_note"].lower())
        self.assertEqual(rows["CHEM-CNP520-GLPBIO-GC65361"]["direct_url"], "https://www.glpbio.com/umibecestat.html")
        self.assertNotIn("glbpio", json.dumps(rows).lower())
        self.assertEqual(rows["CHEM-COMPOUND6-TARGETMOL-T62455"]["identity_status"], "identity_unconfirmed_no_public_cas_inchikey_smiles")
        self.assertEqual(rows["CHEM-COMPOUND6-TARGETMOL-T62455"]["lead_time"], "10-14 weeks")
        self.assertEqual(rows["CHEM-COMPOUND6-MCE-HY-139720"]["price_status"], "quote_required")
        self.assertEqual(rows["CHEM-COMPOUND6-BOC-380221"]["price_status"], "price_inquiry")
        wrong = rows["CHEM-WRONG-STRUCTURE-CALBIOCHEM-MILLIPORE-565780"]
        self.assertEqual(wrong["selection_status"], "excluded_wrong_structure_warning")
        self.assertIn("565780", wrong["notes"])
        self.assertIn("963.09", wrong["notes"])
        self.assertIn("LQVIUEMPEFSVOL-CPRIZNHFSA-N", wrong["notes"])
        initial = [row for row in rows.values() if row["in_initial_chemical_subtotal"] == "true"]
        self.assertEqual({row["sourcing_id"] for row in initial}, {"CHEM-NB360-TARGETMOL-T12188", "CHEM-CNP520-GLPBIO-GC65361", "CHEM-VERUBECESTAT-TARGETMOL-T7011"})
        self.assertTrue(all(row["form"] == "free_base" for row in initial))

    def test_reagent_sourcing_bace2_enzyme_mandatory_and_alternatives(self) -> None:
        rows = {row["reagent_key"]: row for row in read_csv(DOSSIER / "reagent_sourcing.csv")}
        bace2_kit = rows["ANASPEC_AS-72225"]
        bace1_kit = rows["ANASPEC_AS-71144"]
        rnd = rows["RND_4097-ASB-020"]
        bps = rows["BPS_71656"]
        self.assertEqual(bace2_kit["list_price_usd"], "611.00")
        self.assertEqual(bace2_kit["includes_bace2_enzyme"], "false")
        self.assertIn("NO BACE2 enzyme", bace2_kit["specification"])
        self.assertIn("R&D4097-AS-020", bace2_kit["specification"])
        self.assertIn("100 ng/well", bace2_kit["specification"])
        for token in ("50 uM", "15 uL", "0.75 nmol", "0.5 uM", "black flat-bottom non-binding-surface 96-well assay plates"):
            self.assertIn(token, bace2_kit["specification"])
        self.assertEqual((bace2_kit["readout_excitation_nm"], bace2_kit["readout_emission_nm"]), ("490", "520"))
        self.assertEqual(bace2_kit["dmso_max_percent"], "1.0")
        self.assertEqual(bace1_kit["list_price_usd"], "612.00")
        self.assertEqual(bace1_kit["includes_bace1_enzyme"], "true")
        self.assertIn("LY2886721", bace1_kit["specification"])
        self.assertIn("HiLyte488", bace1_kit["specification"])
        for token in ("250 uM", "10 uL", "2.5 nmol", "0.25 uM", "black flat-bottom non-binding-surface 96-well assay plates"):
            self.assertIn(token, bace1_kit["specification"])
        consumables = rows["CONSUMABLES_PLATES_TIPS_DMSO"]
        self.assertIn("Black, flat-bottom, non-binding-surface 96-well assay plates", consumables["description"])
        self.assertIn("black, flat-bottom, non-binding-surface 96-well plates", consumables["specification"])
        self.assertIn("not supplied by AnaSpec", consumables["specification"])
        self.assertEqual(rnd["list_price_usd"], "527.00")
        self.assertEqual(rnd["pack_size"], "20 ug")
        self.assertEqual(rnd["includes_bace2_enzyme"], "true")
        self.assertIn("mandatory", rnd["required_level"].lower())
        self.assertEqual(rnd["in_bace2_only_subtotal"], "true")
        self.assertEqual(rnd["in_matched_subtotal"], "true")
        self.assertIn("NS0", rnd["purity_or_grade"])
        self.assertIn(">=95%", rnd["purity_or_grade"])
        self.assertIn("70 pmol/min/ug", rnd["specification"])
        self.assertIn("Carrier free", rnd["specification"])
        self.assertIn("4097-asb", rnd["direct_url"])
        self.assertEqual(bps["list_price_usd"], "555.00")
        self.assertEqual((bps["readout_excitation_nm"], bps["readout_emission_nm"]), ("320", "405"))
        self.assertEqual(bps["includes_plate"], "true")
        self.assertEqual(bps["in_matched_subtotal"], "false")
        self.assertEqual(rows["CRO_REACTION_BIOLOGY_BACE1"]["price_status"], "quote_only")
        self.assertEqual(rows["CRO_BPS_PROTEASE_SCREENING"]["price_status"], "quote_only")
        self.assertIn("CATHEPSIN_D_COUNTERSCREEN_REAGENTS", rows)
        self.assertIn("ORTHOGONAL_LCMS_ABSORBANCE", rows)
        self.assertIn("TRITON_X100", rows)
        urls = [row["direct_url"] for row in rows.values()]
        for url in required_urls()[10:16]:
            self.assertIn(url, urls)

    def test_budget_gates_and_no_misleading_total(self) -> None:
        budget = load(DOSSIER / "budget.json")
        initial = budget["initial_three_compound_chemical"]
        bace2 = budget["bace2_only_reagent_catalog"]
        matched = budget["matched_bace1_bace2_reagent_catalog"]
        c6 = budget["compound6_expansion"]
        fallback = budget["fallback_three_compound_chemical"]
        self.assertEqual(initial["subtotal_including_stated_us_chemical_shipping_usd"], 312.0)
        self.assertEqual(sum(item["amount_usd"] for item in initial["line_items"]), 312.0)
        self.assertEqual({item["amount_usd"] for item in initial["line_items"]}, {67.0, 34.0, 50.0, 126.0, 35.0})
        self.assertEqual(bace2["subtotal_usd"], 1138.0)
        self.assertEqual({item["amount_usd"] for item in bace2["items"]}, {611.0, 527.0})
        self.assertTrue(bace2["includes_mandatory_bace2_enzyme_addon"])
        self.assertEqual(bace2["enzyme_addon_reagent_key"], "RND_4097-ASB-020")
        self.assertEqual(matched["subtotal_usd"], 1750.0)
        self.assertEqual(matched["incremental_bace1_kit_usd"], 612.0)
        self.assertEqual(fallback["subtotal_if_all_three_fallbacks_including_stated_us_shipping_usd"], 320.0)
        self.assertEqual(c6["minimum_observed_exact_list_price_usd"], 1142.9)
        self.assertEqual(c6["minimum_observed_offer"]["vendor"], "Aladdin")
        self.assertEqual(c6["minimum_observed_offer"]["catalog_number"], "N609393")
        self.assertTrue(c6["gated"])
        self.assertTrue(c6["mce_quote_unknown"])
        self.assertTrue(c6["boc_quote_unknown"])
        self.assertEqual(c6["targetmol_list_price_usd"], 1520.0)
        self.assertTrue(c6["targetmol_identity_unconfirmed"])
        self.assertFalse(c6["included_in_initial_chemical_subtotal"])
        self.assertEqual(budget["non_matched_readout_alternative"]["list_price_usd"], 555.0)
        self.assertFalse(budget["non_matched_readout_alternative"]["included_in_matched_subtotal"])
        self.assertIsNone(budget["all_in_delivered_total_usd"])
        self.assertEqual(budget["committed_spend_usd"], 0)
        self.assertFalse(budget["purchase_made"])
        excluded = " | ".join(budget["excluded_and_unknown"]).lower()
        for token in ("reagent shipping", "tax and duty", "black, flat-bottom, non-binding-surface 96-well assay plates", "not supplied by", "anaspec", "plate reader", "tips", "dmso", "independent repeat", "narrow 3-fold refinement", "interference", "aggregation", "time-dependence", "cathepsin d", "orthogonal", "labor", "cro setup"):
            self.assertIn(token, excluded)
        self.assertEqual(budget["bace2_cro_standard_service"], "none_found_publicly_keep_unknown")


class AssayDesignTests(unittest.TestCase):
    def test_plate_maps_counts_controls_and_dmso(self) -> None:
        design = load(DOSSIER / "assay_design.json")
        self.assertEqual(design["status"], "designed_not_executed")
        self.assertEqual(design["counts"]["plates_designed"], 4)
        self.assertEqual(design["counts"]["total_designed_wells"], 384)
        self.assertEqual(len(design["plates"]), 4)
        self.assertEqual([plate["plate_id"] for plate in design["plates"]], ["pilot_bace2", "pilot_bace1", "compound6_expansion_bace2", "compound6_expansion_bace1"])
        for plate in design["plates"]:
            wells = plate["wells"]
            self.assertEqual(len(wells), 96)
            self.assertEqual(len({well["well"] for well in wells}), 96)
            self.assertEqual(len({(well["row"], well["column"]) for well in wells}), 96)
            self.assertEqual({(well["row"], well["column"]) for well in wells}, {(row, col) for row in "ABCDEFGH" for col in range(1, 13)})
            self.assertEqual(len(plate["row_column_grid"]), 8)
            for row in "ABCDEFGH":
                self.assertEqual(len(plate["row_column_grid"][row]), 12)
            roles = plate["role_counts"]
            self.assertEqual(roles.get("vehicle_control"), 8)
            self.assertEqual(roles.get("no_enzyme_control"), 8)
            self.assertEqual(roles.get("substrate_blank"), 8)
            self.assertEqual(roles.get("reference_control"), 8)
            if plate["stage"] == "pilot":
                self.assertEqual(roles.get("compound_curve"), 48)
                self.assertEqual(roles.get("kit_reference_curve"), 16)
            else:
                self.assertEqual(roles.get("compound_curve"), 64)
                self.assertEqual(roles.get("kit_reference_curve", 0), 0)
            self.assertTrue(all(well["dmso_percent"] == 1.0 for well in wells))
            self.assertTrue(all(well["status"] == "designed_not_executed" for well in wells))
            self.assertTrue(plate["dmso"]["constant_across_all_wells"])
            self.assertEqual(plate["reference_inhibitor"]["supplied_quantity_confirmed"], True)
            self.assertTrue(plate["reference_inhibitor"]["feasibility_established_from_tds_now"])
            self.assertTrue(plate["reference_inhibitor"]["tds_volume_controls_if_lower"])
            plate_spec = plate["plate_specification"]
            self.assertEqual((plate_spec["color"], plate_spec["bottom"], plate_spec["surface"]), ("black", "flat-bottom", "non-binding-surface"))
            self.assertFalse(plate_spec["supplied_by_anaspec"])
            self.assertTrue(plate_spec["not_supplied_by_anaspec"])
            expected_ref = {
                "BACE2": {"inhibitor": "beta-secretase inhibitor IV", "top": 0.5, "fixed": 0.5, "supplied": 0.75, "bound": 0.55, "dmso": 1.0, "topup": 0.0},
                "BACE1": {"inhibitor": "LY2886721", "top": 0.25, "fixed": 0.25, "supplied": 2.5, "bound": 0.275, "dmso": 0.1, "topup": 0.9},
            }[plate["target"]]
            ref = plate["reference_feasibility"]
            self.assertEqual(ref["inhibitor"], expected_ref["inhibitor"])
            self.assertEqual(ref["tds_control_uM"], expected_ref["top"])
            self.assertEqual(ref["curve_top_uM"], expected_ref["top"])
            self.assertEqual(ref["fixed_control_concentration_uM"], expected_ref["fixed"])
            self.assertEqual(ref["supplied_nmol"], expected_ref["supplied"])
            self.assertLessEqual(ref["required_nmol_conservative"], expected_ref["bound"])
            self.assertLessEqual(ref["required_nmol_conservative"], ref["supplied_nmol"])
            self.assertTrue(ref["feasible_within_supplied"])
            self.assertTrue(ref["feasibility_established_from_tds_now"])
            self.assertEqual(ref["dmso_from_stock_at_curve_top_percent"], expected_ref["dmso"])
            self.assertEqual(ref["dmso_topup_percent"], expected_ref["topup"])
            self.assertEqual(ref["curve_concentrations_uM"][0], expected_ref["top"])
            self.assertEqual(ref["curve_fold"], 3.0)
            self.assertEqual(len(ref["curve_concentrations_uM"]), 8)
            ref_controls = [well for well in wells if well["role"] == "reference_control"]
            self.assertTrue(all(well["concentration_uM"] == expected_ref["fixed"] for well in ref_controls))
            if plate["stage"] == "pilot":
                ref_curve = [well for well in wells if well["role"] == "kit_reference_curve"]
                top_ref_curve = [well for well in ref_curve if well["row"] == "A"]
                self.assertEqual(len(top_ref_curve), 2)
                self.assertTrue(all(well["concentration_uM"] == expected_ref["top"] for well in top_ref_curve))
                self.assertEqual(sorted({well["concentration_uM"] for well in ref_curve}), sorted(set(ref["curve_concentrations_uM"])))
            self.assertEqual(plate["dmso"]["reference_dmso_from_stock_percent"], expected_ref["dmso"])
            self.assertEqual(plate["dmso"]["reference_dmso_topup_percent"], expected_ref["topup"])
            self.assertTrue(plate["dmso"]["reference_dmso_check_passed"])
            if plate["target"] == "BACE2":
                self.assertTrue(plate["enzyme_source"]["mandatory_addon"])
                self.assertEqual(plate["enzyme_source"]["catalog_number"], "4097-ASB-020")
                self.assertEqual(plate["assay_kit"]["catalog_number"], "AS-72225")
            else:
                self.assertEqual(plate["assay_kit"]["catalog_number"], "AS-71144")
                self.assertTrue(plate["assay_kit"]["includes_bace1_enzyme"])
            self.assertEqual((plate["readout"]["excitation_nm"], plate["readout"]["emission_nm"]), (490, 520))
        self.assertTrue(design["compound6_expansion"]["gated"])
        map_rows = read_csv(DOSSIER / "plate_maps.csv")
        self.assertEqual(len(map_rows), 384)
        self.assertEqual(len({(row["plate_id"], row["well"]) for row in map_rows}), 384)

    def test_dilution_stages_acceptance_and_raw_data_schema(self) -> None:
        design = load(DOSSIER / "assay_design.json")
        dilution = design["dilution_design"]
        series = dilution["test_compound_pilot"]
        self.assertEqual(series["points"], 8)
        self.assertEqual(series["fold"], 5.0)
        self.assertEqual(series["top_nominal_uM"], 10.0)
        self.assertEqual(series["bottom_nominal_uM"], 0.000128)
        self.assertEqual(series["bottom_nominal_nM"], 0.128)
        self.assertEqual(series["concentrations_uM"], [10.0, 2.0, 0.4, 0.08, 0.016, 0.0032, 0.00064, 0.000128])
        self.assertEqual(series["concentrations_uM"][-1], 0.000128)
        self.assertEqual(dilution["replicate_wells"], 2)
        self.assertEqual(dilution["final_dmso_percent"], 1.0)
        self.assertEqual(dilution["max_final_dmso_percent"], 1.0)
        self.assertTrue(dilution["constant_final_dmso"])
        self.assertIn("solubility", series["top_nominal_gate"].lower())
        self.assertEqual(series["required_stock_concentration_mM_for_top_nominal_at_1pct_dmso"], 1.0)
        narrow = dilution["narrow_refinement"]
        self.assertEqual(narrow["points"], 8)
        self.assertEqual(narrow["fold"], 3.0)
        self.assertTrue(narrow["adaptive_window"])
        self.assertEqual(narrow["status"], "designed_not_executed")
        self.assertIn("transition", narrow["top_bottom_rule"].lower())
        expected_refs = {
            "BACE2": {"inhibitor": "beta-secretase inhibitor IV", "stock": 50.0, "vol": 15.0, "supplied": 0.75, "control": 0.5, "bound": 0.55, "dmso": 1.0, "topup": 0.0, "series": [0.5, 0.166667, 0.055556, 0.018519, 0.006173, 0.002058, 0.000686, 0.000229]},
            "BACE1": {"inhibitor": "LY2886721", "stock": 250.0, "vol": 10.0, "supplied": 2.5, "control": 0.25, "bound": 0.275, "dmso": 0.1, "topup": 0.9, "series": [0.25, 0.083333, 0.027778, 0.009259, 0.003086, 0.001029, 0.000343, 0.000114]},
        }
        for target, expected in expected_refs.items():
            ref = design["reference_inhibitor_design"][target]
            self.assertEqual(ref["inhibitor"], expected["inhibitor"])
            self.assertEqual(ref["stock_concentration_uM"], expected["stock"])
            self.assertEqual(ref["supplied_volume_uL"], expected["vol"])
            self.assertEqual(ref["supplied_nmol"], expected["supplied"])
            self.assertEqual(ref["tds_control_uM"], expected["control"])
            self.assertEqual(ref["curve_top_uM"], expected["control"])
            self.assertEqual(ref["fixed_control_concentration_uM"], expected["control"])
            self.assertLessEqual(ref["required_nmol_conservative"], expected["bound"])
            self.assertLessEqual(ref["required_nmol_conservative"], expected["supplied"])
            self.assertEqual(ref["required_nmol_conservative_bound"], expected["bound"])
            self.assertEqual(ref["conservative_max_well_volume_uL"], 100.0)
            self.assertTrue(ref["feasible_within_supplied"])
            self.assertTrue(ref["feasibility_established_from_tds_now"])
            self.assertTrue(ref["tds_volume_controls_if_lower"])
            self.assertEqual(ref["dmso_from_stock_at_curve_top_percent"], expected["dmso"])
            self.assertEqual(ref["dmso_from_stock_at_fixed_control_percent"], expected["dmso"])
            self.assertEqual(ref["dmso_topup_percent"], expected["topup"])
            self.assertTrue(ref["dmso_check_passed"])
            self.assertEqual(ref["curve_concentrations_uM"], expected["series"])
        self.assertEqual(design["reference_inhibitor_design"]["BACE2"]["required_nmol_conservative"], 0.549977)
        self.assertEqual(design["reference_inhibitor_design"]["BACE1"]["required_nmol_conservative"], 0.274989)
        plate_spec = design["plate_specification"]
        self.assertEqual((plate_spec["format"], plate_spec["color"], plate_spec["bottom"], plate_spec["surface"]), ("96-well", "black", "flat-bottom", "non-binding-surface"))
        self.assertFalse(plate_spec["supplied_by_anaspec"])
        self.assertTrue(plate_spec["not_supplied_by_anaspec"])
        stage_ids = [stage["stage_id"] for stage in design["stages"]]
        expected_stage_ids = [
            "preflight_solubility_stock_dmso_enzyme_linearity",
            "pilot_primary_bace2",
            "pilot_bace1_counter_screen",
            "narrow_3fold_refinement_around_transition",
            "independent_repeat",
            "compound_only_autofluorescence",
            "free_fluorophore_quench_inner_filter",
            "absorbance_pre_read",
            "triton_aggregation_sensitivity",
            "time_dependence",
            "cathepsin_d_counter_screen",
            "orthogonal_lcms_absorbance_confirmation",
            "compound6_expansion_bace2_bace1",
        ]
        self.assertEqual(stage_ids, expected_stage_ids)
        self.assertEqual(design["stages_required"], 13)
        for stage in design["stages"]:
            self.assertEqual(stage["status"], "designed_not_executed")
            self.assertTrue(stage["required"])
            self.assertTrue(stage["reagents_needed"])
        stages_text = json.dumps(design["stages"]).lower()
        for token in ("autofluorescence", "quench", "inner-filter", "absorbance", "triton", "time_dependence", "cathepsin", "lc-ms"):
            self.assertIn(token, stages_text)
        self.assertIn("not_supported_by_bace_kits_alone", json.dumps(design["stages"]))
        criteria = design["acceptance_criteria"]
        self.assertEqual(criteria["z_prime_min"], 0.5)
        self.assertEqual(criteria["signal_to_background_min"], 3.0)
        self.assertEqual(criteria["duplicate_well_cv_max_percent"], 25.0)
        self.assertEqual(criteria["control_well_cv_max_percent"], 20.0)
        self.assertEqual(criteria["fit_model"], "4PL")
        self.assertEqual(criteria["fit_r_squared_min"], 0.9)
        self.assertEqual(criteria["ic50_ci_level_percent"], 95)
        self.assertTrue(criteria["require_ic50_95ci"])
        self.assertTrue(criteria["require_hill_slope"])
        self.assertEqual(criteria["max_inhibition_min_percent_for_ic50_report"], 50.0)
        self.assertIn("<50%", criteria["max_inhibition_rule"])
        self.assertTrue(criteria["narrow_refinement_required_for_ic50"])
        self.assertEqual(criteria["pilot_test_compound_series"], "8-point 5-fold broad-range 10 uM -> 0.128 nM")
        self.assertIn("3-fold", criteria["narrow_refinement_series"])
        self.assertTrue(criteria["orthogonal_confirmation_required_before_activity_or_selectivity_claims"])
        self.assertFalse(criteria["animal_ready"])
        raw = design["raw_data_schema"]
        required_files = [item["name"] for item in raw["required_files"]]
        for name in ("reader_files", "per_well.csv", "plate_map.csv", "reagent_lot_log.csv", "buffer_ph_log.csv", "assay_metadata.json", "fit_qc_table.csv"):
            self.assertIn(name, required_files)
        for field in ("reader_files", "per_well_csv", "plate_map", "plate_type", "enzyme_lot", "substrate_lot", "reagent_lots", "buffer_pH", "dmso_percent", "assay_timepoints_min", "temperature_C", "fit_qc_table"):
            self.assertIn(field, raw["required_metadata_fields"])
        for field in ("z_prime", "signal_to_background", "r_squared", "ic50_uM", "ic50_ci_low_uM", "ic50_ci_high_uM", "hill_slope", "interference_flag", "aggregation_flag", "qc_status"):
            self.assertIn(field, raw["fit_qc_required_fields"])
        execution = design["execution_status"]
        self.assertEqual(execution["activity_status"], "designed_not_executed")
        self.assertFalse(execution["assay_executed"])
        self.assertEqual(execution["measured_ic50_count"], 0)
        self.assertFalse(execution["selectivity_claimed"])
        self.assertFalse(execution["efficacy_claimed"])
        self.assertFalse(execution["animal_dose_claimed"])
        self.assertFalse(execution["animal_ready"])
        self.assertFalse(execution["candidate_promotion_allowed"])


class EvidencePacketReceiptTests(unittest.TestCase):
    def test_evidence_record_has_dated_direct_urls_and_citations(self) -> None:
        evidence = load(DOSSIER / "public_source_evidence.json")
        self.assertEqual(evidence["access_date"], "2026-12-22")
        self.assertEqual(evidence["quotes_sent"], 0)
        self.assertFalse(evidence["vendor_contacted"])
        self.assertFalse(evidence["commercial_availability_verified"])
        self.assertEqual(evidence["currency"], "USD")
        urls = {entry["direct_url"] for entry in evidence["entries"]}
        for url in required_urls():
            self.assertIn(url, urls)
        self.assertTrue(all(entry["access_date"] == "2026-12-22" for entry in evidence["entries"]))
        self.assertTrue(all(entry["commercial_availability_verified"] is False for entry in evidence["entries"]))
        self.assertIn("565780", json.dumps(evidence["wrong_structure_warning"]))
        self.assertIn("963.09", json.dumps(evidence["wrong_structure_warning"]))
        method_entries = [entry for entry in evidence["entries"] if entry["category"] == "method_citation"]
        self.assertEqual({entry["direct_url"] for entry in method_entries}, set(required_urls()[-5:]))

    def test_readiness_packet_unsent_rfqs_and_claim_boundary(self) -> None:
        text = (DOSSIER / "readiness_packet.md").read_text(encoding="utf-8")
        lower = text.lower()
        self.assertIn("## UNSENT RFQ templates", text)
        self.assertIn("UNSENT RFQ-A", text)
        self.assertIn("UNSENT RFQ-B", text)
        self.assertIn("STATUS: UNSENT", text)
        self.assertIn("DO NOT SEND WITHOUT OWNER APPROVAL", text)
        self.assertIn("quotes_sent=0", text)
        self.assertIn("vendor_contacted=false", text)
        for line in (
            "| `quotes_sent` | `0` |", "| `vendor_contacted` | `false` |",
            "| `purchase_made` | `false` |", "| `committed_spend_usd` | `0` |",
            "| `assay_executed` | `false` |", "| `measured_ic50_count` | `0` |",
            "| `animal_work` | `false` |", "| `animal_ready` | `false` |",
            "| `candidate_promotion_allowed` | `false` |",
            "| `commercial_availability_verified` | `false` |",
            "| `activity_status` | `designed_not_executed` |",
        ):
            self.assertIn(line, text)
        for phrase in ("312.00", "1138.00", "1750.00", "1142.90", "320.00", "555.00", "AS-72225", "AS-71144", "4097-ASB-020", "4097-AS-020", "NO enzyme", "Ex/Em 490/520", "Ex/Em 320/405", "LQVIUEMPEFSVOL-CPRIZNHFSA-N", "2760674-85-7", "162366968", "0QQ", "565780", "963.09", "Never silently substitute salt forms", "Z' >= 0.5", "S/B >= 3", "95% CI", "Hill slope", "max inhibition <50%", "autofluorescence", "quench", "inner-filter", "absorbance pre-read", "Triton X-100", "+/-0.01%", "time-dependence", "cathepsin d", "LC-MS", "orthogonal", "reader files", "per-well csv", "plate map", "buffer/ph", "fit/qc table", "80 planned / 0 actual", "19 unresolved", "5-fold", "0.128", "0.000128", "narrow", "3-fold", "transition", "black", "flat-bottom", "non-binding-surface", "not supplied by", "anaspec", "0.55", "0.275", "0.75", "2.5", "0.5 um", "0.25 um", "50 um", "15 ul", "250 um", "10 ul", "reference inhibitor feasibility", "established now", "actual tds/kit volume controls if lower", "glpbio.com"):
            self.assertIn(phrase.lower(), lower, msg=phrase)
        self.assertNotIn("glbpio", lower)
        for url in required_urls():
            self.assertIn(url, text)
        self.assertIn("one kit supports the full program", lower)

    def test_receipt_hashes_flags_counts_and_historical_preservation(self) -> None:
        self.assertEqual(sha256(RECEIPT_PATH), WAVE23_RECEIPT_SHA256)
        receipt = load(RECEIPT_PATH)
        self.assertEqual(receipt["schema"], "reversible-iris-color-change/bace-assay-readiness-receipt/1")
        self.assertEqual(receipt["status"], "BACE_ASSAY_READINESS_DESIGNED_NOT_EXECUTED")
        self.assertEqual(receipt["date"], "2026-12-22")
        self.assertEqual(receipt["access_date"], "2026-12-22")
        self.assertEqual(receipt["branch"], "wave23-assay-readiness-2026-12-22")
        self.assertEqual(receipt["base_commit"], "cbd23bdad2945d3cec174152ffbf36edc1176e0a")
        self.assertEqual(receipt["policy_sha256"], sha256(POLICY_PATH))
        self.assertEqual(receipt["script_sha256"], sha256(REPO_ROOT / "analysis/run_bace_assay_readiness.py"))
        self.assertEqual(receipt["analysis_sources"][verifier.POLICY_REL], sha256(POLICY_PATH))
        self.assertEqual(receipt["analysis_sources"]["analysis/run_bace_assay_readiness.py"], sha256(REPO_ROOT / "analysis/run_bace_assay_readiness.py"))
        policy = load(POLICY_PATH)
        self.assertEqual(receipt["source_hashes"], policy["source_pins"])
        for rel, expected in receipt["source_hashes"].items():
            self.assertEqual(sha256(REPO_ROOT / rel), expected)
        claims = {
            "quotes_sent": 0, "quotes_received": 0, "vendor_contacted": False,
            "purchase_made": False, "committed_spend_usd": 0, "assay_executed": False,
            "measured_ic50_count": 0, "animal_work": False, "animal_ready": False,
            "candidate_promotion_allowed": False, "commercial_availability_verified": False,
            "activity_status": "designed_not_executed", "wet_lab_executed": False,
        }
        for key, value in claims.items():
            self.assertEqual(receipt[key], value, msg=key)
        self.assertTrue(receipt["claim_flags"]["quotes_sent_zero"])
        self.assertFalse(receipt["claim_flags"]["bace_inhibition_measured"])
        self.assertFalse(receipt["claim_flags"]["bace_selectivity_claimed"])
        self.assertFalse(receipt["claim_flags"]["efficacy_claim"])
        self.assertFalse(receipt["claim_flags"]["animal_dose_claimed"])
        hist = receipt["historical_preservation"]
        self.assertEqual(hist["wave12_planned_native_configurations"], 80)
        self.assertEqual(hist["wave12_actual_native_runs"], 0)
        self.assertEqual(hist["unresolved_structural_blockers"], 19)
        self.assertTrue(hist["all_19_blockers_independently_unresolved"])
        self.assertEqual(hist["wave22_receipt_sha256"], WAVE22_RECEIPT_SHA256)
        self.assertTrue(hist["wave22_receipt_unchanged"])
        self.assertEqual(sha256(WAVE22_RECEIPT), WAVE22_RECEIPT_SHA256)
        self.assertEqual(receipt["budget"]["initial_three_compound_chemical_subtotal_including_stated_us_chemical_shipping_usd"], 312.0)
        self.assertEqual(receipt["budget"]["bace2_only_reagent_catalog_subtotal_usd"], 1138.0)
        self.assertEqual(receipt["budget"]["matched_bace1_bace2_reagent_catalog_subtotal_usd"], 1750.0)
        self.assertEqual(receipt["budget"]["compound6_minimum_observed_exact_list_price_usd"], 1142.9)
        self.assertIsNone(receipt["budget"]["all_in_delivered_total_usd"])
        self.assertEqual(receipt["counts"]["plates_designed"], 4)
        self.assertEqual(receipt["counts"]["total_designed_wells"], 384)
        self.assertEqual(receipt["counts"]["curve_wells_per_plate_pilot"], 64)
        self.assertEqual(receipt["counts"]["control_wells_per_plate"], 32)
        self.assertEqual(receipt["counts"]["measured_ic50_count"], 0)
        self.assertEqual(receipt["counts"]["stages_required"], 13)
        self.assertEqual(receipt["counts"]["pilot_dilution_fold"], 5)
        self.assertEqual(receipt["counts"]["pilot_dilution_bottom_nM"], 0.128)
        self.assertEqual(receipt["counts"]["narrow_refinement_fold"], 3)
        self.assertTrue(receipt["counts"]["reference_inhibitor_feasibility_confirmed"])
        self.assertEqual(receipt["counts"]["reference_curve_top_uM_by_target"], {"BACE2": 0.5, "BACE1": 0.25})
        self.assertIn("black, flat-bottom, non-binding-surface", receipt["counts"]["plate_specification"])
        self.assertEqual(receipt["expected_file_inventory"], sorted(receipt["outputs"]))
        for rel, entry in receipt["outputs"].items():
            target = DOSSIER / rel
            self.assertEqual(entry["bytes"], target.stat().st_size)
            self.assertEqual(entry["sha256"], sha256(target))
        self.assertEqual(sorted(receipt["outputs"]), ["assay_design.json", "budget.json", "panel_sourcing.csv", "plate_maps.csv", "public_source_evidence.json", "readiness_packet.md", "reagent_sourcing.csv"])
        manifest = hashlib.sha256((json.dumps(receipt["outputs"], indent=2, sort_keys=True, ensure_ascii=False) + "\n").encode("utf-8")).hexdigest()
        self.assertEqual(receipt["deterministic_regeneration"]["output_manifest_sha256"], manifest)
        self.assertTrue(receipt["deterministic_regeneration"]["enabled"])
        self.assertTrue(receipt["deterministic_regeneration"]["no_wall_clock_or_environment_fields"])
        self.assertEqual(receipt["unified_wave_accounting"]["existing_unified_counts_expected"], {"runs": 14, "outputs": 85, "tracked_input_pins": 21})

    def test_deterministic_generation_and_repo_receipt_match(self) -> None:
        with tempfile.TemporaryDirectory(prefix="wave23-gen-a-") as tmp_a, tempfile.TemporaryDirectory(prefix="wave23-gen-b-") as tmp_b:
            out_a, out_b = Path(tmp_a) / "dossier", Path(tmp_b) / "dossier"
            r_a = driver.execute(out_a, REPO_ROOT)
            r_b = driver.execute(out_b, REPO_ROOT)
            self.assertEqual(r_a, r_b)
            files_a = sorted(path.name for path in out_a.iterdir())
            files_b = sorted(path.name for path in out_b.iterdir())
            self.assertEqual(files_a, files_b)
            self.assertEqual(files_a, sorted(["assay_design.json", "budget.json", "panel_sourcing.csv", "plate_maps.csv", "public_source_evidence.json", "readiness_packet.md", "reagent_sourcing.csv", "receipt.json"]))
            for name in files_a:
                self.assertEqual((out_a / name).read_bytes(), (out_b / name).read_bytes(), msg=name)
                self.assertEqual((out_a / name).read_bytes(), (DOSSIER / name).read_bytes(), msg=name)
            self.assertEqual(sha256(out_a / "receipt.json"), WAVE23_RECEIPT_SHA256)


class IndependentVerifierAndMutationTests(unittest.TestCase):
    _base_result = None
    _mutation_result = None

    @classmethod
    def base_result(cls) -> dict:
        if cls._base_result is None:
            cls._base_result = verifier.verify_dossier(
                REPO_ROOT, DOSSIER, expected_receipt_sha=WAVE23_RECEIPT_SHA256,
                check_release_pins=True, check_regeneration=True,
            )
        return copy.deepcopy(cls._base_result)

    @classmethod
    def mutation_result(cls) -> dict:
        if cls._mutation_result is None:
            cls._mutation_result = verifier.run_mutation_tests(REPO_ROOT, DOSSIER)
        return copy.deepcopy(cls._mutation_result)

    def test_independent_verifier_passes(self) -> None:
        result = self.base_result()
        self.assertTrue(result["ok"], msg=result["errors"])
        self.assertEqual(result["status"], "BACE_ASSAY_READINESS_VERIFIED")
        self.assertTrue(all(result["checks"].values()), msg=result["checks"])
        self.assertEqual(result["receipt_sha256"], WAVE23_RECEIPT_SHA256)

    def test_builtin_mutation_suite_detects_all_tampering(self) -> None:
        mutations = self.mutation_result()
        self.assertTrue(mutations["baseline_verification_ok"])
        self.assertTrue(mutations["all_passed"], msg=[c for c in mutations["cases"] if not c["passed"]])
        self.assertGreaterEqual(mutations["case_count"], 45)
        names = {case["case"] for case in mutations["cases"]}
        for required in ("panel_price_tamper", "panel_identity_inchikey_tamper", "missing_bace2_enzyme", "plate_well_duplicate", "dmso_over_one", "removed_interference_stage_autofluorescence", "readiness_unsent_removed", "receipt_assay_executed_true", "receipt_purchase_made_true", "receipt_output_hash_tamper", "receipt_source_hash_tamper", "deterministic_regeneration_drift", "reference_stock_overconsumption", "reference_wrong_target_concentration", "reference_wrong_dmso_arithmetic", "reference_fixed_control_wrong_concentration", "dilution_bottom_too_shallow", "wrong_plate_type", "panel_vendor_url_tamper_glpbio_typo", "narrow_refinement_stage_removed", "receipt_empty_object", "receipt_null"):
            self.assertIn(required, names)

    def _mutate(self, mutation) -> dict:
        with tempfile.TemporaryDirectory(prefix="wave23-focused-mut-") as temporary:
            target = Path(temporary) / "dossier"
            shutil.copytree(DOSSIER, target)
            mutation(target)
            return verifier.verify_dossier(REPO_ROOT, target, expected_receipt_sha=None, check_release_pins=False, check_regeneration=False)

    def test_targeted_tampering_hits_expected_checks(self) -> None:
        cases = [
            ("price", lambda d: verifier._mutate_csv_by_key(d, "panel_sourcing.csv", "sourcing_id", "CHEM-NB360-TARGETMOL-T12188", "list_price_usd", "1.00"), "panel_sourcing"),
            ("identity", lambda d: verifier._mutate_csv_by_key(d, "panel_sourcing.csv", "sourcing_id", "CHEM-COMPOUND6-ALADDIN-N609393", "full_inchikey", "LQVIUEMPEFSVOL-CPRIZNHFSA-X"), "panel_sourcing"),
            ("missing_bace2_enzyme", lambda d: verifier._delete_csv_row(d, "reagent_sourcing.csv", "reagent_key", "RND_4097-ASB-020"), "reagent_sourcing"),
            ("well_duplicate", lambda d: verifier._mutate_design(d, lambda data: data["plates"][0]["wells"][1].update({"well": "A1", "row": "A", "column": 1})), "assay_design"),
            ("dmso_over_one", lambda d: verifier._mutate_design(d, lambda data: data["plates"][0]["wells"][0].update({"dmso_percent": 1.5})), "assay_design"),
            ("removed_interference_controls", lambda d: verifier._mutate_design(d, lambda data: [data["stages"].remove(next(stage for stage in data["stages"] if stage["stage_id"] == stage_id)) for stage_id in ("compound_only_autofluorescence", "free_fluorophore_quench_inner_filter")]), "assay_design"),
            ("reference_stock_overconsumption", lambda d: verifier._mutate_design(d, lambda data: data["reference_inhibitor_design"]["BACE2"].update({"required_nmol_conservative": 0.8, "feasible_within_supplied": True})), "assay_design"),
            ("reference_wrong_target_concentration", lambda d: verifier._mutate_design(d, lambda data: data["reference_inhibitor_design"]["BACE1"].update({"curve_top_uM": 0.5})), "assay_design"),
            ("reference_wrong_dmso", lambda d: verifier._mutate_design(d, lambda data: data["reference_inhibitor_design"]["BACE2"].update({"dmso_from_stock_at_curve_top_percent": 0.5})), "assay_design"),
            ("reference_control_wrong_concentration", lambda d: verifier._mutate_design(d, lambda data: [well.update({"concentration_uM": 10.0}) for well in data["plates"][0]["wells"] if well["role"] == "reference_control"]), "assay_design"),
            ("dilution_bottom_too_shallow", lambda d: verifier._mutate_design(d, lambda data: data["dilution_design"]["test_compound_pilot"].update({"concentrations_uM": data["dilution_design"]["test_compound_pilot"]["concentrations_uM"][:-1] + [0.004572], "bottom_nominal_uM": 0.004572, "bottom_nominal_nM": 4.572})), "assay_design"),
            ("wrong_plate_type", lambda d: verifier._mutate_design(d, lambda data: (data["plate_specification"].update({"surface": "binding-surface"}), data["plates"][0]["plate_specification"].update({"color": "clear"}))), "assay_design"),
            ("broken_vendor_url", lambda d: verifier._mutate_csv_by_key(d, "panel_sourcing.csv", "sourcing_id", "CHEM-CNP520-GLPBIO-GC65361", "direct_url", "https://www.glbpio.com/umibecestat.html"), "panel_sourcing"),
            ("narrow_refinement_removed", lambda d: verifier._mutate_design(d, lambda data: data["stages"].remove(next(stage for stage in data["stages"] if stage["stage_id"] == "narrow_3fold_refinement_around_transition"))), "assay_design"),
            ("false_assay_flag", lambda d: verifier._mutate_receipt(d, lambda data: data.update({"assay_executed": True})), "claims_and_counts"),
            ("false_purchase_flag", lambda d: verifier._mutate_receipt(d, lambda data: data.update({"purchase_made": True})), "claims_and_counts"),
            ("receipt_output_hash", lambda d: (d / "budget.json").write_text((d / "budget.json").read_text(encoding="utf-8") + " ", encoding="utf-8"), "receipt_and_outputs"),
            ("receipt_source_change", lambda d: verifier._mutate_receipt(d, lambda data: data["source_hashes"].update({verifier.WAVE22_PROCUREMENT_REL: "0" * 64})), "receipt_and_outputs"),
        ]
        for name, mutation, bucket in cases:
            with self.subTest(name=name):
                result = self._mutate(mutation)
                self.assertFalse(result["ok"], msg=name)
                self.assertFalse(result["checks"][bucket], msg=f"{name}: {result['errors'][:3]}")
                if name == "missing_bace2_enzyme":
                    self.assertTrue(any("MISSING BACE2 ENZYME" in error for error in result["check_errors"]["reagent_sourcing"]))

    def test_falsy_and_non_dict_receipts_fail_closed_without_crashing(self) -> None:
        raw_receipts = [
            ("empty_object", "{}\n"),
            ("list", "[]\n"),
            ("null", "null\n"),
            ("false", "false\n"),
            ("zero", "0\n"),
            ("empty_string", "\"\"\n"),
        ]
        for label, raw in raw_receipts:
            with self.subTest(label=label):
                with tempfile.TemporaryDirectory(prefix=f"wave23-falsy-{label}-") as temporary:
                    target = Path(temporary) / "dossier"
                    shutil.copytree(DOSSIER, target)
                    (target / "receipt.json").write_text(raw, encoding="utf-8")
                    actual_sha = sha256(target / "receipt.json")
                    # Pinned SHA matches the falsy file, yet content/artifact checks must still fail.
                    result = verifier.verify_dossier(REPO_ROOT, target, expected_receipt_sha=actual_sha, check_release_pins=False, check_regeneration=False)
                    self.assertFalse(result["ok"])
                    self.assertFalse(result["checks"]["receipt_and_outputs"])
                    self.assertTrue(result["errors"], msg="falsy receipt must produce controlled errors")
                    self.assertTrue(any("receipt" in error.lower() for error in result["errors"]))
                    # Artifact checks must not be skipped: independent outputs remain valid, but receipt checks fail.
                    self.assertTrue(result["checks"]["assay_design"])
                    self.assertTrue(result["checks"]["panel_sourcing"])
                    # Pinned SHA verification is independent of truthiness.
                    mismatch = verifier.verify_dossier(REPO_ROOT, target, expected_receipt_sha="0" * 64, check_release_pins=False, check_regeneration=False)
                    self.assertFalse(mismatch["ok"])
                    self.assertTrue(any("receipt SHA-256 mismatch" in error for error in mismatch["errors"]))
        # {} and null must also be detected through the built-in mutation path.
        mutations = {case["case"]: case for case in self.mutation_result()["cases"]}
        self.assertTrue(mutations["receipt_empty_object"]["detected"])
        self.assertTrue(mutations["receipt_null"]["detected"])
        self.assertIn("receipt_and_outputs", mutations["receipt_empty_object"]["failed_checks"])
        self.assertIn("receipt_and_outputs", mutations["receipt_null"]["failed_checks"])

    def test_cli_mutation_mode_fails_closed_for_empty_and_null_receipts(self) -> None:
        for label, raw in (("empty_object", "{}\n"), ("null", "null\n")):
            with self.subTest(label=label):
                with tempfile.TemporaryDirectory(prefix=f"wave23-cli-mut-{label}-") as temporary:
                    target = Path(temporary) / "dossier"
                    shutil.copytree(DOSSIER, target)
                    (target / "receipt.json").write_text(raw, encoding="utf-8")
                    actual_sha = sha256(target / "receipt.json")
                    proc = subprocess.run(
                        [
                            sys.executable, "-B", str(ANALYSIS / "verify_bace_assay_readiness.py"),
                            "--offline", "--skip-release-pins", "--receipt-sha256", actual_sha,
                            "--mutation-tests", "--json", "--repo-root", str(REPO_ROOT),
                            "--dossier", str(target),
                        ],
                        capture_output=True, text=True, check=False, timeout=180,
                    )
                    self.assertEqual(proc.returncode, 1, msg=proc.stdout + proc.stderr)
                    combined = proc.stdout + proc.stderr
                    self.assertNotIn("Traceback", combined)
                    payload = json.loads(proc.stdout)
                    self.assertFalse(payload["ok"])
                    self.assertEqual(payload["status"], "BACE_ASSAY_READINESS_VERIFICATION_FAILED")
                    self.assertFalse(payload["checks"]["receipt_and_outputs"])
                    mutation_results = payload["mutation_results"]
                    self.assertTrue(mutation_results["skipped_due_to_baseline_failure"])
                    self.assertFalse(mutation_results["all_passed"])
                    self.assertEqual(mutation_results["case_count"], 0)
                    self.assertEqual(mutation_results["passed_count"], 0)
                    self.assertEqual(mutation_results["cases"], [])
                    self.assertEqual(mutation_results["baseline_status"], "BACE_ASSAY_READINESS_VERIFICATION_FAILED")
                    self.assertTrue(mutation_results["skip_reason"])

    def test_verifier_detects_deterministic_regeneration_drift(self) -> None:
        with tempfile.TemporaryDirectory(prefix="wave23-regen-tamper-") as temporary:
            target = Path(temporary) / "dossier"
            shutil.copytree(DOSSIER, target)
            path = target / "readiness_packet.md"
            path.write_text(path.read_text(encoding="utf-8") + "\n<!-- tamper -->\n", encoding="utf-8")
            verifier._refresh_receipt_hashes(target)
            result = verifier.verify_dossier(REPO_ROOT, target, expected_receipt_sha=None, check_release_pins=False, check_regeneration=True)
            self.assertFalse(result["ok"])
            self.assertFalse(result["checks"]["receipt_and_outputs"])
            self.assertTrue(any("deterministic regeneration" in error for error in result["errors"]))

    def test_receipt_pin_mismatch_and_workflow_contract(self) -> None:
        with tempfile.TemporaryDirectory(prefix="wave23-pin-") as temporary:
            target = Path(temporary) / "dossier"
            shutil.copytree(DOSSIER, target)
            result = verifier.verify_dossier(REPO_ROOT, target, expected_receipt_sha="0" * 64, check_release_pins=False, check_regeneration=False)
            self.assertFalse(result["ok"])
            self.assertFalse(result["checks"]["receipt_and_outputs"])
            self.assertTrue(any("receipt SHA-256 mismatch" in error for error in result["errors"]))
        workflow = (REPO_ROOT / ".github/workflows/bace-assay-readiness.yml").read_text(encoding="utf-8")
        self.assertIn("fetch-depth: 0", workflow)
        self.assertIn("persist-credentials: false", workflow)
        self.assertIn(WAVE23_RECEIPT_SHA256, workflow)
        self.assertIn("--mutation-tests", workflow)
        self.assertIn("verify_wave_receipts.py", workflow)
        self.assertIn("wave23-assay-readiness-2026-12-22", workflow)
        wave = (REPO_ROOT / ".github/workflows/wave-analysis-checks.yml").read_text(encoding="utf-8")
        self.assertIn("wave23-assay-readiness-2026-12-22", wave)
        unified = (REPO_ROOT / "analysis/verify_wave_receipts.py").read_text(encoding="utf-8")
        self.assertIn("ADDITIVE_WAVE23_ASSAY_READINESS_SPECS", unified)
        self.assertIn(WAVE23_RECEIPT_SHA256, unified)
        self.assertIn("verify_bace_assay_readiness.py", unified)
        unified_tests = (REPO_ROOT / "analysis/test_verify_wave_receipts.py").read_text(encoding="utf-8")
        self.assertIn("WAVE23_RECEIPT_SHA256", unified_tests)
        self.assertIn(WAVE23_RECEIPT_SHA256, unified_tests)

    def test_cli_offline_mutation_run_passes(self) -> None:
        proc = subprocess.run(
            [sys.executable, "-B", str(ANALYSIS / "verify_bace_assay_readiness.py"), "--offline", "--receipt-sha256", WAVE23_RECEIPT_SHA256, "--mutation-tests", "--json"],
            capture_output=True, text=True, check=False, timeout=180,
        )
        self.assertEqual(proc.returncode, 0, msg=proc.stderr or proc.stdout[:2000])
        payload = json.loads(proc.stdout)
        self.assertTrue(payload["ok"])
        self.assertEqual(payload["status"], "BACE_ASSAY_READINESS_VERIFIED_WITH_MUTATIONS")
        self.assertTrue(payload["mutation_results"]["all_passed"])


if __name__ == "__main__":
    unittest.main()
