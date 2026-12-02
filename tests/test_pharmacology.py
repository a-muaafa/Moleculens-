"""
Comprehensive tests for the simplified educational Pharmacology module:
- Strict 4-pillar educational scope (no interactions, dosing, prescriptions, AI, or Coming Soon stubs)
- Verified local data backing (ChEMBL / PubChem) and honest handling of missing data
- MolecuLensAPI contract & FastAPI REST endpoints
- Regression verification for Explore, Reaction Lab, Titration Lab, Concentration Calculator, and Molecular Intelligence
- Frontend render smoke tests for pharmacology_view and home_view
"""

from __future__ import annotations

import importlib
import py_compile
import sys
import types
import unittest
from pathlib import Path

from fastapi.testclient import TestClient

from api.server import app as fastapi_app
from calculators.concentration_calculator import ConcentrationCalculator
from core.api_contract import MolecuLensAPI
from core.orchestrator import MolecuLensCore
from pharmacy.pharmacology_module import (
    PHARMACOLOGY_DRUG_CLASSES,
    PHARMACOLOGY_EDUCATIONAL_DISCLAIMER_AR,
    PHARMACOLOGY_PILLARS,
    build_pharmacology_section,
    filter_pharmacology_drugs,
    get_pharmacology_catalog,
    get_pharmacology_drug_detail,
    get_pharmacology_overview_data,
    list_pharmacology_classes,
)


def _make_mock_streamlit(selectbox_index: int = 0, text_input_value: str = "") -> types.ModuleType:
    """Builds a minimal in-memory Streamlit stub to execute view functions without a browser."""
    st_mod = types.ModuleType("streamlit")
    st_mod._rendered_markdown = []
    st_mod._warnings = []
    st_mod._infos = []
    st_mod._errors = []
    st_mod._dataframes = []

    class _DummyCol:
        def __enter__(self):
            return self

        def __exit__(self, *args):
            return False

        def metric(self, *args, **kwargs):
            return None

    def _columns(spec):
        n = spec if isinstance(spec, int) else len(spec)
        return [_DummyCol() for _ in range(n)]

    def _selectbox(label, options, index=0, format_func=None, key=None):
        if not options:
            return None
        chosen = options[min(selectbox_index, len(options) - 1)]
        if format_func:
            format_func(chosen)
        return chosen

    st_mod.columns = _columns
    st_mod.selectbox = _selectbox
    st_mod.text_input = lambda *args, **kwargs: text_input_value
    st_mod.markdown = lambda text, **kwargs: st_mod._rendered_markdown.append(str(text))
    st_mod.warning = lambda text: st_mod._warnings.append(str(text))
    st_mod.info = lambda text: st_mod._infos.append(str(text))
    st_mod.error = lambda text: st_mod._errors.append(str(text))
    st_mod.subheader = lambda text: st_mod._rendered_markdown.append(str(text))
    st_mod.dataframe = lambda rows, **kwargs: st_mod._dataframes.append(rows)
    st_mod.button = lambda *args, **kwargs: False
    return st_mod


class TestSimplifiedPharmacologyModule(unittest.TestCase):
    def test_scope_has_exactly_four_active_educational_pillars(self) -> None:
        self.assertEqual(len(PHARMACOLOGY_PILLARS), 4)
        codes = [p["code"] for p in PHARMACOLOGY_PILLARS]
        self.assertEqual(
            codes,
            ["classification", "mechanism_of_action", "therapeutic_uses", "basic_drug_info"],
        )
        for pillar in PHARMACOLOGY_PILLARS:
            self.assertEqual(pillar["status"], "active")
            self.assertNotIn("coming_soon", pillar["status"].lower())
            self.assertNotIn("planned_sources", pillar)

        # Ensure removed/prohibited concepts are not present as pillars
        prohibited = {"adme", "dose_response", "adverse_effects", "interactions", "dosing", "prescriptions"}
        self.assertTrue(prohibited.isdisjoint(set(codes)))

    def test_catalog_backed_by_verified_local_drugs_only(self) -> None:
        catalog = get_pharmacology_catalog()
        self.assertEqual(len(catalog), 9)

        classes = list_pharmacology_classes()
        self.assertEqual(len(classes), len(PHARMACOLOGY_DRUG_CLASSES))
        self.assertEqual(sum(c["drug_count"] for c in classes), len(catalog))

        for drug in catalog:
            self.assertTrue(drug["drug_classification"]["class_id"])
            self.assertTrue(drug["drug_classification"]["therapeutic_class_ar"])
            self.assertTrue(drug["mechanism_of_action"]["summary_ar"])
            self.assertTrue(drug["therapeutic_uses"]["general_uses_ar"])
            basic = drug["basic_drug_info"]
            self.assertTrue(basic["formula"])
            self.assertIsNotNone(basic["molar_mass_g_mol"])
            self.assertTrue(basic["chembl_id"])
            self.assertIsNotNone(basic["pubchem_cid"])
            self.assertTrue(drug["sources"])

    def test_missing_optional_fields_are_not_fabricated(self) -> None:
        caffeine = get_pharmacology_drug_detail("caffeine")
        self.assertIsNotNone(caffeine)
        assert caffeine is not None
        self.assertEqual(caffeine["basic_drug_info"]["brand_names"], [])

        unknown = get_pharmacology_drug_detail("nonexistent_drug_xyz_123")
        self.assertIsNone(unknown)

    def test_filtering_and_bilingual_search(self) -> None:
        antidiabetics = filter_pharmacology_drugs(class_id="antidiabetics")
        self.assertEqual({d["key"] for d in antidiabetics}, {"metformin", "sitagliptin", "vildagliptin"})

        by_arabic = filter_pharmacology_drugs(query="الأسبرين")
        self.assertEqual([d["key"] for d in by_arabic], ["aspirin"])

        by_english = filter_pharmacology_drugs(query="amoxicillin")
        self.assertEqual([d["key"] for d in by_english], ["amoxicillin"])

        by_formula = filter_pharmacology_drugs(query="C8H9NO2")
        self.assertEqual([d["key"] for d in by_formula], ["paracetamol"])

        empty = filter_pharmacology_drugs(query="vancomycin_not_in_catalog")
        self.assertEqual(empty, [])

    def test_api_contract_pharmacology_endpoints(self) -> None:
        ov = MolecuLensAPI.pharmacology_overview()
        self.assertTrue(ov["ok"])
        self.assertEqual(ov["status_code"], 200)
        self.assertEqual(ov["data"]["status"], "active")
        self.assertEqual(len(ov["data"]["pillars"]), 4)
        self.assertEqual(ov["data"]["total_drugs"], 9)
        self.assertEqual(ov["data"]["educational_vs_medical_disclaimer_ar"], PHARMACOLOGY_EDUCATIONAL_DISCLAIMER_AR)

        all_res = MolecuLensAPI.list_pharmacology_drugs()
        self.assertTrue(all_res["ok"])
        self.assertEqual(all_res["data"]["count"], 9)

        filtered = MolecuLensAPI.list_pharmacology_drugs(class_id="analgesics_nsaids")
        self.assertTrue(filtered["ok"])
        self.assertEqual(filtered["data"]["count"], 3)

        bad_class = MolecuLensAPI.list_pharmacology_drugs(class_id="invalid_class")
        self.assertFalse(bad_class["ok"])
        self.assertEqual(bad_class["status_code"], 400)

        xss_attempt = MolecuLensAPI.list_pharmacology_drugs(query="<script>alert(1)</script>")
        self.assertFalse(xss_attempt["ok"])
        self.assertEqual(xss_attempt["status_code"], 400)

        detail_ok = MolecuLensAPI.get_pharmacology_drug("aspirin")
        self.assertTrue(detail_ok["ok"])
        self.assertEqual(detail_ok["data"]["drug"]["key"], "aspirin")

        detail_404 = MolecuLensAPI.get_pharmacology_drug("unknown_drug_999")
        self.assertFalse(detail_404["ok"])
        self.assertEqual(detail_404["status_code"], 404)

    def test_fastapi_pharmacology_and_regression_routes(self) -> None:
        client = TestClient(fastapi_app)

        # Pharmacology REST endpoints
        r_ov = client.get("/api/v1/pharmacology/overview")
        self.assertEqual(r_ov.status_code, 200)
        self.assertEqual(r_ov.json()["data"]["status"], "active")
        self.assertEqual(len(r_ov.json()["data"]["pillars"]), 4)

        r_list = client.get("/api/v1/pharmacology/drugs?class_id=antidiabetics")
        self.assertEqual(r_list.status_code, 200)
        self.assertEqual(r_list.json()["data"]["count"], 3)

        r_one = client.get("/api/v1/pharmacology/drugs/metformin")
        self.assertEqual(r_one.status_code, 200)
        self.assertEqual(r_one.json()["data"]["drug"]["basic_drug_info"]["chembl_id"], "CHEMBL1431")

        r_404 = client.get("/api/v1/pharmacology/drugs/not_a_real_drug_xyz")
        self.assertEqual(r_404.status_code, 404)

        # Regression checks on untouched core endpoints
        self.assertEqual(client.get("/api/v1/health").status_code, 200)
        self.assertEqual(client.get("/api/v1/explore?q=Aspirin&allow_network=false").status_code, 200)
        r_rxn = client.post(
            "/api/v1/reactions/predict",
            json={"reactants": [{"formula": "HCl"}, {"formula": "NaOH"}]},
        )
        self.assertEqual(r_rxn.status_code, 200)
        r_tit = client.post(
            "/api/v1/titration/simulate",
            json={"acid_key": "HCl", "base_key": "NaOH", "acid_conc_m": 0.1, "acid_volume_ml": 25.0, "base_conc_m": 0.1},
        )
        self.assertEqual(r_tit.status_code, 200)
        r_logp = client.post("/api/v1/molecular/logp", json={"smiles": "CC(=O)Oc1ccccc1C(=O)O"})
        self.assertEqual(r_logp.status_code, 200)

    def test_backward_compatibility_with_explore_and_concentration(self) -> None:
        res = MolecuLensCore.explore_entity("Sitagliptin", allow_network=False)
        self.assertTrue(res["found"])
        pharm = res["profile"]["pharmacology"]
        self.assertIn("DPP4", pharm["target_protein_ar"])
        self.assertIn("prelab_safety_and_qc", pharm)

        direct = build_pharmacology_section(res["entity"])
        self.assertIn("therapeutic_class_ar", direct)
        self.assertIn("mechanism_of_action_ar", direct)

        mol = ConcentrationCalculator.calculate_molarity(mass_g=5.844, molar_mass_g_mol=58.44, volume_l=1.0)
        self.assertTrue(mol["success"])

    def test_frontend_views_render_cleanly_without_coming_soon_stubs(self) -> None:
        orig_st = sys.modules.get("streamlit")
        orig_pv = sys.modules.get("frontend.pharmacology_view")
        orig_hv = sys.modules.get("frontend.home_view")
        try:
            # 1. Render Pharmacology view in Arabic with default selection
            mock_st = _make_mock_streamlit(selectbox_index=0, text_input_value="")
            sys.modules["streamlit"] = mock_st
            sys.modules.pop("frontend.pharmacology_view", None)
            pv = importlib.import_module("frontend.pharmacology_view")
            pv.render_pharmacology_view(lang="ar")
            self.assertEqual(mock_st._errors, [])
            self.assertTrue(len(mock_st._warnings) >= 1)
            self.assertTrue(len(mock_st._dataframes) == 1)
            combined_html = "\n".join(mock_st._rendered_markdown)
            self.assertNotIn("Coming Soon", combined_html)
            self.assertNotIn("قيد التطوير", combined_html)
            self.assertIn("Drug Classification", combined_html)
            self.assertIn("Mechanism of Action", combined_html)
            self.assertIn("Therapeutic Uses", combined_html)
            self.assertIn("Basic Drug Information", combined_html)

            # 2. Render Pharmacology view with no matching search result (honest empty message)
            mock_st_empty = _make_mock_streamlit(selectbox_index=0, text_input_value="drug_not_in_db_xyz")
            sys.modules["streamlit"] = mock_st_empty
            sys.modules.pop("frontend.pharmacology_view", None)
            pv_empty = importlib.import_module("frontend.pharmacology_view")
            pv_empty.render_pharmacology_view(lang="ar")
            self.assertEqual(mock_st_empty._errors, [])
            self.assertEqual(mock_st_empty._dataframes, [])
            self.assertTrue(any("لم يُعثر" in msg for msg in mock_st_empty._infos))

            # 3. Render Home overview and confirm active Pharmacology card
            mock_st_home = _make_mock_streamlit()
            sys.modules["streamlit"] = mock_st_home
            sys.modules.pop("frontend.home_view", None)
            hv = importlib.import_module("frontend.home_view")
            hv.render_home_overview(lambda _target: None, lang="ar")
            home_html = "\n".join(mock_st_home._rendered_markdown)
            self.assertIn("6. Pharmacology", home_html)
            self.assertNotIn("قيد التطوير المستقبلي", home_html)
        finally:
            if orig_st is None:
                sys.modules.pop("streamlit", None)
            else:
                sys.modules["streamlit"] = orig_st
            if orig_pv is None:
                sys.modules.pop("frontend.pharmacology_view", None)
            else:
                sys.modules["frontend.pharmacology_view"] = orig_pv
            if orig_hv is None:
                sys.modules.pop("frontend.home_view", None)
            else:
                sys.modules["frontend.home_view"] = orig_hv

    def test_modified_python_files_compile_cleanly(self) -> None:
        repo_root = Path(__file__).resolve().parent.parent
        files_to_check = [
            "app.py",
            "api/server.py",
            "core/api_contract.py",
            "frontend/home_view.py",
            "frontend/pharmacology_view.py",
            "pharmacy/pharmacology_module.py",
        ]
        for rel in files_to_check:
            py_compile.compile(str(repo_root / rel), doraise=True)


if __name__ == "__main__":
    unittest.main()
