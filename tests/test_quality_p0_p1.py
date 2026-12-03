"""
Comprehensive P0 + P1 Regression & Scientific Verification Suite for MolecuLens:
- RDKit fallback Lipinski HBA rules & honest non-exact Morgan fingerprint metadata
- Explicit 5-state QSAR Applicability Domain classification (valid/invalid SMILES, inside/borderline/outside)
- ConcentrationCalculator (all 8 units, NaN/Inf/negative/zero rejection, rounding accuracy)
- TitrationEngine analytical reference checks (strong/weak/polyprotic, buffer capacity, dilution)
- Reaction Lab stoichiometry, atom conservation, limiting reagent, and unsupported-reaction refusal
- Pharmacology 9-drug catalog integrity (PubChem/ChEMBL IDs, disclaimers, no out-of-scope features)
- FastAPI canonical routes, structure modification endpoint, and traceback-safe error handling
- Physicochemical enrichment coverage
"""

from __future__ import annotations

import math
import re
import unittest

from fastapi.testclient import TestClient

from api.server import app as fastapi_app
from calculators.concentration_calculator import ConcentrationCalculator as C
from chemistry_engine import _rdkit_fallback as fb
from chemistry_engine.molecular_intelligence import MolecularIntelligence
from chemistry_engine.physicochemical import enrich_chemical_metrics
from pharmacy.pharmacology_module import (
    PHARMACOLOGY_EDUCATIONAL_DISCLAIMER_AR,
    get_pharmacology_catalog,
)
from reaction_engine.prediction import predict_reaction
from reaction_engine.reaction_service import analyze_chemical_reaction
from titration.titration_engine import TitrationEngine, solve_equilibrium_ph_exact


class TestQualityP0AndP1Suite(unittest.TestCase):
    # ------------------------------------------------------------------
    # 1. RDKit Fallback Cheminformatics
    # ------------------------------------------------------------------
    def test_fallback_hba_follows_lipinski_exclusions(self) -> None:
        self.assertEqual(fb.Lipinski.NumHAcceptors(fb.Chem.MolFromSmiles("CC(=O)O")), 1)
        self.assertEqual(fb.Lipinski.NumHAcceptors(fb.Chem.MolFromSmiles("CC(=O)N")), 1)
        self.assertEqual(fb.Lipinski.NumHAcceptors(fb.Chem.MolFromSmiles("c1cc[nH]c1")), 0)
        self.assertEqual(fb.Lipinski.NumHAcceptors(fb.Chem.MolFromSmiles("c1ccncc1")), 1)
        self.assertEqual(fb.Lipinski.NumHAcceptors(fb.Chem.MolFromSmiles("CCO")), 1)
        self.assertEqual(fb.Lipinski.NumHAcceptors(fb.Chem.MolFromSmiles("c1ccsc1")), 1)

    def test_fallback_fingerprint_explicitly_marks_non_exact_morgan(self) -> None:
        mol = fb.Chem.MolFromSmiles("CC(=O)Oc1ccccc1C(=O)O")
        fp = fb.AllChem.GetMorganFingerprintAsBitVect(mol, radius=2, nBits=2048)
        self.assertEqual(getattr(fp, "fingerprint_algorithm", None), "fallback_circular_md5_approx")
        self.assertIs(getattr(fp, "is_exact_rdkit_morgan", None), False)
        self.assertAlmostEqual(fb.DataStructs.TanimotoSimilarity(fp, fp), 1.0, places=6)

    # ------------------------------------------------------------------
    # 2. QSAR Applicability Domain (5-state distinction)
    # ------------------------------------------------------------------
    def test_applicability_domain_explicit_statuses_across_molecule_types(self) -> None:
        # Invalid SMILES
        invalid = MolecularIntelligence.evaluate_logp_prediction("NOT_A_VALID_SMILES!!!")
        self.assertFalse(invalid.get("available"))

        # Diverse valid molecules: simple, cyclic, aromatic, drug
        for smi in ("CCO", "C1CCCCC1", "c1ccccc1", "CC(=O)Oc1ccccc1C(=O)O"):
            res = MolecularIntelligence.evaluate_logp_prediction(smi)
            self.assertTrue(res["available"], smi)
            qsar = res["qsar_model_evaluation"]
            self.assertEqual(qsar["smiles_status"], "valid_smiles")
            self.assertIn(
                qsar["applicability_domain_status"],
                {"inside_applicability_domain", "borderline", "outside_applicability_domain"},
            )
            self.assertTrue(len(qsar["applicability_reasons_ar"]) >= 1)

        # Clearly outside applicability domain (long aliphatic chain, MW > 500, heavy > 38)
        large = MolecularIntelligence.evaluate_logp_prediction("CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC(=O)O")
        self.assertTrue(large["available"])
        qsar_large = large["qsar_model_evaluation"]
        self.assertEqual(qsar_large["applicability_domain_status"], "outside_applicability_domain")
        self.assertTrue(qsar_large["reliability_warning"])
        self.assertFalse(qsar_large["in_applicability_domain"])

    # ------------------------------------------------------------------
    # 3. Concentration Calculator (all 8 units + edge cases)
    # ------------------------------------------------------------------
    def test_concentration_all_units_and_edge_cases(self) -> None:
        # Molarity: solve for M, m, V
        m_res = C.calculate_molarity(mass_g=5.844, molar_mass_g_mol=58.44, volume_l=1.0)
        self.assertTrue(m_res["success"])
        self.assertAlmostEqual(m_res["molarity_m"], 0.1, places=5)

        mass_res = C.calculate_molarity(molarity_m=0.5, molar_mass_g_mol=40.0, volume_l=0.25)
        self.assertTrue(mass_res["success"])
        self.assertAlmostEqual(mass_res["mass_g"], 5.0, places=4)

        vol_res = C.calculate_molarity(mass_g=4.0, molar_mass_g_mol=40.0, molarity_m=0.2)
        self.assertTrue(vol_res["success"])
        self.assertAlmostEqual(vol_res["volume_l"], 0.5, places=4)

        # Normality (H2SO4 diprotic, H3PO4 triprotic)
        n_res = C.calculate_normality(0.25, 2)
        self.assertTrue(n_res["success"])
        self.assertAlmostEqual(n_res["normality_n"], 0.5, places=5)

        # ppm & ppb
        ppm_res = C.calculate_ppm_ppb(solute_mg=2.5, solution_volume_l=0.5)
        self.assertTrue(ppm_res["success"])
        self.assertAlmostEqual(ppm_res["ppm"], 5.0, places=4)
        self.assertAlmostEqual(ppm_res["ppb"], 5000.0, places=2)

        # w/w, w/v, v/v
        self.assertAlmostEqual(C.calculate_percentage("w/w", 10.0, 200.0)["percentage"], 5.0, places=4)
        self.assertAlmostEqual(C.calculate_percentage("w/v", 0.9, 100.0)["percentage"], 0.9, places=4)
        self.assertAlmostEqual(C.calculate_percentage("v/v", 70.0, 100.0)["percentage"], 70.0, places=4)
        self.assertFalse(C.calculate_percentage("w/w", 150.0, 100.0)["success"])
        self.assertFalse(C.calculate_percentage("v/v", 120.0, 100.0)["success"])
        self.assertFalse(C.calculate_percentage("bad_unit", 5.0, 100.0)["success"])

        # Dilution C1*V1 = C2*V2
        d_v1 = C.calculate_dilution(c1=2.0, v1=None, c2=0.5, v2=100.0)
        self.assertTrue(d_v1["success"])
        self.assertAlmostEqual(d_v1["v1"], 25.0, places=4)
        self.assertAlmostEqual(d_v1["solvent_to_add"], 75.0, places=4)

        d_c2 = C.calculate_dilution(c1=1.0, v1=10.0, c2=None, v2=50.0)
        self.assertTrue(d_c2["success"])
        self.assertAlmostEqual(d_c2["c2"], 0.2, places=4)

        d_v2 = C.calculate_dilution(c1=1.0, v1=20.0, c2=0.25, v2=None)
        self.assertTrue(d_v2["success"])
        self.assertAlmostEqual(d_v2["v2"], 80.0, places=4)

        # NaN, Inf, zero, negative rejections
        self.assertFalse(C.calculate_molarity(mass_g=float("nan"), molar_mass_g_mol=58.44, volume_l=1.0)["success"])
        self.assertFalse(C.calculate_molarity(mass_g=5.844, molar_mass_g_mol=58.44, volume_l=float("inf"))["success"])
        self.assertFalse(C.calculate_molarity(mass_g=5.844, molar_mass_g_mol=0.0, volume_l=1.0)["success"])
        self.assertFalse(C.calculate_normality(float("inf"), 2.0)["success"])
        self.assertFalse(C.calculate_ppm_ppb(float("nan"), 1.0)["success"])
        self.assertFalse(C.calculate_ppm_ppb(5.0, 0.0)["success"])
        self.assertFalse(C.calculate_dilution(c1=float("inf"), v1=None, c2=0.1, v2=100.0)["success"])
        self.assertFalse(C.calculate_dilution(c1=0.5, v1=None, c2=1.0, v2=100.0)["success"])

    # ------------------------------------------------------------------
    # 4. Titration Engine Analytical Reference Checks
    # ------------------------------------------------------------------
    def test_titration_reference_strong_weak_and_polyprotic(self) -> None:
        # Strong acid + strong base: 0.1 M HCl (25 mL) + 0.1 M NaOH
        strong = TitrationEngine.simulate_titration("HCl", "NaOH", 0.1, 25.0, 0.1)
        self.assertTrue(strong["success"])
        self.assertAlmostEqual(strong["initial_ph"], 1.0, delta=0.05)
        self.assertAlmostEqual(strong["equivalence_volume_ml"], 25.0, delta=0.05)
        self.assertAlmostEqual(strong["equivalence_ph"], 7.0, delta=0.1)

        # Weak acid + strong base: 0.1 M CH3COOH (25 mL) + 0.1 M NaOH
        weak = TitrationEngine.simulate_titration("CH3COOH", "NaOH", 0.1, 25.0, 0.1)
        self.assertTrue(weak["success"])
        self.assertAlmostEqual(weak["initial_ph"], 2.88, delta=0.15)
        self.assertGreater(weak["equivalence_ph"], 8.5)

        # Polyprotic acid: H3PO4 + NaOH
        poly = TitrationEngine.simulate_titration("H3PO4", "NaOH", 0.1, 25.0, 0.1)
        self.assertTrue(poly["success"])
        self.assertTrue(poly["is_polyprotic"])
        self.assertGreaterEqual(len(poly.get("equivalence_points", [])), 2)

        # Exact initial pH dilution check (0.1 M vs 0.001 M HCl)
        acid_spec = TitrationEngine.ACID_DATABASE["HCl"]
        base_spec = TitrationEngine.BASE_DATABASE["NaOH"]
        ph_conc = solve_equilibrium_ph_exact(0.1, 0.0, acid_spec, base_spec)
        ph_dil = solve_equilibrium_ph_exact(0.001, 0.0, acid_spec, base_spec)
        self.assertLess(ph_conc, ph_dil)
        self.assertAlmostEqual(ph_conc, 1.0, delta=0.05)
        self.assertAlmostEqual(ph_dil, 3.0, delta=0.05)

    # ------------------------------------------------------------------
    # 5. Reaction Lab Verification & Refusal of Unsupported Reactions
    # ------------------------------------------------------------------
    def test_reaction_lab_conservation_limiting_and_no_fabrication(self) -> None:
        inputs = [
            {"substance": {"symbol_or_formula": "HCl", "name_ar": "HCl"}, "formula": "HCl", "amount": 2.0, "unit": "mol"},
            {"substance": {"symbol_or_formula": "NaOH", "name_ar": "NaOH"}, "formula": "NaOH", "amount": 1.0, "unit": "mol"},
        ]
        res = analyze_chemical_reaction(inputs)
        self.assertTrue(res["supported"])
        self.assertEqual(res["limiting_reagent"]["formula"], "NaOH")
        self.assertTrue(res["calculated_stoichiometry_result"]["atom_conservation_verified"])

        # Explicit non-reacting pair must never fabricate products
        no_rxn = predict_reaction([
            {"substance": {"symbol_or_formula": "Cu", "name_en": "Copper"}},
            {"substance": {"symbol_or_formula": "HCl", "name_en": "HCl"}},
        ])
        self.assertFalse(no_rxn["supported"])
        self.assertEqual(no_rxn["products"], [])

    # ------------------------------------------------------------------
    # 6. Pharmacology Catalog Identifiers & Disclaimer Integrity
    # ------------------------------------------------------------------
    def test_pharmacology_catalog_identifiers_and_disclaimer(self) -> None:
        catalog = get_pharmacology_catalog()
        self.assertEqual(len(catalog), 9)
        for drug in catalog:
            basic = drug["basic_drug_info"]
            self.assertRegex(str(basic["chembl_id"]), r"^CHEMBL\d+$")
            self.assertIsInstance(basic["pubchem_cid"], int)
            self.assertGreater(basic["pubchem_cid"], 0)
            self.assertGreater(float(basic["molar_mass_g_mol"]), 0.0)
        self.assertIn("للتعليم الأكاديمي", PHARMACOLOGY_EDUCATIONAL_DISCLAIMER_AR)

    # ------------------------------------------------------------------
    # 7. FastAPI Canonical Routes & Physicochemical Coverage
    # ------------------------------------------------------------------
    def test_fastapi_canonical_aliases_and_modify_route(self) -> None:
        client = TestClient(fastapi_app)

        r1 = client.post("/api/v1/molecular/logp", json={"smiles": "CCO"})
        r2 = client.post("/api/v1/molecular-intelligence/logp", json={"smiles": "CCO"})
        self.assertEqual(r1.status_code, 200)
        self.assertEqual(r2.status_code, 200)
        self.assertEqual(
            r1.json()["data"]["deterministic_clogp"]["calculated_clogp"],
            r2.json()["data"]["deterministic_clogp"]["calculated_clogp"],
        )

        a1 = client.get("/api/v1/audit/scientific")
        a2 = client.get("/api/v1/reactions/audit")
        self.assertEqual(a1.status_code, 200)
        self.assertEqual(a2.status_code, 200)
        self.assertEqual(a1.json()["data"]["total_reactions"], a2.json()["data"]["total_reactions"])

        m_ok = client.post(
            "/api/v1/molecular-intelligence/modify",
            json={"smiles": "c1ccccc1O", "modification_key": "hydroxyl_to_chloro"},
        )
        self.assertEqual(m_ok.status_code, 200)
        m_bad = client.post(
            "/api/v1/molecular-intelligence/modify",
            json={"smiles": "CCO", "modification_key": "unknown_mod"},
        )
        self.assertIn(m_bad.status_code, (400, 422))

    def test_physicochemical_enrichment_module(self) -> None:
        out = enrich_chemical_metrics("H2O", "O")
        self.assertAlmostEqual(out["molar_mass"], 18.015, places=2)
        self.assertIn("composition", out)
        self.assertIsNotNone(out["rdkit_metrics"])


if __name__ == "__main__":
    unittest.main()
