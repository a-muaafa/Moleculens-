"""
Regression tests for the Pharmacology (Coming Soon) section on the MolecuLens Home view.
Verifies:
- The Pharmacology section card always appears on the main Home view.
- The "قريبًا – Coming Soon" badge is clearly displayed.
- No interactive tools, active navigation, or unimplemented pharmacological data are exposed.
- Disabled button & coming-soon styles use the existing MolecuLens design tokens.
"""

from __future__ import annotations

import importlib
import sys
import types
import unittest
from pathlib import Path


class _DummyColumn:
    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc, tb):
        return False


class _FakeStreamlit(types.ModuleType):
    def __init__(self) -> None:
        super().__init__("streamlit")
        self.markdown_calls: list[str] = []
        self.button_calls: list[dict] = []
        self.info_calls: list[str] = []

    def markdown(self, body: str, unsafe_allow_html: bool = False) -> None:
        self.markdown_calls.append(body)

    def columns(self, count: int):
        return [_DummyColumn() for _ in range(count)]

    def button(self, label: str, key: str | None = None, disabled: bool = False) -> bool:
        self.button_calls.append({"label": label, "key": key, "disabled": disabled})
        # Even if a user attempts to interact, a disabled button never triggers navigation.
        return False

    def info(self, body: str) -> None:
        self.info_calls.append(body)


class TestHomePharmacologyComingSoon(unittest.TestCase):
    def setUp(self) -> None:
        self._orig_st = sys.modules.get("streamlit")
        self.fake_st = _FakeStreamlit()
        sys.modules["streamlit"] = self.fake_st
        if "frontend.home_view" in sys.modules:
            del sys.modules["frontend.home_view"]
        self.home_view = importlib.import_module("frontend.home_view")

    def tearDown(self) -> None:
        if self._orig_st is not None:
            sys.modules["streamlit"] = self._orig_st
        else:
            sys.modules.pop("streamlit", None)
        sys.modules.pop("frontend.home_view", None)

    def test_pharmacology_card_is_visible_and_non_interactive(self) -> None:
        navigated: list[str] = []
        self.home_view.render_home_overview(on_navigate=navigated.append, lang="ar")

        pharm_cards = [m for m in self.fake_st.markdown_calls if "Pharmacology – علم الأدوية" in m]
        self.assertEqual(len(pharm_cards), 1, "Expected exactly one Pharmacology card on the home view")

        card_html = pharm_cards[0]
        self.assertIn("قريبًا – Coming Soon", card_html)
        self.assertIn("ml-coming-soon-badge", card_html)
        self.assertIn("ml-section-card-coming-soon", card_html)

        # Ensure no unimplemented drug data or scientific metrics are leaked in the card
        for forbidden in ("IC50", "EC50", "LD50", "CYP", "mg/kg", "ChEMBL", "openFDA"):
            self.assertNotIn(forbidden, card_html)

        # Ensure the Pharmacology button is disabled and never navigates
        pharm_buttons = [b for b in self.fake_st.button_calls if b["key"] == "home_pharmacology_coming_soon"]
        self.assertEqual(len(pharm_buttons), 1)
        self.assertTrue(pharm_buttons[0]["disabled"])
        self.assertEqual(pharm_buttons[0]["label"], "قريبًا – Coming Soon")
        self.assertEqual(navigated, [])

    def test_styles_preserve_palette_and_define_coming_soon_classes(self) -> None:
        styles_path = Path(__file__).resolve().parents[1] / "frontend" / "styles.py"
        styles_src = styles_path.read_text(encoding="utf-8")
        self.assertIn(".ml-section-card-header", styles_src)
        self.assertIn(".ml-section-card-coming-soon", styles_src)
        self.assertIn(".ml-coming-soon-badge", styles_src)
        self.assertIn("button:disabled", styles_src)


if __name__ == "__main__":
    unittest.main()
