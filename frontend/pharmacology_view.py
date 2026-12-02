"""
Simplified Educational Pharmacology View for MolecuLens.

Covers strictly the four foundational pharmacy-student topics backed by verified
local catalog records (ChEMBL / PubChem):
  1. Drug Classification
  2. Mechanism of Action
  3. Therapeutic Uses
  4. Basic Drug Information

Excludes drug interactions, clinical prescriptions, dosing calculators, new AI,
and unimplemented placeholder buttons.
"""

from __future__ import annotations

import html
from typing import Any

import streamlit as st

from core.api_contract import MolecuLensAPI


def _safe(value: Any, fallback: str) -> str:
    if value is None:
        return html.escape(fallback)
    text = str(value).strip()
    return html.escape(text) if text else html.escape(fallback)


def render_pharmacology_view(lang: str = "ar") -> None:
    """Renders the simplified educational Pharmacology module."""
    is_ar = lang == "ar"
    not_available = "غير متوفر في السجل الموثق حالياً" if is_ar else "Not available in the verified catalog"

    overview_res = MolecuLensAPI.pharmacology_overview()
    if not overview_res.get("ok"):
        st.error(
            overview_res.get("message_ar")
            if is_ar
            else overview_res.get("message_en", "Unable to load Pharmacology data.")
        )
        return

    overview = overview_res["data"]
    classes = overview.get("classes", [])
    total_drugs = overview.get("total_drugs", 0)
    total_classes = overview.get("total_classes", 0)

    # 1. Header banner aligned with MolecuLens daylight & RTL design
    badge_text = (
        f"{total_drugs} أدوية موثقة • {total_classes} مجموعات دوائية"
        if is_ar
        else f"{total_drugs} Verified Drugs • {total_classes} Drug Classes"
    )
    st.markdown(
        f"""
<div class="ml-card" style="border-right:5px solid var(--ml-accent);background:linear-gradient(130deg,#0D2B42 0%,#144966 60%,#0D7377 100%);color:#FFFFFF;">
  <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:10px;">
    <div>
      <h2 style="color:#FFFFFF;margin:0 0 6px 0;">
        {("Pharmacology – أساسيات علم الأدوية" if is_ar else "Pharmacology – Educational Basics")}
      </h2>
      <p style="color:#E2E8F0;margin:0;font-size:0.95rem;">
        {("مرجع تعليمي مبسط لطلاب الصيدلة يركز على تصنيف الأدوية، آلية العمل، الاستخدامات العلاجية العامة، والمعلومات التعريفية الأساسية الموثقة."
          if is_ar else
          "Simplified educational reference for pharmacy students covering Drug Classification, Mechanism of Action, Therapeutic Uses, and Basic Drug Information.")}
      </p>
    </div>
    <span style="background:rgba(255,255,255,0.16);color:#FFFFFF;border:1px solid rgba(255,255,255,0.28);padding:7px 16px;border-radius:20px;font-weight:700;font-size:0.88rem;">
      {html.escape(badge_text)}
    </span>
  </div>
</div>
""",
        unsafe_allow_html=True,
    )

    st.warning(
        overview.get("educational_vs_medical_disclaimer_ar")
        if is_ar
        else overview.get("educational_vs_medical_disclaimer_en")
    )
    st.info(overview.get("scope_note_ar") if is_ar else overview.get("scope_note_en"))

    # 2. Filter by Drug Classification & Search
    class_options: list[tuple[str, str]] = [
        (
            "all",
            f"جميع المجموعات الدوائية ({total_drugs})" if is_ar else f"All Drug Classes ({total_drugs})",
        )
    ]
    for cls in classes:
        cls_label = (
            f"{cls['name_ar']} ({cls['drug_count']})"
            if is_ar
            else f"{cls['name_en']} ({cls['drug_count']})"
        )
        class_options.append((cls["class_id"], cls_label))

    option_ids = [item[0] for item in class_options]
    option_labels = dict(class_options)

    f1, f2 = st.columns([1.2, 1.0])
    with f1:
        selected_class = st.selectbox(
            "1. تصفية حسب المجموعة الدوائية (Drug Classification):"
            if is_ar
            else "1. Filter by Drug Classification:",
            options=option_ids,
            format_func=lambda cid: option_labels.get(cid, cid),
            key="pharmacology_class_filter",
        )
    with f2:
        search_query = st.text_input(
            "بحث عن دواء متوفر (بالعربية أو الإنجليزية أو الصيغة):"
            if is_ar
            else "Search verified drugs (name or formula):",
            placeholder="مثال: Aspirin، باراسيتامول، Metformin" if is_ar else "e.g., Aspirin, Metformin, C9H8O4",
            key="pharmacology_search_query",
        )

    drugs_res = MolecuLensAPI.list_pharmacology_drugs(
        class_id=selected_class,
        query=search_query.strip() if search_query else None,
    )
    if not drugs_res.get("ok"):
        st.error(
            drugs_res.get("message_ar")
            if is_ar
            else drugs_res.get("message_en", "Invalid search query.")
        )
        return

    drugs = drugs_res["data"].get("drugs", [])

    # Show active class summary when a specific class is selected
    if selected_class != "all":
        matched_cls = next((c for c in classes if c["class_id"] == selected_class), None)
        if matched_cls:
            st.markdown(
                f"""
<div class="ml-card" style="border-right:4px solid var(--ml-primary);padding:0.9rem 1.1rem;">
  <strong>{html.escape(matched_cls['name_ar'] if is_ar else matched_cls['name_en'])}</strong>
  <div style="color:var(--ml-text-muted);font-size:0.88rem;margin-top:4px;">
    {html.escape(matched_cls['summary_ar'] if is_ar else matched_cls['summary_en'])}
  </div>
</div>
""",
                unsafe_allow_html=True,
            )

    if not drugs:
        st.info(
            "لم يُعثر على دواء مطابق في السجل الدوائي الموثق حالياً. "
            "يحتوي هذا القسم على مجموعة تعليمية محدودة وموثقة فقط، ولا يعرض نتائج غير موثقة أو تقديرية."
            if is_ar
            else "No matching drug found in the currently verified Pharmacology catalog. "
            "This section displays only documented entries and does not fabricate results."
        )
        return

    # 3. Select a drug to inspect the 4 foundational pharmacology sections
    drug_keys = [d["key"] for d in drugs]
    drug_labels = {
        d["key"]: f"{d['name_ar']} — {d['name_en']} ({d['basic_drug_info'].get('formula') or '—'})"
        for d in drugs
    }
    selected_drug_key = st.selectbox(
        "اختر الدواء لاستعراض بطاقته التعليمية:" if is_ar else "Select a drug to inspect its educational card:",
        options=drug_keys,
        format_func=lambda k: drug_labels.get(k, k),
        key="pharmacology_selected_drug",
    )

    selected_drug = next((d for d in drugs if d["key"] == selected_drug_key), drugs[0])
    cls_info = selected_drug["drug_classification"]
    moa_info = selected_drug["mechanism_of_action"]
    uses_info = selected_drug["therapeutic_uses"]
    basic_info = selected_drug["basic_drug_info"]
    sources_text = "، ".join(selected_drug.get("sources") or []) or not_available
    brands_list = basic_info.get("brand_names") or []
    brands_text = "، ".join(brands_list) if brands_list else not_available
    molar_mass_val = (
        f"{basic_info['molar_mass_g_mol']} g/mol"
        if basic_info.get("molar_mass_g_mol") is not None
        else not_available
    )

    st.markdown(
        f"""
<div class="ml-card" style="border-top:4px solid var(--ml-primary);">
  <h3 style="margin-top:0;color:var(--ml-primary-dark);">
    {html.escape(selected_drug['name_ar'])} <span class="ltr-inline" style="color:var(--ml-text-muted);font-weight:600;font-size:0.95rem;">({html.escape(selected_drug['name_en'])})</span>
  </h3>

  <div style="display:grid;grid-template-columns:repeat(auto-fit,minmax(280px,1fr));gap:12px;margin-top:10px;">
    <div style="background:var(--ml-surface-tint);border:1px solid var(--ml-border);border-radius:12px;padding:12px 14px;">
      <h4 style="margin:0 0 6px 0;color:var(--ml-primary);">1. {("تصنيف الدواء (Drug Classification)" if is_ar else "Drug Classification")}</h4>
      <p style="margin:0 0 6px 0;"><strong>{("المجموعة الأساسية:" if is_ar else "Main Class:")}</strong> {_safe(cls_info.get('class_name_ar' if is_ar else 'class_name_en'), not_available)}</p>
      <p style="margin:0;color:var(--ml-text-muted);font-size:0.92rem;"><strong>{("التصنيف العلاجي التفصيلي:" if is_ar else "Therapeutic Class:")}</strong> {_safe(cls_info.get('therapeutic_class_ar'), not_available)}</p>
    </div>

    <div style="background:var(--ml-surface-tint);border:1px solid var(--ml-border);border-radius:12px;padding:12px 14px;">
      <h4 style="margin:0 0 6px 0;color:var(--ml-primary);">2. {("آلية العمل (Mechanism of Action)" if is_ar else "Mechanism of Action")}</h4>
      <p style="margin:0 0 6px 0;">{_safe(moa_info.get('summary_ar'), not_available)}</p>
      <p style="margin:0;color:var(--ml-text-muted);font-size:0.9rem;"><strong>{("الهدف الحيوي:" if is_ar else "Biological Target:")}</strong> {_safe(moa_info.get('target_protein_ar'), not_available)}</p>
    </div>

    <div style="background:var(--ml-surface-tint);border:1px solid var(--ml-border);border-radius:12px;padding:12px 14px;">
      <h4 style="margin:0 0 6px 0;color:var(--ml-primary);">3. {("الاستخدامات العلاجية العامة (Therapeutic Uses)" if is_ar else "Therapeutic Uses")}</h4>
      <p style="margin:0 0 6px 0;">{_safe(uses_info.get('general_uses_ar'), not_available)}</p>
      <p style="margin:0;color:var(--ml-text-muted);font-size:0.84rem;">
        {("للفهم الأكاديمي العام فقط — لا يُعد وصفة أو توصية علاجية." if is_ar else "General educational overview only — not a prescription or clinical recommendation.")}
      </p>
    </div>

    <div style="background:var(--ml-surface-tint);border:1px solid var(--ml-border);border-radius:12px;padding:12px 14px;">
      <h4 style="margin:0 0 6px 0;color:var(--ml-primary);">4. {("المعلومات التعريفية الأساسية (Basic Drug Information)" if is_ar else "Basic Drug Information")}</h4>
      <p style="margin:0 0 4px 0;"><strong>{("الصيغة الكيميائية:" if is_ar else "Formula:")}</strong> <span class="ltr-inline">{_safe(basic_info.get('formula'), not_available)}</span> | <strong>{("الكتلة المولية:" if is_ar else "Molar Mass:")}</strong> <span class="ltr-inline">{html.escape(molar_mass_val)}</span></p>
      <p style="margin:0 0 4px 0;"><strong>{("الاسم النظامي (IUPAC):" if is_ar else "IUPAC Name:")}</strong> <span class="ltr-inline" style="font-size:0.86rem;">{_safe(basic_info.get('iupac_name'), not_available)}</span></p>
      <p style="margin:0 0 4px 0;"><strong>{("أسماء تجارية شائعة:" if is_ar else "Common Brand Names:")}</strong> {html.escape(brands_text)}</p>
      <p style="margin:0 0 4px 0;"><strong>{("حالة الاعتماد:" if is_ar else "Approval Status:")}</strong> {_safe(basic_info.get('approval_status_ar'), not_available)}</p>
      <p style="margin:0;font-size:0.86rem;color:var(--ml-accent);">
        <strong>ChEMBL:</strong> <span class="ltr-inline">{_safe(basic_info.get('chembl_id'), not_available)}</span> |
        <strong>PubChem CID:</strong> <span class="ltr-inline">{_safe(basic_info.get('pubchem_cid'), not_available)}</span>
      </p>
    </div>
  </div>

  <div style="margin-top:12px;padding-top:8px;border-top:1px solid var(--ml-border);font-size:0.85rem;color:var(--ml-text-muted);">
    <strong>{("مصادر البيانات الموثقة:" if is_ar else "Verified Data Sources:")}</strong>
    <span class="ltr-inline">{html.escape(sources_text)}</span>
  </div>
</div>
""",
        unsafe_allow_html=True,
    )

    # 4. Compact reference table of all currently filtered verified drugs
    st.subheader(
        "قائمة الأدوية المتوفرة حسب التصنيف (Verified Drugs Directory)"
        if is_ar
        else "Verified Drugs Directory"
    )
    table_rows = [
        {
            "الدواء (عربي)" if is_ar else "Drug (AR)": d["name_ar"],
            "الدواء (إنجليزي)" if is_ar else "Drug (EN)": d["name_en"],
            "المجموعة الدوائية" if is_ar else "Drug Class": (
                d["drug_classification"]["class_name_ar"]
                if is_ar
                else d["drug_classification"]["class_name_en"]
            ),
            "الصيغة" if is_ar else "Formula": d["basic_drug_info"].get("formula") or "—",
            "ChEMBL ID": d["basic_drug_info"].get("chembl_id") or "—",
            "PubChem CID": str(d["basic_drug_info"].get("pubchem_cid") or "—"),
        }
        for d in drugs
    ]
    st.dataframe(table_rows, use_container_width=True, hide_index=True)
