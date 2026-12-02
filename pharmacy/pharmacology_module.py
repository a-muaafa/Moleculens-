from __future__ import annotations

from typing import Any

from chemistry_engine.structure_analyzer import compute_rdkit_molecular_metrics
from config.settings import (
    ENTITY_DRUG_SUBSTANCE,
    OP_SCIENTIFIC_CALCULATION,
    OP_SCIENTIFIC_RETRIEVAL,
)
from core.schemas import build_provenance_tag

# Laboratory safety & pre-lab preparation profiles for pharmaceutical and chemical substances
# Kept intact for Explore & Understand drug profiles (entity_profiles/drug_profile.py).
PHARMACY_PRELAB_NOTES: dict[str, dict[str, str]] = {
    "aspirin": {
        "hazard_ar": "مهيج خفيف للعينين والجهاز التنفسي عند استنشاق المسحوق الجاف (GHS07 — Irritant).",
        "ppe_ar": "معطف المختبر (Lab Coat)، قفازات النتريل (Nitrile Gloves)، ونظارات الوقاية (Safety Goggles).",
        "quality_test_ar": "اختبار النقاوة بكاشف كلوريد الحديديك (FeCl₃ Test): عدم ظهور لون بنفسجي يدل على خلو الأسبرين من حمض الساليسيليك الحر غير المتفاعل.",
        "handling_ar": "يحفظ في عبوات محكمة بعيداً عن الرطوبة والحرارة لمنع تحلله المائي إلى حمض الساليسيليك وحمض الخليك.",
    },
    "paracetamol": {
        "hazard_ar": "آمن نسبياً عند التعامل المخبري المعتاد؛ ضار عند الابتلاع بجرعات كبيرة (سمية كبدية Hepatotoxicity).",
        "ppe_ar": "معطف المختبر، قفازات واقية، وتجنب تطاير الغبار أثناء الوزن.",
        "quality_test_ar": "التحقق من درجة الانصهار القياسية (169–170.5 °C) وامتصاص الأشعة فوق البنفسجية (UV Spectrophotometry at λmax ≈ 243 nm).",
        "handling_ar": "يُوزن بدقة على ميزان تحليلي حساس ويحمى من الضوء المباشر.",
    },
    "ibuprofen": {
        "hazard_ar": "مهيج للعينين والأغشية المخاطية عند تطاير البودرة الفعالة (API Dust Hazard).",
        "ppe_ar": "معطف المختبر، قفازات النتريل، وكمامة واقية من الغبار عند وزن المسحوق الخام.",
        "quality_test_ar": "معايرة حمض-قاعدة في وسط كحولي باستخدام هيدروكسيد الصوديوم القياسي (NaOH Titration) ودليل الفينولفثالين.",
        "handling_ar": "قليل الذوبان جداً في الماء؛ يذاب في المذيبات العضوية القطبية مثل الإيثانول أو المحاليل القلوية.",
    },
    "sitagliptin": {
        "hazard_ar": "مركب دوائي نشط عالي الانتقائية؛ يجب تجنب ملامسة الجلد أو استنشاق غباره في المختبر.",
        "ppe_ar": "معطف المختبر، قفازات النتريل، ونظارات السلامة.",
        "quality_test_ar": "التحقق من النقاوة الفراغية (Chiral HPLC للمتصاوغ النشط 3R) ومطابقة طيف الأشعة تحت الحمراء (FT-IR).",
        "handling_ar": "يتعامل معه غالباً بصورة ملح فوسفات أحادي الإماهة (Sitagliptin Phosphate Monohydrate) لتحسين الذوبانية والثبات.",
    },
    "vildagliptin": {
        "hazard_ar": "مادة دوائية فعالة تحتوي على مجموعة نتريل؛ تجنب ملامسة المسحوق للجلد والعينين.",
        "ppe_ar": "معطف المختبر، قفازات النتريل، ونظارات الوقاية.",
        "quality_test_ar": "الفحص الكروماتوغرافي السائل عالي الأداء (RP-HPLC) للتحقق من عدم تحلل مجموعة السيانو (CN).",
        "handling_ar": "يحفظ في مكان جاف وبارد بعيداً عن العوامل المؤكسدة والقلويات القوية.",
    },
    "metformin": {
        "hazard_ar": "مهيج خفيف للجلد والعينين في صورته الخام.",
        "ppe_ar": "معطف المختبر وقفازات واقية.",
        "quality_test_ar": "المعايرة في وسط لا مائي (Non-aqueous Titration) أو القياس الطيفي عند 232 nm.",
        "handling_ar": "شديد الذوبان في الماء في صورة هيدروكلوريد الميتفورمين (Metformin HCl).",
    },
    "caffeine": {
        "hazard_ar": "ضار عند الابتلاع بكميات مركزة (GHS07 — Acute Oral Toxicity Category 4).",
        "ppe_ar": "معطف المختبر، قفازات النتريل، ونظارات السلامة.",
        "quality_test_ar": "اختبار الموريكسيد اللوني للبيورينات (Murexide Test) وقياس درجة الانصهار (235–238 °C).",
        "handling_ar": "قابل للتسامي عند التسخين العالي؛ يستخلص مخبرياً بالمذيبات العضوية ثنائية الطور.",
    },
    "amoxicillin": {
        "hazard_ar": "محسس تنفسي وجلدي قوي (GHS08 — Respiratory & Skin Sensitizer) لمن لديهم حساسية للبنسلينات.",
        "ppe_ar": "معطف المختبر، قفازات مزدوجة، كمامة واقية، والعمل داخل خزانة سحب الغازات (Fume Hood) عند تحضير المعلقات.",
        "quality_test_ar": "المعايرة اليودية أو الكروماتوغرافيا السائلة (HPLC) للتحقق من سلامة حلقة بيتا-لاكتام (β-Lactam Ring).",
        "handling_ar": "حساس للرطوبة والحرارة والأحماض التي تسبب فتح حلقة بيتا-لاكتام وفقدان الفعالية.",
    },
    "omeprazole": {
        "hazard_ar": "مهيج خفيف للعينين والجلد؛ حساس جداً للأوساط الحمضية.",
        "ppe_ar": "معطف المختبر، قفازات النتريل، ونظارات الوقاية.",
        "quality_test_ar": "اختبار الثبات في الأوساط المنظمة (Buffer pH 7.4 vs pH 2.0) والتحليل بـ HPLC.",
        "handling_ar": "يتحلل سريعاً في الأوساط الحمضية؛ لذلك يُحضر صيدلانياً في كبسولات مغلفة معوياً (Enteric-coated).",
    },
}


def build_pharmacology_section(entity: dict[str, Any]) -> dict[str, Any]:
    """Builds the pharmacology block attached to drug profiles in Explore & Understand."""
    pharm = dict(entity.get("pharmacology_details", {}))
    smiles = entity.get("canonical_smiles", "")
    rdkit_metrics = compute_rdkit_molecular_metrics(smiles) if smiles else None
    key = entity.get("key", "")
    prelab = PHARMACY_PRELAB_NOTES.get(
        key,
        {
            "hazard_ar": "مادة دوائية فعالة حيوياً (Active Pharmaceutical Ingredient — API): يلزم تجنب الاستنشاق أو التلامس المباشر.",
            "ppe_ar": "معطف المختبر (Lab Coat)، قفازات النتريل (Nitrile Gloves)، ونظارات الوقاية (Safety Goggles).",
            "quality_test_ar": "التحقق من الهوية والنقاوة عبر مطابقة درجة الانصهار والتحليل الطيفي والكروماتوغرافي (USP / BP Pharmacopoeia).",
            "handling_ar": "تُوزن بدقة في بيئة جافة ونظيفة مع الالتزام ببروتوكول السلامة المخبرية لطلاب الصيدلة.",
        },
    )

    return {
        "therapeutic_class_ar": pharm.get("therapeutic_class_ar", "مادة دوائية نشطة حيوياً (Active Drug Substance)"),
        "indication_ar": pharm.get("indication_ar", "يستخدم وفق الاستطبابات الدوائية المعتمدة"),
        "target_protein_ar": pharm.get("target_protein_ar", "هدف بروتيني جزيئي (Molecular Target)"),
        "mechanism_of_action_ar": pharm.get("mechanism_of_action_ar", "يرتبط بالهدف الجزيئي لتعديل المسار الفسيولوجي."),
        "documented_bioactivity_ar": pharm.get("documented_bioactivity_ar", "موثق في قاعدة بيانات ChEMBL"),
        "approval_status_ar": pharm.get("approval_status_ar", "مسجل في قواعد البيانات الدوائية المعتمدة"),
        "pdb_complex_id": pharm.get("pdb_complex_id"),
        "calculated_drug_descriptors": rdkit_metrics,
        "descriptors_available": rdkit_metrics is not None,
        "descriptors_status_ar": (
            "تم حساب الخصائص الجزيئية الدوائية حتمياً من البنية الكيميائية عبر RDKit."
            if rdkit_metrics is not None
            else "الخصائص الجزيئية الدوائية المحسوبة (MW, LogP, HBD, HBA, TPSA) غير متاحة حالياً لعدم توفر محرك التحليل البنيوي (RDKit)؛ يلتزم النظام بعدم عرض قيم افتراضية."
        ),
        "prelab_safety_and_qc": prelab,
        "retrieval_provenance": build_provenance_tag(
            OP_SCIENTIFIC_RETRIEVAL,
            sources=["ChEMBL", "PubChem"],
            notes_ar="البيانات الدوائية والنشاط الحيوي مسترجعة من السجلات المرجعية الموثقة وليست تنبؤاً حاسوبياً.",
        ),
        "calculation_provenance": build_provenance_tag(
            OP_SCIENTIFIC_CALCULATION,
            sources=["RDKit Chemistry Engine"] if rdkit_metrics is not None else [],
            notes_ar=(
                "الخصائص الجزيئية الدوائية (MW, LogP, HBD, HBA, TPSA, Lipinski Rule of Five) محسوبة حتمياً من البنية الكيميائية."
                if rdkit_metrics is not None
                else "تعذر حساب الخصائص الدوائية لعدم توفر محرك RDKit؛ لم يتم توليد أي قيم افتراضية."
            ),
        ),
    }


PHARMACOLOGY_EDUCATIONAL_DISCLAIMER_AR = (
    "تنويه تعليمي: جميع المعلومات في قسم علم الأدوية (Pharmacology) مخصصة للتعليم الأكاديمي لطلاب الصيدلة فقط، "
    "ولا تتضمن تداخلات دوائية أو حساب جرعات أو وصفات أو اقتراحات علاجية، ولا تُعد بديلاً عن المراجع السريرية المعتمدة."
)

PHARMACOLOGY_EDUCATIONAL_DISCLAIMER_EN = (
    "Educational Notice: All content in the Pharmacology section is strictly for academic pharmacy education. "
    "It does not include drug interactions, dosing calculations, prescriptions, or clinical treatment advice."
)

PHARMACOLOGY_SCOPE_NOTE_AR = (
    "يقتصر هذا القسم حالياً على الأساسيات التعليمية الأربع لعلم الأدوية استناداً إلى السجلات الدوائية الموثقة محلياً فقط "
    "(ChEMBL وPubChem). في حال عدم توفر دواء معين ضمن السجل الحالي، يوضّح النظام ذلك صراحةً دون عرض بيانات وهمية."
)

PHARMACOLOGY_SCOPE_NOTE_EN = (
    "This section is intentionally limited to four educational pharmacology fundamentals backed by locally verified "
    "records (ChEMBL and PubChem). If a drug is not yet in the verified catalog, the platform states this clearly "
    "instead of generating placeholder results."
)

# Strictly scoped to the 4 foundational educational pillars for pharmacy students.
PHARMACOLOGY_PILLARS: list[dict[str, str]] = [
    {
        "code": "classification",
        "title_ar": "1. تصنيف الأدوية (Drug Classification)",
        "title_en": "1. Drug Classification",
        "desc_ar": "تصنيف الأدوية المتوفرة إلى مجموعات دوائية أساسية واضحة لتسهيل الفهم والمقارنة لطلاب الصيدلة.",
        "desc_en": "Organizing available medicines into clear basic pharmacological classes for pharmacy students.",
        "status": "active",
        "sources": "ChEMBL, PubChem, Curated Scientific Catalog",
    },
    {
        "code": "mechanism_of_action",
        "title_ar": "2. آلية العمل (Mechanism of Action)",
        "title_en": "2. Mechanism of Action",
        "desc_ar": "شرح مبسط وواضح لكيفية عمل الدواء داخل الجسم والهدف الحيوي الذي يؤثر عليه.",
        "desc_en": "Simplified explanation of how each drug acts in the body and its primary biological target.",
        "status": "active",
        "sources": "ChEMBL, Curated Scientific Catalog",
    },
    {
        "code": "therapeutic_uses",
        "title_ar": "3. الاستخدامات العلاجية العامة (Therapeutic Uses)",
        "title_en": "3. Therapeutic Uses",
        "desc_ar": "عرض الاستخدامات العلاجية العامة الموثقة للدواء لأغراض الفهم الأكاديمي فقط دون توصيات أو وصفات.",
        "desc_en": "General documented therapeutic uses for academic study only, without prescriptions or dosing.",
        "status": "active",
        "sources": "ChEMBL, Curated Scientific Catalog",
    },
    {
        "code": "basic_drug_info",
        "title_ar": "4. المعلومات التعريفية الأساسية (Basic Drug Information)",
        "title_en": "4. Basic Drug Information",
        "desc_ar": "المعلومات التعريفية الموثقة المتوفرة فقط: الاسم العلمي، الصيغة الكيميائية، الكتلة المولية، اسم IUPAC، ومعرفات ChEMBL وPubChem.",
        "desc_en": "Available verified identifiers only: generic name, chemical formula, molar mass, IUPAC name, and ChEMBL/PubChem IDs.",
        "status": "active",
        "sources": "PubChem, ChEMBL",
    },
]

# Basic pharmacological groups for the verified drugs in LOCAL_SCIENTIFIC_CATALOG.
PHARMACOLOGY_DRUG_CLASSES: dict[str, dict[str, Any]] = {
    "analgesics_nsaids": {
        "class_id": "analgesics_nsaids",
        "name_ar": "مسكنات الألم وخافضات الحرارة ومضادات الالتهاب غير الستيرويدية",
        "name_en": "Analgesics, Antipyretics & NSAIDs",
        "summary_ar": "أدوية تُستخدم لتخفيف الألم وخفض الحرارة، ويشمل بعضها تثبيط الالتهاب عبر إنزيمات الأكسدة الحلقية (COX).",
        "summary_en": "Agents used for pain relief and fever reduction, with NSAIDs also reducing inflammation via COX inhibition.",
        "drug_keys": ("aspirin", "ibuprofen", "paracetamol"),
    },
    "antidiabetics": {
        "class_id": "antidiabetics",
        "name_ar": "أدوية السكري الفموية",
        "name_en": "Oral Antidiabetic Agents",
        "summary_ar": "أدوية تساعد في ضبط مستوى الجلوكوز في الدم في داء السكري من النوع الثاني بآليات مختلفة مثل البيغوانيدات ومثبطات DPP-4.",
        "summary_en": "Oral agents that help regulate blood glucose in type 2 diabetes via pathways such as biguanides and DPP-4 inhibition.",
        "drug_keys": ("metformin", "sitagliptin", "vildagliptin"),
    },
    "antibiotics": {
        "class_id": "antibiotics",
        "name_ar": "المضادات الحيوية (بيتا-لاكتام)",
        "name_en": "Antibiotics (β-Lactam Penicillins)",
        "summary_ar": "أدوية تستهدف بناء الجدار الخلوي البكتيري لمكافحة العدوى البكتيرية.",
        "summary_en": "Antibacterial agents that disrupt bacterial cell-wall synthesis.",
        "drug_keys": ("amoxicillin",),
    },
    "gastrointestinal": {
        "class_id": "gastrointestinal",
        "name_ar": "أدوية الجهاز الهضمي (مثبطات مضخة البروتون)",
        "name_en": "Gastrointestinal Agents (Proton Pump Inhibitors)",
        "summary_ar": "أدوية تقلل إفراز حمض المعدة عبر تثبيط مضخة البروتون في الخلايا الجدارية.",
        "summary_en": "Agents that reduce gastric acid secretion by inhibiting the parietal cell proton pump.",
        "drug_keys": ("omeprazole",),
    },
    "cns_stimulants": {
        "class_id": "cns_stimulants",
        "name_ar": "منبهات الجهاز العصبي المركزي",
        "name_en": "Central Nervous System (CNS) Stimulants",
        "summary_ar": "مواد تزيد اليقظة وتقلل الشعور بالتعب عبر حجب مستقبلات الأدينوزين في الجهاز العصبي المركزي.",
        "summary_en": "Substances that promote alertness by antagonizing central adenosine receptors.",
        "drug_keys": ("caffeine",),
    },
}

_DRUG_KEY_TO_CLASS_ID: dict[str, str] = {
    drug_key: class_id
    for class_id, meta in PHARMACOLOGY_DRUG_CLASSES.items()
    for drug_key in meta["drug_keys"]
}


def _normalize_drug_record(raw: dict[str, Any]) -> dict[str, Any]:
    """Converts a verified LOCAL_SCIENTIFIC_CATALOG drug record into the simplified 4-pillar format."""
    key = str(raw.get("key", "")).strip().lower()
    pharm = dict(raw.get("pharmacology_details") or {})
    class_id = _DRUG_KEY_TO_CLASS_ID.get(key, "other")
    class_meta = PHARMACOLOGY_DRUG_CLASSES.get(
        class_id,
        {
            "class_id": "other",
            "name_ar": "مجموعة دوائية أخرى",
            "name_en": "Other Drug Class",
            "summary_ar": "مادة دوائية موثقة في السجل المحلي.",
            "summary_en": "Documented drug substance in the local catalog.",
        },
    )

    sources = [s for s in (raw.get("sources") or []) if s != "RDKit Chemistry Engine"]
    if not sources:
        sources = ["ChEMBL", "PubChem"]

    brand_names = [b for b in (raw.get("brand_names") or []) if isinstance(b, str) and b.strip()]
    chembl_id = raw.get("chembl_id") or None
    pubchem_cid = raw.get("pubchem_cid") or None
    iupac_name = raw.get("iupac_name") or None
    formula = raw.get("symbol_or_formula") or None
    molar_mass = raw.get("molar_mass")
    approval_status = pharm.get("approval_status_ar") or None

    return {
        "key": key,
        "name_ar": raw.get("name_ar") or raw.get("name_en") or key,
        "name_en": raw.get("name_en") or key.title(),
        "drug_classification": {
            "class_id": class_meta["class_id"],
            "class_name_ar": class_meta["name_ar"],
            "class_name_en": class_meta["name_en"],
            "therapeutic_class_ar": pharm.get("therapeutic_class_ar") or None,
        },
        "mechanism_of_action": {
            "summary_ar": pharm.get("mechanism_of_action_ar") or None,
            "target_protein_ar": pharm.get("target_protein_ar") or None,
        },
        "therapeutic_uses": {
            "general_uses_ar": pharm.get("indication_ar") or None,
        },
        "basic_drug_info": {
            "formula": formula,
            "molar_mass_g_mol": molar_mass,
            "iupac_name": iupac_name,
            "brand_names": brand_names,
            "chembl_id": chembl_id,
            "pubchem_cid": pubchem_cid,
            "approval_status_ar": approval_status,
        },
        "sources": sources,
        "provenance": build_provenance_tag(
            OP_SCIENTIFIC_RETRIEVAL,
            sources=sources,
            notes_ar="معلومات دوائية تعليمية مسترجعة من السجل المحلي الموثق (ChEMBL وPubChem) دون توليد أو تنبؤ.",
        ),
    }


def get_pharmacology_catalog() -> list[dict[str, Any]]:
    """Returns all verified drug entries from LOCAL_SCIENTIFIC_CATALOG in simplified 4-pillar format."""
    from search.local_catalog import LOCAL_SCIENTIFIC_CATALOG

    records: list[dict[str, Any]] = []
    for entry in LOCAL_SCIENTIFIC_CATALOG:
        if entry.get("entity_type") == ENTITY_DRUG_SUBSTANCE and entry.get("pharmacology_details"):
            records.append(_normalize_drug_record(entry))
    records.sort(key=lambda item: (item["drug_classification"]["class_id"], item["name_en"].lower()))
    return records


def list_pharmacology_classes() -> list[dict[str, Any]]:
    """Returns the basic drug classes populated with live counts from the verified catalog."""
    catalog = get_pharmacology_catalog()
    by_class: dict[str, list[dict[str, Any]]] = {}
    for drug in catalog:
        cid = drug["drug_classification"]["class_id"]
        by_class.setdefault(cid, []).append(drug)

    result: list[dict[str, Any]] = []
    for class_id, meta in PHARMACOLOGY_DRUG_CLASSES.items():
        members = by_class.get(class_id, [])
        if not members:
            continue
        result.append(
            {
                "class_id": class_id,
                "name_ar": meta["name_ar"],
                "name_en": meta["name_en"],
                "summary_ar": meta["summary_ar"],
                "summary_en": meta["summary_en"],
                "drug_count": len(members),
                "drug_keys": [m["key"] for m in members],
            }
        )
    return result


def filter_pharmacology_drugs(
    class_id: str | None = None,
    query: str | None = None,
) -> list[dict[str, Any]]:
    """Filters verified drugs by drug class and/or bilingual search text."""
    drugs = get_pharmacology_catalog()
    norm_class = (class_id or "").strip().lower()
    if norm_class and norm_class != "all":
        drugs = [d for d in drugs if d["drug_classification"]["class_id"] == norm_class]

    norm_query = (query or "").strip().lower()
    if norm_query:
        matched: list[dict[str, Any]] = []
        for d in drugs:
            basic = d["basic_drug_info"]
            cls = d["drug_classification"]
            haystack_parts = [
                d["key"],
                d["name_ar"],
                d["name_en"],
                str(basic.get("formula") or ""),
                str(basic.get("chembl_id") or ""),
                cls.get("class_name_ar") or "",
                cls.get("class_name_en") or "",
                cls.get("therapeutic_class_ar") or "",
                " ".join(basic.get("brand_names") or []),
            ]
            if norm_query in " ".join(haystack_parts).lower():
                matched.append(d)
        drugs = matched

    return drugs


def get_pharmacology_drug_detail(drug_identifier: str) -> dict[str, Any] | None:
    """Retrieves a single verified drug by key, English/Arabic name, or ChEMBL ID."""
    target = (drug_identifier or "").strip().lower()
    if not target:
        return None
    for d in get_pharmacology_catalog():
        basic = d["basic_drug_info"]
        candidates = {
            d["key"].lower(),
            d["name_en"].lower(),
            d["name_ar"].lower(),
            str(basic.get("chembl_id") or "").lower(),
        }
        if target in candidates:
            return d
    return None


def get_pharmacology_overview_data() -> dict[str, Any]:
    """Returns the structured overview payload for the simplified Pharmacology module."""
    catalog = get_pharmacology_catalog()
    classes = list_pharmacology_classes()
    all_sources = sorted({src for d in catalog for src in d["sources"]})

    return {
        "status": "active",
        "status_label_ar": "نشط — أساسيات علم الأدوية التعليمية",
        "status_label_en": "Active — Educational Pharmacology Basics",
        "pillars": PHARMACOLOGY_PILLARS,
        "total_drugs": len(catalog),
        "total_classes": len(classes),
        "classes": classes,
        "sources": all_sources,
        "scope_note_ar": PHARMACOLOGY_SCOPE_NOTE_AR,
        "scope_note_en": PHARMACOLOGY_SCOPE_NOTE_EN,
        "educational_vs_medical_disclaimer_ar": PHARMACOLOGY_EDUCATIONAL_DISCLAIMER_AR,
        "educational_vs_medical_disclaimer_en": PHARMACOLOGY_EDUCATIONAL_DISCLAIMER_EN,
    }
