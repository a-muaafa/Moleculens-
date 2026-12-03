# التوثيق الشامل لمشروع MolecuLens – عدسة الجزيئات

**الاسم:** MolecuLens (عدسة الجزيئات)  
**الشعار:** See Molecules. Understand Science.  
**الفريق التطويري:** BioCode  
**أعضاء الفريق:** أكرم عبد الحكيم، مالك هاني، عبد الرحمن عزيز، باسم محمد، حقاق بن يوسف  
**الترخيص:** MIT License ([LICENSE](../LICENSE))

---

## 1. نظرة عامة على المشروع (Project Overview)

**MolecuLens** هي منصة تعليمية واستكشافية علمية ثنائية اللغة (العربية مع المصطلحات العلمية الإنجليزية) موجّهة لطلاب الصيدلة والكيمياء والعلوم الصحية. تهدف المنصة إلى تهيئة الطالب قبل دخول المختبر (`Pre-Lab Simulation`) ومساعدته على فهم التركيب الجزيئي والتفاعلات الكيميائية والمعايرة الحجمية وحسابات التراكيز وأساسيات علم الأدوية، بالاعتماد على **نواة علمية حتمية وموثقة** تعمل دون إنترنت (`Offline-First`) ولا تختلق أي نتائج أو بيانات غير موثقة.

### المبادئ العلمية والهندسية الأساسية
1. **العمل دون إنترنت أولاً (`Offline-First`):** جميع الوحدات الأساسية والكتالوج المحلي (241 مادة، 152 تفاعلاً، 41 حمضاً، 30 قاعدة، 23 كاشفاً، 9 أدوية موثقة) تعمل بالكامل دون الحاجة لاتصال بالإنترنت، مع مهلة اتصال قصيرة (3 ثوانٍ) وتراجع آمن عند غياب الشبكة.
2. **الشفافية العلمية وعدم الاختلاق:** لا يولّد النظام نواتج تفاعلات وهمية عند غياب الدليل العلمي، ولا يعرض إحداثيات 3D أو محددات ليبينسكي افتراضية عند غياب `RDKit`، ويفصل بوضوح بين السجلات المحلية الموثقة والبيانات المسترجعة خارجياً.
3. **الفصل الصارم بين التعليم والاستشارة الطبية:** جميع المحتويات الدوائية والكيميائية مخصصة للتعليم الأكاديمي فقط، ولا تشمل وصفات طبية أو حساب جرعات أو تداخلات دوائية أو توصيات علاجية.
4. **عزل المنطق العلمي عن واجهة المستخدم:** تجري جميع الحسابات العلمية والتحقق من المدخلات داخل طبقات الـ Backend (`core/`, `chemistry_engine/`, `reaction_engine/`, `titration/`, `calculators/`, `pharmacy/`) وتُعرض جاهزة في واجهة `Streamlit` أو عبر `FastAPI`.

---

## 2. الوحدات والمختبرات الرئيسية (Core Modules)

تضم المنصة ست وحدات تعليمية وعلمية نشطة:

### 2.1 استكشاف المادة (`Explore & Understand`)
- **الملفات الرئيسية:** `frontend/explore_view.py`، `search/search_engine.py`، `entity_profiles/`
- **الوظائف:**
  - بحث موحد ذكي بالعربية والإنجليزية والصيغ الكيميائية و`SMILES` مع تصنيف تلقائي للكيان (عنصر، مركب، دواء، بروتين).
  - استعراض التركيب الذري والخصائص الفيزيائية والكيميائية والبنية ثنائية وثلاثية الأبعاد (`2D & 3D Structure Viewer`).
  - عرض محددات ليبينسكي (`Lipinski Rule of Five`) وبطاقة السلامة وضبط الجودة قبل المختبر (`Pharmacy Pre-Lab Safety & QC Protocol`) للأدوية.
  - تفسير علمي متدرج بمستويين (طالب / جامعي متقدم) مدعوم بالمساعد العلمي (`education/ai_assistant.py`) المرتبط بالبيانات الفعلية فقط.

### 2.2 مختبر التفاعلات الكيميائية (`Reaction Lab`)
- **الملفات الرئيسية:** `frontend/reaction_lab_view.py`، `reaction_engine/`
- **الوظائف:**
  - إدخال حر لمادتين أو أكثر (حتى 6 متفاعلات) مع توقع التفاعل وفق 3 مستويات دليل صريحة: `documented` (موثّق بمرجع من سجل الـ 152 تفاعلاً)، `rule_inferred` (مستنتج من إحدى القواعد الكيميائية الـ 13)، أو `insufficient_evidence` (غياب أدلة كافية دون اختلاق نواتج).
  - فحص حالات عدم التفاعل الصريحة (`No Reaction`) قبل الاستنتاج القواعدي، ودعم التصفية حسب المجال الكيميائي (`domain`).
  - موازنة جبرية دقيقة، تدقيق حفظ الذرات والشحنة، استخراج المعادلة الأيونية الصافية والأيونات المتفرجة، وحساب المتفاعل المحدد والفائض والمردود النظري.
  - تمثيل بصري لمراحل التجربة الأربع (`visualizer.py`)، تحليل سيناريوهات ماذا لو (`what_if.py`)، وتصدير تقرير التجربة بصيغتي **PDF** و**HTML** (`report_generator.py`).

### 2.3 الذكاء الجزيئي (`Molecular Intelligence`)
- **الملفات الرئيسية:** `frontend/molecular_intelligence_view.py`، `chemistry_engine/molecular_intelligence.py`
- **الوظائف:**
  - حساب بصمات مورغان (`Morgan Fingerprints`) ومعامل تشابه تانيموتو (`Tanimoto Similarity`) للبحث عن المركبات المشابهة بنيوياً.
  - محرر التعديل البنيوي الافتراضي (`in silico`) عبر `SMARTS` مع فحوصات التكافؤ والاستقرار وحساب الفروق الفيزيوكيميائية (`ΔMW, ΔcLogP, ΔTPSA, ΔHBD, ΔHBA`).
  - فصل حساب `Wildman-Crippen cLogP` الحتمي عن نماذج `Ridge QSAR` و`Hybrid Residual QSAR` المُقيّمة عبر Holdout و5-Fold CV وScaffold Split وLeave-One-Chemical-Class-Out (LOCO) على 120 مركباً مرجعياً.

### 2.4 مختبر المعايرة الافتراضي (`Titration Lab`)
- **الملفات الرئيسية:** `frontend/titration_view.py`، `titration/titration_engine.py`، `titration/acid_base_catalog.py`
- **الوظائف:**
  - قاعدة بيانات تضم **41 حمضاً** و**30 قاعدة** و**23 كاشفاً لونياً** بكتل مولية محسوبة من أوزان IUPAC القياسية.
  - حل معادلات الاتزان الكيميائي (`Charge/Mass Balance`) مع دعم الأحماض والقواعد متعددة البروتونات، وتغير $K_w(T)$ بالحرارة، وتصحيح الفعالية (`Davies`)، وحساب سعة المحلول المنظم (`Van Slyke Buffer Capacity`).
  - اختيار تلقائي للكاشف اللوني المناسب، والتمييز بين نقطة التكافؤ ونقطة النهاية، و5 تجارب جاهزة تعمل دون إنترنت، وتصدير تقرير PDF.

### 2.5 حاسبة التراكيز وإعداد المحاليل (`Concentration Lab`)
- **الملفات الرئيسية:** `frontend/concentration_view.py`، `calculators/concentration_calculator.py`
- **الوظائف:**
  - حساب المولارية (`M`)، العيارية (`N`)، النسب المئوية (`% w/w`, `% w/v`, `% v/v`)، أجزاء المليون والمليار (`ppm`, `ppb`)، وقانون التخفيف ($C_1 V_1 = C_2 V_2$).
  - توليد خطوات تحضير مخبرية عملية للمحاليل.

### 2.6 أساسيات علم الأدوية (`Pharmacology`)
- **الملفات الرئيسية:** `frontend/pharmacology_view.py`، `pharmacy/pharmacology_module.py`
- **النطاق التعليمي المبسط (4 محاور فقط):**
  1. **Drug Classification (تصنيف الأدوية):** تصفية واستعراض الأدوية الموثقة ضمن 5 مجموعات دوائية أساسية (المسكنات ومضادات الالتهاب غير الستيرويدية، أدوية السكري الفموية، المضادات الحيوية بيتا-لاكتام، أدوية الجهاز الهضمي مثبطات مضخة البروتون، ومنبهات الجهاز العصبي المركزي).
  2. **Mechanism of Action (آلية العمل):** شرح مبسط لكيفية عمل الدواء داخل الجسم والهدف الحيوي المستهدف.
  3. **Therapeutic Uses (الاستخدامات العلاجية العامة):** الاستخدامات العلاجية العامة الموثقة لأغراض الدراسة الأكاديمية فقط.
  4. **Basic Drug Information (المعلومات التعريفية الأساسية):** الاسم العلمي، الصيغة الكيميائية، الكتلة المولية، اسم IUPAC، الأسماء التجارية الشائعة (إن وجدت)، حالة الاعتماد، ومعرفات `ChEMBL` و`PubChem`.
- **حدود القسم الصريحة:** لا يتضمن القسم تداخلات دوائية، ولا حساب جرعات، ولا وصفات أو اقتراحات علاجية، ولا ذكاءً اصطناعياً إضافياً. يغطي السجل المحلي الموثق حالياً **9 أدوية** (`Aspirin`, `Ibuprofen`, `Paracetamol`, `Metformin`, `Sitagliptin`, `Vildagliptin`, `Amoxicillin`, `Omeprazole`, `Caffeine`)، ويوضّح النظام صراحةً عند غياب أي دواء أو حقل فرعي دون عرض نتائج وهمية.

---

## 3. البنية المعمارية وهيكل المجلدات (Architecture & Project Structure)

يتبع المشروع بنية طبقية واضحة:
`UI / HTTP Request → Validators & Security → MolecuLensAPI Service → Scientific Engines → Repositories & Local DB → External Integrations`

```text
MolecuLens/
├── app.py                     # نقطة الدخول الرئيسية لواجهة Streamlit والتنقل بين الأقسام الستة
├── api/
│   └── server.py              # خادم REST API باستخدام FastAPI
├── config/
│   └── settings.py            # الإعدادات العامة، الروابط الخارجية، المهل الزمنية، والتنويهات العلمية
├── core/
│   ├── api_contract.py        # عقد الـ API الموحد (MolecuLensAPI) وغلاف الاستجابة القياسي
│   ├── orchestrator.py        # المنسق العلمي الموحد (MolecuLensCore)
│   ├── schemas.py             # هياكل البيانات ووسوم إسناد المصادر (Provenance)
│   ├── validators.py          # التحقق من صحة المدخلات العلمية والبحثية
│   └── security.py            # الحماية من XSS وSSRF وتطهير البيانات الخارجية
├── search/
│   ├── local_catalog.py       # السجل العلمي المحلي (241 مادة موثقة)
│   ├── catalog_extended.py    # بيانات المركبات والأدوية الموسعة
│   ├── search_engine.py       # محرك البحث الذكي وكبح الطلبات الشبكية (Debounce)
│   ├── normalizer.py          # تطبيع الأسماء والصيغ العربية والإنجليزية
│   └── entity_classifier.py   # تصنيف الكيانات تلقائياً (عنصر/مركب/دواء/بروتين)
├── data_integrations/
│   ├── data_manager.py        # إدارة التكامل بين السجل المحلي والمصادر الخارجية
│   ├── local_db.py            # قاعدة البيانات المحلية SQLite وفهرس المرادفات
│   ├── cache_store.py         # ذاكرة تخزين مؤقت LRU آمنة للخيوط مع خيار الحفظ على القرص
│   ├── http_client.py         # عميل HTTP بمهلة 3 ثوانٍ وإعادة محاولة محكومة وفشل سريع لـ SSL
│   └── *_client.py            # عملاء PubChem, ChEMBL, ChEBI, UniProt, PDB, Rhea, ORD
├── chemistry_engine/
│   ├── structure_analyzer.py  # تحليل البنية 2D/3D ومحددات ليبينسكي (RDKit + بديل Python شفاف)
│   ├── _rdkit_fallback.py     # بديل Python صريح عند غياب RDKit الأصلي
│   ├── molecular_intelligence.py # بصمات مورغان، التعديل البنيوي الافتراضي، ونماذج QSAR
│   ├── formula_analyzer.py    # تحليل الصيغ الكيميائية والكتل المولية
│   ├── physicochemical.py     # الحسابات الفيزيوكيميائية
│   └── periodic_table.py      # بيانات الجدول الدوري (118 عنصراً)
├── reaction_engine/           # محرك التفاعلات (التوقع، الموازنة، الستوكيومتري، What-If، التدقيق، التقارير)
├── titration/                 # محرك المعايرة الحجمية وقاعدة الأحماض والقواعد والكواشف
├── calculators/               # حاسبة التراكيز وإعداد المحاليل
├── pharmacy/
│   └── pharmacology_module.py # وحدة أساسيات علم الأدوية (التصنيف، آلية العمل، الاستخدامات، المعلومات الأساسية)
├── biology/                   # وحدة البروتينات والجزيئات الحيوية
├── entity_profiles/           # بناء الملفات العلمية للعناصر والمركبات والأدوية والبروتينات
├── education/                 # المساعد العلمي ثلاثي الطبقات ومحرك الشرح المتدرج
├── frontend/                  # واجهات Streamlit لجميع الأقسام والأنماط الموحدة (styles.py)
├── scripts/                   # سكربتات التقييم (evaluate_logp.py وbenchmark_rdkit_parity.py)
├── docs/                      # التوثيق الشامل وعقد الـ API
└── tests/                     # 23 ملف اختبار آلي تغطي النواة العلمية والـ API والواجهة والأمان
```

---

## 4. واجهة برمجة التطبيقات (REST API & Backend Contract)

يوفر الخادم `api/server.py` (المبني على FastAPI) نقاط النهاية التالية المرتبطة مباشرة بعقد `core/api_contract.py` (التفاصيل الكاملة للغلاف القياسي ورموز الحالة في [docs/API_CONTRACT.md](./API_CONTRACT.md)):

| المسار (`Endpoint`) | الطريقة | الوظيفة |
|---|---|---|
| `/api/v1/health` | `GET` | فحص صحة الخادم وحالة العمل دون إنترنت ومحرك الكيمياء (`RDKit` أو البديل) |
| `/api/v1/explore?q=...` | `GET` | البحث الموحد وبناء الملف العلمي الكامل لمادة |
| `/api/v1/reactions/predict` | `POST` | توقع التفاعل الكيميائي لـ 2–6 متفاعلات مع دعم التصفية بالمجال (`domain`) |
| `/api/v1/titration/simulate` | `POST` | محاكاة منحنى المعايرة وحساب pH الاتزان الدقيق |
| `/api/v1/molecular/logp` | `POST` | حساب `Wildman-Crippen cLogP` وتقييم نموذج `QSAR` لـ `SMILES` |
| `/api/v1/pharmacology/overview` | `GET` | نظرة عامة على قسم أساسيات علم الأدوية (المحاور الـ 4 والمجموعات الدوائية والمصادر) |
| `/api/v1/pharmacology/drugs` | `GET` | استعراض وتصفية الأدوية الموثقة حسب `class_id` أو البحث النصي `q` |
| `/api/v1/pharmacology/drugs/{drug_key}` | `GET` | استرجاع البطاقة التعليمية الموثقة لدواء محدد (`404` إذا لم يكن موثقاً) |
| `/api/v1/audit/scientific` | `GET` | تقرير التدقيق العلمي الآلي لسجل التفاعلات والقواعد |

---

## 5. التثبيت والتشغيل والاختبار (Setup, Running & Testing)

### 5.1 تشغيل واجهة المنصة (`Streamlit`)
```bash
python -m venv .venv
source .venv/bin/activate        # في Windows: .venv\Scripts\activate
pip install -r requirements.txt
streamlit run app.py
```

### 5.2 تشغيل خادم الـ REST API (`FastAPI`)
```bash
uvicorn api.server:app --host 0.0.0.0 --port 8000
```
بعد التشغيل، تتوفر وثائق OpenAPI التفاعلية على `http://localhost:8000/docs`.

### 5.3 التشغيل عبر Docker
```bash
docker build -t moleculens:latest .
docker run -p 8501:8501 moleculens:latest
```

### 5.4 تشغيل الاختبارات الآلية وسكربتات التقييم
```bash
# تشغيل جميع الاختبارات عبر pytest
pytest -v

# تشغيل اختبارات قسم علم الأدوية والوضع المحلي والتحصين العلمي عبر unittest
python -m unittest tests/test_pharmacology.py tests/test_offline_and_caching.py tests/test_scientific_hardening_v33.py -v

# إعادة إنتاج تقييم نموذج LogP واختبار مطابقة RDKit
python scripts/evaluate_logp.py
python scripts/benchmark_rdkit_parity.py
```


---

## 5.5 متغيرات البيئة والإعدادات (`config/settings.py` & `.env.example`)

| المتغير | القيمة الافتراضية | الوصف |
|---|---|---|
| `ALLOW_EXTERNAL_NETWORK` | `true` (و`false` في وضع Offline الصارم) | تفعيل أو إيقاف الاستعلام من المصادر الخارجية (`PubChem`, `ChEMBL`, `UniProt`, `PDB`, `Rhea`, `ORD`) |
| `EXTERNAL_API_TIMEOUT_SECONDS` | `3` | المهلة القصوى للاتصال بالخدمات الخارجية بالثواني لمنع الانتظار الطويل |
| `EXTERNAL_API_MAX_RETRIES` | `2` | عدد محاولات إعادة الاتصال المحدودة عند أخطاء الشبكة العابرة (مع فشل سريع لأخطاء SSL) |
| `CACHE_TTL_SECONDS` | `3600` | مدة صلاحية السجل في ذاكرة التخزين المؤقت (`LRU Cache`) بالثواني |
| `CACHE_MAX_ENTRIES` | `512` | الحد الأقصى لعدد السجلات المخزّنة مؤقتاً في الذاكرة |
| `SHOW_EXPERIMENTAL_PHARMACOLOGY` | `false` | إبقاء الميزات التجريبية غير المنفذة في علم الأدوية معطّلة (لا يؤثر على قسم أساسيات علم الأدوية النشط) |

### ملاحظات الشفافية العلمية حول `RDKit Fallback` ومجال انطباق `QSAR`
- **`Pure-Python Fallback (v1.1)`:** يُستخدم فقط عند غياب مكتبة `RDKit` الأصلية. تحسّن حساب `HBA` لتطبيق استثناءات قواعد Lipinski/RDKit، وتوسم البصمة الدائرية صراحةً بأنها تقريب `fallback_circular_md5_approx` (`is_exact_rdkit_morgan = False`) وليست مطابقة بت-لبت لبصمات Morgan في RDKit الأصلي.
- **مجال انطباق `QSAR` الخماسي:** تفرّق استجابة `evaluate_logp_prediction` صراحةً بين `valid_smiles` / `invalid_smiles` وبين `inside_applicability_domain` و`borderline` و`outside_applicability_domain` مع سرد الأسباب (الكتلة المولية، عدد الذرات الثقيلة، ومعامل الرافعة `Leverage h`).

---

## 6. المصادر العلمية والتوثيق المرتبط (References & Related Docs)

- **عقد واجهة البرمجة (API Contract):** [docs/API_CONTRACT.md](./API_CONTRACT.md)
- **المصادر العلمية والتراخيص:** [SOURCES_AND_LICENSES.md](../SOURCES_AND_LICENSES.md)
- **سجل التغييرات:** [CHANGELOG.md](../CHANGELOG.md)
- **دليل العرض والهاكاثون:** [HACKATHON.md](../HACKATHON.md)
