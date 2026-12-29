# VaR-FlOW

# Complete A-to-Z Master Guide: NGS Clinical Variant Triage & Decision-Support Platform

> **Disclaimer:** *Research & Educational Decision-Support Only.* This platform demonstrates reproducible bioinformatics pipeline orchestration, REST API design, MySQL modeling, Docker containerization, explainable ACMG/AMP + ClinGen point-based scoring, audit logging, and ClinVar re-analysis. It is **not** certified or intended for standalone clinical diagnosis.

---

## Table of Contents

1. [A. Executive Overview](#a-executive-overview)
2. [B. Problem Statement, Goal & SMART Objectives](#b-problem-statement-goal--smart-objectives)
3. [C. Complete Technology Stack & Why Each Tool Matters](#c-complete-technology-stack--why-each-tool-matters)
4. [D. End-to-End Architecture & Data Flow](#d-end-to-end-architecture--data-flow)
5. [E. NGS Concepts & Bioinformatics Pipeline Steps](#e-ngs-concepts--bioinformatics-pipeline-steps)
6. [F. Workflow Orchestration: Nextflow DSL2 vs Snakemake](#f-workflow-orchestration-nextflow-dsl2-vs-snakemake)
7. [G. Core Genomic File Formats Explained](#g-core-genomic-file-formats-explained)
8. [H. Database Design: MySQL 8 & SQLite Fallback](#h-database-design-mysql-8--sqlite-fallback)
9. [I. ACMG/AMP & ClinGen Bayesian Point-Based Engine](#i-acmgamp--clingen-bayesian-point-based-engine)
10. [J. REST APIs, FastAPI vs Flask & Endpoint Reference](#j-rest-apis-fastapi-vs-flask--endpoint-reference)
11. [K. ClinVar Re-analysis Diff Engine](#k-clinvar-re-analysis-diff-engine)
12. [L. Streamlit Interactive Dashboard Guide](#l-streamlit-interactive-dashboard-guide)
13. [M. Docker & Docker Compose Explained](#m-docker--docker-compose-explained)
14. [N. Where HTML, CSS, JavaScript, Node.js & PHP Fit](#n-where-html-css-javascript-nodejs--php-fit)
15. [O. Testing, Benchmarking & Verified Results](#o-testing-benchmarking--verified-results)
16. [P. Step-by-Step Setup & Run Guide](#p-step-by-step-setup--run-guide)
17. [Q. Honest Limitations & High-Value Extensions](#q-honest-limitations--high-value-extensions)
18. [R. 12-Week Learning Plan Mapped to This Repo](#r-12-week-learning-plan-mapped-to-this-repo)
19. [S. Troubleshooting, FAQ & A-to-Z Glossary](#s-troubleshooting-faq--a-to-z-glossary)

---

## A. Executive Overview

This project is an end-to-end **Next-Generation Sequencing (NGS) Variant Triage & Decision-Support Platform** built around a realistic **Targeted Gene Panel** scenario (genes such as *BRCA1*, *BRCA2*, *TP53*, *PALB2*, *ATM*, and *CHEK2*).

It connects **five layers** cleanly:

1. **Workflow Layer:** Reproducible bioinformatics pipelines (**Nextflow DSL2** primary + **Snakemake** companion).
2. **Data Layer:** Normalized relational storage (**MySQL 8** via Docker, with **SQLite** local fallback).
3. **Rule Engine Layer:** Transparent **ACMG/AMP + ClinGen Tavtigian (2020) Bayesian point-based scoring** + **ClinVar re-analysis diffing**.
4. **API Layer:** Typed, validated **FastAPI REST service** with auto-generated OpenAPI/Swagger documentation.
5. **Presentation Layer:** Interactive **Streamlit dashboard** supporting QC review, filtering, human-in-the-loop curation with immutable audit logs, re-analysis tracking, and benchmarking.

---

## B. Problem Statement, Goal & SMART Objectives

### Problem Statement
Small and mid-sized research or genomics labs often analyze NGS variants using ad-hoc shell scripts and manual spreadsheets. That approach causes four major issues:
- **Poor reproducibility:** Tool and reference database versions change silently between runs.
- **Opaque scoring:** Reviewers cannot easily see *why* a variant was labeled Pathogenic, VUS, or Benign.
- **No audit trail:** Manual overrides happen in Excel with no reviewer name, rationale, or timestamp.
- **Missed re-classifications:** When ClinVar releases updates, previously classified VUS variants are rarely re-scanned systematically.

### Primary Goal
Build a **reproducible, containerized, auditable, and explainable** NGS variant triage platform that converts sequencing reads (`FASTQ`) or annotated `VCF` files into structured, reviewable variant reports with human-in-the-loop control.

### SMART Objectives
| # | Objective | How This Project Achieves It |
| :--- | :--- | :--- |
| 1 | **Reproducibility** | Docker Biocontainers + Nextflow DSL2 configs pin tool versions and output execution traces/reports. |
| 2 | **Turnaround Efficiency** | Pure-Python VCF ETL + automated rule engine classify panel variants in seconds instead of hours of manual lookup. |
| 3 | **Traceability & Auditability** | Every sample stores `pipeline_version`, `clinvar_version`, and `gnomad_version`; every review writes an immutable `review_audit_logs` record. |
| 4 | **Explainability** | Each classification lists exact triggered ACMG/AMP codes, point weights, source (`auto` vs `clinvar_ref`), and human-readable rationale. |
| 5 | **Proactive Re-analysis** | Uploading a newer ClinVar CSV compares old vs new significance and logs every classification shift in `reanalysis_events`. |
| 6 | **Measured Validation** | `benchmark_clinvar.py` reports 5-tier concordance, P/LP sensitivity, P/LP specificity, and a confusion matrix against a truth-set fixture. |

---

## C. Complete Technology Stack & Why Each Tool Matters

Every topic you asked to learn maps cleanly either into the **core production stack** or into a clearly scoped **companion/extension role** (avoiding messy over-engineering in a single codebase):

| Topic | Role in This Project | Repository Location |
| :--- | :--- | :--- |
| **Nextflow (DSL2)** | Primary scalable NGS pipeline (`FASTQ → annotated VCF`) | `pipelines/nextflow/` |
| **Snakemake** | Companion post-calling QC filtering & cohort summary | `pipelines/snakemake/` |
| **Docker & Compose** | Containerized bioinformatics tools + `MySQL + FastAPI + Streamlit` stack | `docker-compose.yml`, `*/Dockerfile` |
| **MySQL 8** | Production relational database for variants, evidence & audit logs | `database/init.sql`, `backend/app/models.py` |
| **REST APIs** | HTTP/JSON contract connecting pipelines, DB, and UI | `backend/app/main.py` |
| **FastAPI** | Primary Python REST backend (async-ready, Pydantic validation, Swagger UI) | `backend/app/` |
| **Flask** | Alternative lightweight Python API framework (compared in Section J) | Conceptual comparison |
| **ACMG/AMP Classification** | Explainable Bayesian point-based triage & ClinVar re-analysis | `backend/app/acmg_engine.py`, `reanalysis.py` |
| **Streamlit** | Rapid interactive dashboard for variant exploration, curation & charts | `dashboard/app.py` |
| **HTML, CSS, JavaScript** | Optional custom browser frontend consuming the same FastAPI REST API | Extension guide (Section N) |
| **Node.js / PHP** | Alternative backend stacks for custom web portals (compared in Section N) | Extension guide (Section N) |

---

## D. End-to-End Architecture & Data Flow

```mermaid
flowchart TD
    A["Input: Paired FASTQ Reads\n(samplesheet.csv)"] --> B["Nextflow DSL2 Pipeline\n(pipelines/nextflow/main.nf)"]
    subgraph NF["Biocontainers (Docker)"]
        B --> C1["FASTQC\nRaw Read QC"]
        B --> C2["BWA_ALIGN_SORT\nAlign, Sort, Index, Flagstat"]
        C2 --> C3["BCFTOOLS_CALL\nVariant Calling & DP/QUAL Filter"]
        C3 --> C4["SNPEFF_ANNOTATE\nGene & Consequence Annotation"]
        C1 --> C5["MULTIQC\nAggregated QC Report"]
        C2 --> C5
    end

    C4 --> D["Snakemake Companion\n(Rare Filter, QC JSON, Cohort CSV)"]
    C4 --> E["FastAPI REST Backend\nPOST /api/v1/samples/ingest-vcf"]
    F["Demo/Custom Annotated VCF\n(sample_panel.vcf)"] --> E

    subgraph BE["Backend Core (backend/app/)"]
        E --> G["vcf_parser.py\nPure-Python VCF ETL"]
        G --> H["acmg_engine.py\nBayesian Point Scoring"]
        I["reanalysis.py\nClinVar Release Diff Engine"]
    end

    H --> J[("MySQL 8 Database\n(SQLite Local Fallback)")]
    J <--> I
    J <--> K["FastAPI REST Endpoints\n(/variants, /review, /benchmark, /export)"]
    K <--> L["Streamlit Dashboard\n(5 Interactive Tabs)"]
    K -.-> M["Optional Web Client\n(HTML/CSS/JS + Node.js or PHP)"]
```

### Complete Lifecycle of One Variant
1. **Sequencing Reads (`FASTQ`)** enter `main.nf` via `data/sample/samplesheet.csv`.
2. **Quality Control & Alignment:** `FastQC` checks read quality; `BWA-MEM2` maps reads to `GRCh38` reference; `samtools` sorts, indexes, and records `flagstat` metrics.
3. **Variant Calling:** `bcftools mpileup` + `bcftools call` identifies SNVs/indels; `bcftools filter` keeps records meeting `QUAL >= 30` and `DP >= 20`.
4. **Annotation:** `SnpEff` adds gene symbol, molecular consequence, HGVS coding/protein changes (alongside database annotations such as ClinVar/gnomAD/REVEL/SpliceAI).
5. **Ingestion (ETL):** `API_INGEST` (or manual upload in Streamlit) sends the VCF to `POST /api/v1/samples/ingest-vcf`. `vcf_parser.py` normalizes INFO tags into Python dicts.
6. **Scoring:** `acmg_engine.py` evaluates every ACMG/AMP rule, sums Bayesian points, assigns a 5-tier class, and stores every triggered evidence item in `acmg_evidence`.
7. **Review & Audit:** A curator inspects the variant in Streamlit, confirms or overrides the class with rationale, and writes an immutable entry to `review_audit_logs`.
8. **Re-analysis:** When a newer ClinVar CSV arrives (`clinvar_update_v2.csv`), `reanalysis.py` re-scores affected variants and records shifts (e.g., `VUS → Likely Pathogenic`) in `reanalysis_events`.
9. **Export:** Clinicians/researchers download a structured CSV report via `GET /api/v1/export/{sample_id}`.

---

## E. NGS Concepts & Bioinformatics Pipeline Steps

| Step | Tool | Input → Output | Key Metrics / Why It Matters |
| :--- | :--- | :--- | :--- |
| **1. Raw Read QC** | `FastQC` | `.fastq.gz` → `.html`, `_fastqc.zip` | Per-base Phred quality (Q30), GC content, adapter contamination |
| **2. Alignment** | `BWA-MEM2` | `.fastq.gz` + `.fa` → aligned SAM stream | Maps short reads to exact chromosomal positions; sets Read Group (`@RG`) |
| **3. Sort & Index** | `samtools` | SAM → `.sorted.bam`, `.bai`, `.flagstat.txt` | Enables fast region lookup and calculates % mapped reads |
| **4. Variant Calling** | `bcftools` | `.sorted.bam` + `.fa` → `.filtered.vcf.gz` | Detects differences from reference; filters low depth (`DP`) & quality (`QUAL`) |
| **5. Annotation** | `SnpEff` | `.filtered.vcf.gz` → `.annotated.vcf` | Translates raw coordinates into gene names, `c.`/`p.` HGVS, and impact |
| **6. Cohort QC** | `MultiQC` | FastQC zips + flagstats → `multiqc_report.html` | Single visual summary of run quality across all samples |

> **Important Note on Sample Size:** Full human whole-exome/genome FASTQ files are tens of gigabytes. When learning or running on a laptop, always test pipelines with a **targeted panel** or a **single-chromosome subset** (e.g., `chr17` or public **GIAB NA12878** downsampled reads).

---

## F. Workflow Orchestration: Nextflow DSL2 vs Snakemake

### 1. Primary Pipeline: Nextflow DSL2 (`pipelines/nextflow/`)
- **[main.nf](file:///c:/Users/DELL/Desktop/vibhanshu_project/pipelines/nextflow/main.nf):** Defines the workflow DAG using channels (`Channel.fromPath`, `.splitCsv`, `.mix`, `.collect`).
- **[nextflow.config](file:///c:/Users/DELL/Desktop/vibhanshu_project/pipelines/nextflow/nextflow.config):** Centralizes parameters (`min_dp`, `min_qual`, `clinvar_version`, `gnomad_version`), Biocontainer URIs, execution profiles (`standard`, `docker`, `test`), and auto-generated reports (`execution_trace.txt`, `execution_report.html`, `execution_timeline.html`).
- **Modular Process Files:**
  - [qc.nf](file:///c:/Users/DELL/Desktop/vibhanshu_project/pipelines/nextflow/modules/qc.nf): `FASTQC`, `MULTIQC`
  - [align_call.nf](file:///c:/Users/DELL/Desktop/vibhanshu_project/pipelines/nextflow/modules/align_call.nf): `BWA_ALIGN_SORT`, `BCFTOOLS_CALL`
  - [annotate.nf](file:///c:/Users/DELL/Desktop/vibhanshu_project/pipelines/nextflow/modules/annotate.nf): `SNPEFF_ANNOTATE`, `API_INGEST`

### 2. Companion Pipeline: Snakemake (`pipelines/snakemake/`)
- **[Snakefile](file:///c:/Users/DELL/Desktop/vibhanshu_project/pipelines/snakemake/Snakefile):** Implements a clean Pythonic post-calling workflow:
  - `filter_and_extract_vcf`: Filters variants by `min_dp`, `min_vaf`, and `max_gnomad_af`, emitting `{sample}.rare_filtered.tsv` and `{sample}.qc_metrics.json`.
  - `cohort_summary`: Aggregates per-sample JSON QC files into `cohort_variant_summary.csv`.
- **[config.yaml](file:///c:/Users/DELL/Desktop/vibhanshu_project/pipelines/snakemake/config.yaml):** Separates thresholds and sample lists from code.

### Why Use Both Without Duplicating Work?
| Dimension | Nextflow DSL2 | Snakemake |
| :--- | :--- | :--- |
| **Mental Model** | Dataflow channels (push-based) | File targets & wildcards (pull-based, like `make`) |
| **Syntax** | Groovy-based DSL2 | Python-based rules |
| **Best Fit** | Cloud/HPC/clinical pipelines (`nf-core` standard) | Lab scripts, Python data science & post-processing |
| **Role Here** | Full `FASTQ → annotated VCF` orchestration | Post-calling QC summary & rare-variant TSV extraction |

---

## G. Core Genomic File Formats Explained

1. **FASTQ (`.fastq.gz`):** 4 lines per sequencing read — `@header`, DNA sequence (`ACGTN`), `+`, ASCII-encoded base quality scores (Phred scale; `Q30` = 99.9% base call accuracy).
2. **BAM / BAI:** Binary compressed Alignment Map + index file storing where every read aligned to the reference genome, mapping quality, and CIGAR alignment string.
3. **VCFv4.2 (Variant Call Format):** Tab-delimited text describing genetic variants. In [sample_panel.vcf](file:///c:/Users/DELL/Desktop/vibhanshu_project/data/sample/sample_panel.vcf), each data row has:
   - Fixed columns: `CHROM`, `POS`, `ID`, `REF`, `ALT`, `QUAL`, `FILTER`, `INFO`, `FORMAT`, `<SAMPLE>`
   - Key `INFO` fields parsed by `vcf_parser.py`: `GENE`, `CONSEQUENCE`, `HGVSC`, `HGVSP`, `DP`, `VAF`, `GNOMAD_AF`, `CLINVAR_SIG`, `CLINVAR_REVSTAT`, `REVEL`, `SPLICE_AI`, plus boolean flags (`LOF_INTOLERANT`, `HOTSPOT`, `SYNONYMOUS_NO_SPLICE`, `DE_NOVO`, `SAME_AA_PATHO`).
4. **CSV / TSV:** Used for Nextflow samplesheets (`samplesheet.csv`), ClinVar updates (`clinvar_update_v2.csv`), benchmark truth sets (`clinvar_truth_set.csv`), and exported triage reports.

---

## H. Database Design: MySQL 8 & SQLite Fallback

Defined in both raw SQL ([database/init.sql](file:///c:/Users/DELL/Desktop/vibhanshu_project/database/init.sql)) for MySQL 8 and SQLAlchemy ORM ([backend/app/models.py](file:///c:/Users/DELL/Desktop/vibhanshu_project/backend/app/models.py)).

```mermaid
erDiagram
    SAMPLES ||--o{ VARIANTS : contains
    VARIANTS ||--o{ ACMG_EVIDENCE : has
    VARIANTS ||--o{ REVIEW_AUDIT_LOGS : tracks
    VARIANTS ||--o{ REANALYSIS_EVENTS : records

    SAMPLES {
        int id PK
        varchar sample_code UK
        varchar panel_name
        varchar pipeline_version
        varchar clinvar_version
        varchar gnomad_version
        varchar run_status
        int total_variants
        float mean_depth
        datetime created_at
    }
    VARIANTS {
        int id PK
        int sample_id FK
        varchar chrom
        int pos
        varchar ref
        varchar alt
        varchar gene
        varchar consequence
        varchar hgvs_c
        varchar hgvs_p
        int dp
        float vaf
        float gnomad_af
        varchar clinvar_sig
        varchar clinvar_version
        int auto_score
        varchar auto_class
        varchar final_class
        varchar review_status
    }
    ACMG_EVIDENCE {
        int id PK
        int variant_id FK
        varchar code
        varchar strength
        int points
        varchar source
        text rationale
    }
    REVIEW_AUDIT_LOGS {
        int id PK
        int variant_id FK
        varchar previous_class
        varchar new_class
        varchar reviewer
        text reason
        varchar event_type
        datetime created_at
    }
    REANALYSIS_EVENTS {
        int id PK
        int variant_id FK
        varchar old_clinvar_sig
        varchar new_clinvar_sig
        varchar old_class
        varchar new_class
        varchar new_clinvar_version
        datetime created_at
    }
```

### Why Dual Database Support (`DATABASE_URL`)?
- In **Docker Compose**, `DATABASE_URL` points to `mysql+pymysql://...` (real **MySQL 8.0** initialized from `database/init.sql`).
- In **local Windows quickstarts**, `db.py` defaults to `sqlite:///./ngs_triage_local.db` so learners can run and test immediately without installing MySQL first.
- Indexes on `gene`, `final_class`, and `(chrom, pos, ref, alt)` keep filtering and ClinVar re-analysis fast.

---

## I. ACMG/AMP & ClinGen Bayesian Point-Based Engine

Implemented in [backend/app/acmg_engine.py](file:///c:/Users/DELL/Desktop/vibhanshu_project/backend/app/acmg_engine.py).

### 1. Tavtigian et al. (2020) Bayesian Point Thresholds
Instead of fragile nested `if-else` combinations, modern ACMG/AMP triage maps evidence strength directly to additive points:

| Final Classification | Total Point Range |
| :--- | :--- |
| **Pathogenic** | `>= +10` |
| **Likely Pathogenic** | `+6` to `+9` |
| **VUS** *(Variant of Uncertain Significance)* | `0` to `+5` |
| **Likely Benign** | `-1` to `-6` |
| **Benign** | `<= -7` *(or Stand-Alone `BA1`)* |

### 2. Rules Implemented in `acmg_engine.py`

| Code | Strength | Points | Trigger Logic | Source Tag |
| :--- | :--- | :---: | :--- | :--- |
| `BA1` | Stand-Alone Benign | `-8` *(forces Benign)* | `gnomad_af >= 0.05` | `auto` |
| `BS1` | Strong Benign | `-4` | `0.01 <= gnomad_af < 0.05` | `auto` |
| `PVS1` | Very Strong Pathogenic | `+8` | Null/LoF consequence (`stop_gained`, `frameshift`, `splice_donor/acceptor`, `start_lost`) AND `lof_intolerant=True` | `auto` |
| `PS1` | Strong Pathogenic | `+4` | `same_aa_patho=True` | `auto` |
| `PS2` | Strong Pathogenic | `+4` | Confirmed `de_novo=True` | `auto` |
| `PM1` | Moderate Pathogenic | `+2` | `hotspot=True` | `auto` |
| `PM2_Supporting` | Supporting Pathogenic | `+1` | `gnomad_af <= 0.0001` *(ClinGen SVI downgraded PM2 to Supporting)* | `auto` |
| `PP3` | Supporting Pathogenic | `+1` | `REVEL >= 0.70` OR `SpliceAI >= 0.50` | `auto` |
| `BP4` | Supporting Benign | `-1` | `REVEL <= 0.15` AND (`SpliceAI` absent or `< 0.20`) | `auto` |
| `BP7` | Supporting Benign | `-1` | `synonymous_no_splice=True` AND (`SpliceAI` absent or `< 0.20`) | `auto` |
| `PP5_Ref` | Reference Pathogenic | `+2` | ClinVar `Pathogenic` / `Likely_pathogenic` with `expert_panel` or `multiple_submitters` | `clinvar_ref` |
| `BP6_Ref` | Reference Benign | `-4` *(B)* / `-1` *(LB)* | ClinVar `Benign` / `Likely_benign` with trusted review status | `clinvar_ref` |

> **Critical Clinical Caveat:** ClinGen SVI advises against double-counting legacy `PP5`/`BP6` rules in final clinical sign-out. That is why this engine explicitly tags them `source="clinvar_ref"`—making them visible for **triage** while reminding curators to verify primary evidence.

### 3. Worked Example: `PALB2 c.1882C>T` (`p.Arg628Cys`)
- **Initial Run (`ClinVar 2026-01`):**
  - `PM1` (hotspot) = `+2`
  - `PM2_Supporting` (`gnomad_af = 0.00008`) = `+1`
  - `PP3` (`REVEL = 0.76`) = `+1`
  - ClinVar = `Uncertain_significance` (`single_submitter`) = `0`
  - **Total = `+4` → `VUS`**
- **After Re-analysis (`ClinVar 2026-06`):**
  - ClinVar updates to `Likely_pathogenic` (`multiple_submitters`) → `PP5_Ref` = `+2`
  - **Total = `+6` → `Likely Pathogenic`** *(logged automatically in `reanalysis_events` & `review_audit_logs`)*

---

## J. REST APIs, FastAPI vs Flask & Endpoint Reference

### Core REST Principles Used Here
- **Resources as nouns:** `/samples`, `/variants`, `/reanalysis/events`.
- **HTTP Verbs:** `GET` (read), `POST` (create/action/review).
- **Status Codes:** `200 OK`, `400 Bad Request` (invalid VCF/UTF-8), `404 Not Found`, `422 Unprocessable Entity` (Pydantic validation failure).
- **Validation:** Every incoming manual review payload is strictly validated by `ManualReviewRequest` in [schemas.py](file:///c:/Users/DELL/Desktop/vibhanshu_project/backend/app/schemas.py) (enforces valid 5-tier class string, reviewer name, and rationale ≥ 5 characters).

### FastAPI vs Flask
| Feature | FastAPI *(used here)* | Flask |
| :--- | :--- | :--- |
| **Type Safety & Validation** | Built-in via Python type hints + Pydantic | Manual or add-on libraries (`marshmallow`) |
| **API Docs (Swagger/ReDoc)** | Automatic at `/docs` and `/redoc` | Requires extensions (`flasgger`/`flask-smorest`) |
| **Async Support** | Native (`async def`) | Limited compared to FastAPI |
| **When to Choose** | Modern production REST APIs & data/ML backends | Very small apps, legacy stacks, server-rendered Jinja sites |

### Complete Endpoint Table ([backend/app/main.py](file:///c:/Users/DELL/Desktop/vibhanshu_project/backend/app/main.py))

| Method | Endpoint | Purpose |
| :--- | :--- | :--- |
| `GET` | `/api/v1/health` | Service health check + disclaimer |
| `GET` | `/api/v1/summary` | KPI totals, classification/gene counts, reviewed vs pending, re-analysis shift count |
| `GET` | `/api/v1/samples` | List ingested samples and QC metadata |
| `POST` | `/api/v1/samples/ingest-vcf` | Upload annotated VCF (`multipart/form-data`), parse, score & store |
| `POST` | `/api/v1/samples/load-demo` | Load bundled synthetic 14-variant panel VCF |
| `GET` | `/api/v1/variants` | Query/filter variants (`sample_id`, `gene`, `classification`, `review_status`, `min_dp`, `max_gnomad_af`) |
| `GET` | `/api/v1/variants/{variant_id}` | Full variant details + `evidence_items` + `audit_logs` + `reanalysis_events` |
| `POST` | `/api/v1/variants/{variant_id}/review` | Human-in-the-loop override/confirmation + immutable audit log |
| `POST` | `/api/v1/reanalysis/clinvar` | Upload a new ClinVar release CSV and detect classification shifts |
| `POST` | `/api/v1/reanalysis/clinvar-demo` | Run bundled `clinvar_update_v2.csv` (`2026-06`) simulation |
| `GET` | `/api/v1/reanalysis/events` | History of all recorded ClinVar classification shifts |
| `GET` | `/api/v1/benchmark` | Run `benchmark_clinvar.py` and return concordance, sensitivity, specificity & confusion matrix |
| `GET` | `/api/v1/export/{sample_id}` | Download filtered sample triage report as CSV |

### Example API Calls (PowerShell)
```powershell
# Health check
Invoke-RestMethod http://localhost:8000/api/v1/health

# Load demo panel
Invoke-RestMethod -Method Post http://localhost:8000/api/v1/samples/load-demo

# Filter VUS variants with DP >= 50
Invoke-RestMethod "http://localhost:8000/api/v1/variants?classification=VUS&min_dp=50"

# Submit manual review override
$body = @{
    final_class = "Likely Pathogenic"
    reviewer    = "curator_1"
    reason      = "Reviewed updated literature and multiple submitter evidence."
} | ConvertTo-Json
Invoke-RestMethod -Method Post -Uri "http://localhost:8000/api/v1/variants/6/review" -ContentType "application/json" -Body $body
```

---

## K. ClinVar Re-analysis Diff Engine

Implemented in [backend/app/reanalysis.py](file:///c:/Users/DELL/Desktop/vibhanshu_project/backend/app/reanalysis.py).

**Key Safety Behavior:**
1. Matches incoming rows by exact genomic locus `(chrom, pos, ref, alt)`.
2. Skips unchanged records cleanly (idempotent).
3. Replaces automated `acmg_evidence` rows using the updated ClinVar metadata.
4. Logs every classification shift in **both** `reanalysis_events` and `review_audit_logs` (`event_type="clinvar_reanalysis"`).
5. **Protects Manual Decisions:** If a human curator already locked a variant (`review_status == "reviewed"`), `auto_class` updates to flag the new evidence, **without silently overwriting `final_class`**.

---

## L. Streamlit Interactive Dashboard Guide

Implemented in [dashboard/app.py](file:///c:/Users/DELL/Desktop/vibhanshu_project/dashboard/app.py).

- **Sidebar:** Live API health check, one-click **Load Synthetic Demo Panel (VCF)**, and custom `.vcf` upload form.
- **Tab 1 — 📊 Overview & QC:** KPI metrics, Plotly bar charts by classification and gene, sample table, and CSV download links.
- **Tab 2 — 🔎 Variant Explorer:** Filter interactively by gene substring, final class, minimum depth (`DP`), and maximum `gnomad_af`.
- **Tab 3 — 📝 ACMG Review & Audit:** Inspect explainable evidence table (`code`, `strength`, `points`, `source`, `rationale`), submit curator override/confirmation, and browse immutable audit history.
- **Tab 4 — 🔄 ClinVar Re-analysis:** Run the simulated `2026-06` update (or upload a custom CSV) and view recorded shifts.
- **Tab 5 — 🎯 Benchmark Evaluation:** Live KPI metrics, Plotly 5-tier confusion matrix heatmap, and per-case results table.

---

## M. Docker & Docker Compose Explained

- **Image vs Container:** An *image* is the read-only blueprint built from a `Dockerfile`; a *container* is a running instance.
- **Services in [docker-compose.yml](file:///c:/Users/DELL/Desktop/vibhanshu_project/docker-compose.yml):**
  1. `mysql` (`mysql:8.0`, port `3306`): Mounts persistent volume `mysql_data` and auto-runs `database/init.sql` on first boot; includes a `mysqladmin ping` healthcheck.
  2. `backend` (built from `backend/Dockerfile`, port `8000`): Waits until `mysql` is healthy, connects via service DNS `mysql:3306`, mounts `./data` read-only at `/app/data`.
  3. `dashboard` (built from `dashboard/Dockerfile`, port `8501`): Connects to FastAPI via internal Docker DNS `http://backend:8000`.

---

## N. Where HTML, CSS, JavaScript, Node.js & PHP Fit

Rather than mixing four backend languages inside one fragile app, keep **FastAPI** as the single source of truth and optionally build a lightweight **clinician portal** on top of it:

- **HTML + CSS + JavaScript (`fetch`):** Call `GET http://localhost:8000/api/v1/variants` and render a clean browser table with filter dropdowns and expandable ACMG cards.
- **Node.js (Express):** Useful if you want a JavaScript BFF (Backend-for-Frontend) adding user login/JWT, role-based access, or WebSocket notifications for long-running Nextflow jobs.
- **PHP (LAMP stack):** Useful if integrating this NGS API into an existing hospital/university PHP portal via `curl` calls to `/api/v1/variants` and `/api/v1/export/{sample_id}`.

---

## O. Testing, Benchmarking & Verified Results

The following checks were executed directly against this codebase using **`C:\Users\DELL\anaconda3\envs\vibhu\python.exe` (Python 3.13.18)**:

### 1. Syntax Compilation (`py_compile`)
All 10 Python files across `backend/` and `dashboard/` compiled with **zero syntax errors**.

### 2. ACMG Unit Tests ([test_acmg_engine.py](file:///c:/Users/DELL/Desktop/vibhanshu_project/backend/tests/test_acmg_engine.py))
- `test_pathogenic_lof_with_pvs1_pm2_pp3`: **PASSED**
- `test_stand_alone_benign_ba1`: **PASSED**
- `test_vus_upgrades_to_likely_pathogenic_with_clinvar_confirmation`: **PASSED**
- `test_synonymous_benign_rules`: **PASSED**
- **Result: `4 / 4 PASSED`**

### 3. Demo VCF Parsing (`data/sample/sample_panel.vcf`)
**14 / 14 variants parsed cleanly** across all 5 ACMG tiers:

| Tier | Variants Parsed |
| :--- | :--- |
| **Pathogenic (4)** | `BRCA1 c.4327C>T` (12), `BRCA1 c.1292_1293del` (12), `BRCA2 c.516+1G>A` (10), `TP53 c.743G>A` (14) |
| **Likely Pathogenic (1)** | `TP53 c.524G>A` (6) |
| **VUS (4)** | `PALB2 c.1882C>T` (4)*, `ATM c.3161C>G` (0), `CHEK2 c.470T>C` (0), `BRCA2 c.5946G>A` (0)* |
| **Likely Benign (1)** | `PALB2 c.1671A>G` (-2) |
| **Benign (4)** | `BRCA1 c.4837A>G` (-9), `BRCA2 c.1114A>C` (-9), `ATM c.2119T>C` (-7), `BRCA1 c.2082C>T` (-10) |

*\*Designed to shift on the simulated ClinVar `2026-06` update (`PALB2 c.1882C>T`: VUS → Likely Pathogenic; `BRCA2 c.5946G>A`: VUS → Likely Benign).*

### 4. Benchmark Evaluation ([benchmark_clinvar.py](file:///c:/Users/DELL/Desktop/vibhanshu_project/backend/scripts/benchmark_clinvar.py))
Measured on the 20-case educational fixture [clinvar_truth_set.csv](file:///c:/Users/DELL/Desktop/vibhanshu_project/data/benchmark/clinvar_truth_set.csv):

- **Exact 5-tier concordance:** `18 / 20` (**90.0%**)
- **P/LP Sensitivity:** **90.0%** (`TP = 9`, `FN = 1`)
- **P/LP Specificity:** **100.0%** (`TN = 10`, `FP = 0`)
- **Confusion Matrix:**

| Expected \ Predicted | Pathogenic | Likely Pathogenic | VUS | Likely Benign | Benign |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **Pathogenic** | **7** | 0 | 0 | 0 | 0 |
| **Likely Pathogenic** | 0 | **2** | 1 | 0 | 0 |
| **VUS** | 0 | 0 | **4** | 0 | 0 |
| **Likely Benign** | 0 | 0 | 0 | **2** | 1 |
| **Benign** | 0 | 0 | 0 | 0 | **3** |

- **Two Real, Explainable Edge Cases:**
  1. `CV08 (BRCA1)`: Expected `Likely Pathogenic`, predicted `VUS` (`score = 4`) because single-submitter ClinVar records are conservatively given `0` weight without multi-submitter or expert-panel confirmation.
  2. `CV15 (ATM)`: Expected `Likely Benign`, predicted `Benign` (`score = -7`) because combining `BS1 (-4) + BP4 (-1) + BP7 (-1) + BP6_Ref (-1)` crosses the Tavtigian `<= -7` threshold.

### 5. Pending Verification (Packages/Tools Not Yet Installed)
The following were **not** executed yet because `fastapi`, `uvicorn`, `sqlalchemy`, `pydantic`, `pytest`, `httpx`, `streamlit`, `pandas`, `plotly`, `pymysql`, and `requests` are not yet installed in `vibhu`, and `docker`, `nextflow`, and `snakemake` are not in Windows `PATH`:
- `backend/tests/test_api.py` (FastAPI integration suite)
- `docker compose up --build` (MySQL 8 + FastAPI + Streamlit containers)
- Nextflow DSL2 and Snakemake runtime execution (recommended inside WSL2/Linux with Docker)

---

## P. Step-by-Step Setup & Run Guide

### Option 1: Local Python in Your `vibhu` Environment (Fastest — SQLite)
```powershell
$py = "C:\Users\DELL\anaconda3\envs\vibhu\python.exe"

# 1. Install backend + dashboard dependencies
& $py -m pip install -r backend\requirements.txt -r dashboard\requirements.txt

# 2. Run full test suite (ACMG unit + FastAPI integration tests)
cd backend
& $py -m pytest -v

# 3. Seed demo BRCA/TP53 panel VCF
& $py scripts\seed_demo.py

# 4. Run benchmark report
& $py scripts\benchmark_clinvar.py

# 5. Terminal 1 — Start FastAPI (Swagger UI: http://localhost:8000/docs)
& $py -m uvicorn app.main:app --reload

# 6. Terminal 2 — Start Streamlit (Dashboard: http://localhost:8501)
cd ..\dashboard
& $py -m streamlit run app.py
```

### Option 2: Full Stack with Docker Compose (MySQL 8 + FastAPI + Streamlit)
```bash
cp .env.example .env
docker compose up --build
```
- Dashboard: `http://localhost:8501`
- Swagger API Docs: `http://localhost:8000/docs`
- MySQL 8: `localhost:3306`

### Option 3: Running NGS Workflows (WSL2 / Linux + Docker)
```bash
# Nextflow DSL2 pipeline (supply a panel FASTQ pair + GRCh38 subset FASTA)
nextflow run pipelines/nextflow/main.nf -profile docker \
    --input data/sample/samplesheet.csv \
    --ref_fasta data/reference/chr17_panel.fa \
    --ingest_api_url http://localhost:8000

# Companion Snakemake QC & Rare Filter
snakemake -s pipelines/snakemake/Snakefile \
    --configfile pipelines/snakemake/config.yaml \
    --cores 2
```

---

## Q. Honest Limitations & High-Value Extensions

### Current Limitations
- **VCF-only clinical ceiling:** Automated rules cannot evaluate family segregation (`PP1`), phasing *in trans* (`PM3`), or gene-specific ClinGen VCEP thresholds without curator input.
- **Educational truth set:** `clinvar_truth_set.csv` has 20 curated fixture cases—replace it with a 500+ variant expert-reviewed ClinVar subset for formal validation.
- **No authentication yet:** Suitable for local/demo use; add JWT/OAuth2 + RBAC before deploying to a shared network.
- **Windows bioinformatics tooling:** Nextflow, `bwa-mem2`, `samtools`, `bcftools`, and `snpEff` run best inside **Linux or WSL2 + Docker**.

### Best Next Extensions (Portfolio Differentiators)
1. **PDF Clinical-Style Report Generator** (e.g., `WeasyPrint` / `ReportLab`) with variant summary, ACMG table, and disclaimer watermark.
2. **Real ClinVar Benchmark Script** downloading a filtered `chr17`/`chr13` ClinVar VCF subset (500+ variants) to publish real-world concordance.
3. **JWT Auth & Role-Based Review** (`viewer` vs `curator` vs `lab_director`).
4. **Optional HTML/CSS/JS Frontend** (with Node.js or PHP) to demonstrate full-stack web mastery alongside bioinformatics.
5. **CI Workflow (GitHub Actions)** running `pytest` + `benchmark_clinvar.py` automatically on every commit.

---

## R. 12-Week Learning Plan Mapped to This Repo

| Weeks | Focus | Study Inside This Project | Hands-On Exercise |
| :--- | :--- | :--- | :--- |
| **1–2** | **Web & MySQL** | `database/init.sql`, `models.py` | Write SQL queries joining `variants` and `acmg_evidence`; build a tiny HTML/JS fetch viewer. |
| **3–4** | **REST APIs & FastAPI** | `main.py`, `schemas.py`, `vcf_parser.py` | Add a `GET /api/v1/variants/stats/by-gene` endpoint and write a `pytest` test for it. |
| **5–6** | **Docker & Compose** | `Dockerfile`s, `docker-compose.yml` | Bring up MySQL 8 + FastAPI + Streamlit with Compose and inspect DB tables directly. |
| **7–8** | **Workflow Orchestration** | `pipelines/nextflow/`, `pipelines/snakemake/` | Run the Snakemake workflow on a second sample VCF; read Nextflow `execution_report.html`. |
| **9–10** | **ACMG/AMP & Benchmarking** | `acmg_engine.py`, `reanalysis.py`, `benchmark_clinvar.py` | Add a gene-specific rule (e.g. `BRCA1` BA1 cutoff) and re-measure concordance. |
| **11–12** | **Streamlit & Portfolio Polish** | `dashboard/app.py`, `README.md` | Add a downloadable PDF summary or ClinVar 500-variant benchmark chart and publish to GitHub. |

---

## S. Troubleshooting, FAQ & A-to-Z Glossary

### Quick Troubleshooting
- **`python` is not recognized on Windows:** Use your full conda path `C:\Users\DELL\anaconda3\envs\vibhu\python.exe` or activate via Anaconda Prompt (`conda activate vibhu`).
- **Streamlit says `API unreachable`:** Make sure FastAPI is running on port `8000` (or verify `API_BASE_URL`).
- **MySQL connection refused in Docker:** Wait for the `mysql` healthcheck to turn `healthy` (`docker compose ps`).
- **Want to reset local SQLite DB:** Stop FastAPI, delete `backend/ngs_triage_local.db`, and re-run `python scripts/seed_demo.py`.

### FAQ
- **Can I use Flask instead of FastAPI?** Yes—rewrite the routes in `main.py` using Flask Blueprints while reusing `acmg_engine.py`, `vcf_parser.py`, `reanalysis.py`, and `models.py` unchanged!
- **Why does `CV08` score as VUS instead of Likely Pathogenic?** Because single-submitter ClinVar assertions are intentionally not granted `PP5_Ref` weight without multi-submitter/expert confirmation.
- **Does this support real FASTQ files?** Yes—`pipelines/nextflow/main.nf` runs real Biocontainers (`fastqc`, `bwa-mem2`, `samtools`, `bcftools`, `snpeff`, `multiqc`) when executed on Linux/WSL2 with Docker and a GRCh38 reference FASTA.

### A-to-Z Glossary
- **ACMG/AMP:** American College of Medical Genetics / Association for Molecular Pathology variant interpretation guidelines.
- **BA1 / BS1 / BP4 / BP7:** Benign evidence codes (Stand-Alone, Strong, Supporting computational, Supporting synonymous).
- **BAM / BAI:** Binary Alignment Map and its index file for fast genomic range lookup.
- **ClinGen SVI:** ClinGen Sequence Variant Interpretation working group refining ACMG/AMP rules (e.g., Bayesian points, PM2 downgrade).
- **ClinVar:** NCBI public archive linking human genetic variants to clinical significance assertions.
- **Docker Container:** Lightweight, reproducible runtime packaging a tool and its exact dependencies.
- **DP (Read Depth):** Number of sequencing reads covering a genomic position.
- **ETL:** Extract, Transform, Load (`VCF → Python dicts → MySQL tables`).
- **FASTQ:** Raw sequencing reads file containing bases and Phred quality scores.
- **gnomAD AF:** Population allele frequency; common variants are unlikely to cause rare Mendelian disease.
- **HGVS (`c.` / `p.`):** Standardized notation describing DNA coding and protein-level changes.
- **LoF (Loss-of-Function):** Variant predicted to disrupt protein production (e.g., stop-gain, frameshift, canonical splice).
- **Nextflow DSL2:** Modular workflow manager using dataflow channels for scalable NGS pipelines.
- **PVS1 / PS / PM / PP:** Pathogenic evidence codes (Very Strong, Strong, Moderate, Supporting).
- **REST API:** HTTP interface exchanging JSON resources with standard verbs and status codes.
- **REVEL / SpliceAI:** *In-silico* predictors estimating missense pathogenicity and splicing disruption.
- **Snakemake:** Python-based workflow manager organized around file-producing rules.
- **Swagger / OpenAPI:** Interactive API documentation generated automatically by FastAPI at `/docs`.
- **VAF (Variant Allele Fraction):** Fraction of reads supporting the alternate allele (`~0.5` heterozygous, `~1.0` homozygous).
- **VCF:** Variant Call Format storing genomic positions, alleles, quality metrics, and annotations.
- **VUS:** Variant of Uncertain Significance — insufficient evidence to classify as pathogenic or benign.
