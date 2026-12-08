"""Reproduce source-field checks for an external test of the frozen peptide ranker.

This script never fits a model or turns missing, pooled, binding-only, or
unreported T-cell results into individual-peptide negative labels.
"""

from collections import Counter
import csv
import hashlib
import io
import json
from pathlib import Path
import posixpath
import re
import xml.etree.ElementTree as ET
from zipfile import ZipFile

import test_central_peptide_recognition as ranker

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "work/fresh_peptide_external_20261125"
OUT = ROOT / "outputs/fresh_peptide_external_20261125"
NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
REL = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"
AA = re.compile(r"[ACDEFGHIKLMNPQRSTVWY]{8,12}")


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def workbook_rows(path_or_bytes, sheet):
    """Read original XML rows, including sheets with incorrect used-range metadata."""
    source = io.BytesIO(path_or_bytes) if isinstance(path_or_bytes, bytes) else path_or_bytes
    with ZipFile(source) as archive:
        relations = {e.get("Id"): e.get("Target") for e in ET.fromstring(archive.read("xl/_rels/workbook.xml.rels"))}
        sheets = ET.fromstring(archive.read("xl/workbook.xml")).find(NS + "sheets")
        target = next(relations[e.get(REL)] for e in sheets if e.get("name") == sheet)
        member = target.lstrip("/") if target.startswith("/") else posixpath.normpath("xl/" + target)
        if not member.startswith("xl/") or archive.getinfo(member).file_size > 50_000_000:
            raise ValueError("Unexpected worksheet member")
        strings = []
        if "xl/sharedStrings.xml" in archive.namelist():
            strings = ["".join(t.text or "" for t in s.iter(NS + "t"))
                       for s in ET.fromstring(archive.read("xl/sharedStrings.xml"))]
        result = {}
        for row in ET.fromstring(archive.read(member)).find(NS + "sheetData"):
            cells = {}
            for cell in row:
                column = re.sub(r"\d", "", cell.get("r"))
                value = cell.find(NS + "v")
                value = value.text if value is not None else "".join(t.text or "" for t in cell.iter(NS + "t"))
                cells[column] = strings[int(value)] if cell.get("t") == "s" else value
            result[int(row.get("r"))] = cells
        return result


def source_entry(filename, url, **kwargs):
    path = RAW / filename
    return {"file": str(path.relative_to(ROOT)), "source_url": url,
            "bytes": path.stat().st_size, "sha256": digest(path), **kwargs}


def main():
    protocol = json.loads((OUT / "protocol.json").read_text())
    for name, entry in protocol["frozen_files"].items():
        if digest(ROOT / name) != entry["sha256"]:
            raise ValueError(f"Frozen model or scorer changed: {name}")
    ranker.verify()
    cases = []
    gbm = workbook_rows(RAW / "gbm_table4.xlsx", "All")
    assert gbm[1] == {"A": "Patient", "B": "Peptide Sequence", "C": "HLA"}
    gbm_counts = Counter(row["A"] for i, row in gbm.items() if i > 1 and AA.fullmatch(row.get("B", "")))
    expected_md5 = json.loads((RAW / "gbm_table4_metadata.json").read_text())["files"][0]["computed_md5"]
    assert hashlib.md5((RAW / "gbm_table4.xlsx").read_bytes()).hexdigest() == expected_md5
    cases.append({"study": "Skadborg-CA209-9UP-2024", "publication": "https://doi.org/10.1158/2326-6066.CIR-23-0959",
        "source": source_entry("gbm_table4.xlsx", "https://ndownloader.figshare.com/files/48972610"),
        "observed_fields": list(gbm[1].values()), "candidate_counts": dict(gbm_counts),
        "status": "not_qualified", "reasons": ["The public candidate table has no numeric RNA expression or EL percentile columns.",
            "An exact candidate-linked assay-call join and normalization provenance would also need verification.",
            "EL ranks could be regenerated; the missing patient-linked RNA values cannot be reconstructed from this peptide list."]})

    clinical = workbook_rows(RAW / "bnt221_clinical_peptides.xlsx", "CD8")
    assert clinical[1]["A"] == "Patient ID" and clinical[1]["C"] == "peptide_seq"
    clinical_counts = Counter(row["A"] for i, row in clinical.items() if i > 1 and row.get("A")
                             and AA.fullmatch(row.get("C", "")))
    cases.append({"study": "Borgers-BNT221-clinical-2025", "publication": "https://doi.org/10.1038/s41591-024-03418-4",
        "source": source_entry("bnt221_clinical_peptides.xlsx", "https://static-content.springer.com/esm/art%3A10.1038%2Fs41591-024-03418-4/MediaObjects/41591_2024_3418_MOESM3_ESM.xlsx"),
        "observed_fields": list(clinical[1].values()), "source_short_peptide_rows_by_patient_before_deduplication": dict(clinical_counts),
        "status": "not_qualified", "reasons": ["Individual CD8 assay columns are present, but this table contains no patient-linked RNA expression values.",
            "A separate clinical-trial cohort is not the previously evaluated NEO-STIM research-scale panel; it still needs patient alias and sequence overlap adjudication before a new test.",
            "The public article lists genomic/custom analysis access restrictions beyond its supplements. No unprovided expression value was imputed."]})

    path = RAW / "lung_tested_neoantigens.csv"
    raw = path.read_bytes()
    assert hashlib.sha1(b"blob " + str(len(raw)).encode() + b"\0" + raw).hexdigest() == "05c4b9f4ffc4a7339c975c98255bfef156a81f8c"
    lung = list(csv.DictReader(io.StringIO(raw.decode())))
    counts = Counter(row["accel_id"] for row in lung if AA.fullmatch(row["mt_epitope_seq"])
                     and re.search(r"HLA-[ABC]\*", row["table_name"]))
    cases.append({"study": "Nicholas-NSCLC-2026", "publication": "https://doi.org/10.1038/s41698-026-01539-2",
        "source": source_entry(path.name, "https://raw.githubusercontent.com/ab604/lung-neoantigen-supplement/main/Supplementary-Data-S9-nsclc-tested-neoantigens-2024-05-11.csv"),
        "observed_fields": list(lung[0]), "all_assayed_peptide_rows": len(lung),
        "short_class_I_assayed_candidates_by_patient": dict(counts),
        "patients_with_more_than_ten_short_class_I_candidates": sum(n > 10 for n in counts.values()),
        "status": "not_qualified_for_informative_top10", "reasons": [
            "Every patient has at most ten assayed short class-I candidates, leaving no top-ten selection freedom in the eligible panels.",
            "The rank_percent field is a composite pVACseq ranking, not a NetMHCpan EL percentile; median_mt_score is IC50, also not EL rank.",
            "The tested-peptide table itself does not contain RNA expression; annotation units would need verification in the other prediction tables."]})

    with ZipFile(RAW / "nessie_supplement_bundle.zip") as bundle:
        with ZipFile(io.BytesIO(bundle.read("sciadv.ado6491_tables_s1_to_s5.zip"))) as tables:
            panel = workbook_rows(tables.read("sciadv.ado6491_table_s2.xlsx"), "In silico prediction")
    panel = [r for r in panel.values() if re.fullmatch(r"N\d{3}", r.get("B", ""))]
    cases.append({"study": "Tokita-NESSIE-2024", "publication": "https://doi.org/10.1126/sciadv.ado6491",
        "source": source_entry("nessie_supplement_bundle.zip", "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11409964/supplementaryFiles?includeInlineImage=false"),
        "CRC135_candidate_rows": len(panel),
        "CRC135_individual_second_round_candidates_N011_to_N020": sum(11 <= int(r["B"][1:]) <= 20 for r in panel),
        "status": "not_qualified_for_same_complete_individual_panel", "reasons": [
            "CRC135 has quantitative TPM and NetMHCpan 4.1 rank annotations, but the broad first-round T-cell screen uses pools of IVTT products.",
            "The reviewed second-round material identifies individual results for N011-N020. Pool-negative results were not converted to individual-peptide negatives.",
            "A fully matched individual assay panel with more than ten candidates and verified EL score semantics was not established. The immunopeptidome rows are presentation measurements, not additional T-cell assay labels."]})

    neo = workbook_rows(RAW / "neodisc_tables.xlsx", "Table S4")
    cesc = workbook_rows(RAW / "neodisc_source_data.xlsx", "Fig.2B - CESC1 TOP50 Ranks")
    cases.append({"study": "Huber-NeoDisc-2024", "publication": "https://doi.org/10.1038/s41587-024-02420-y",
        "sources": [source_entry("neodisc_tables.xlsx", "https://static-content.springer.com/esm/art%3A10.1038%2Fs41587-024-02420-y/MediaObjects/41587_2024_2420_MOESM3_ESM.xlsx"),
                    source_entry("neodisc_source_data.xlsx", "https://static-content.springer.com/esm/art%3A10.1038%2Fs41587-024-02420-y/MediaObjects/41587_2024_2420_MOESM5_ESM.xlsx")],
        "positive_table_fields": list(neo[2].values()), "CESC1_ranking_source_fields": list(cesc[1].values()),
        "status": "not_qualified", "reasons": [
            "Supplementary Table S4 enumerates immunogenic peptides. CESC1 source data contain tool-prioritization ranks and tested indicators, not the complete patient-specific RNA-plus-EL input panel.",
            "RNA values for other genes or samples in the workbook do not supply missing CESC1 candidate measurements. Tool ranks and untested peptides were not substituted for EL percentiles and assay negatives.",
            "The NCI benchmark reused in this article is already part of this project and cannot be a fresh test."]})

    ovarian = workbook_rows(RAW / "ovarian_neovax_tables.xlsx", "Table 3 NeoVax Peptides")
    ovarian_lengths = Counter(len(r["E"]) for i, r in ovarian.items() if i > 1 and re.fullmatch(r"[ACDEFGHIKLMNPQRSTVWY]+", r.get("E", "")))
    cases.append({"study": "Ovarian-NeoVax-2026", "publication": "https://doi.org/10.1038/s41591-026-04717-8",
        "source": source_entry("ovarian_neovax_tables.xlsx", "https://static-content.springer.com/esm/art%3A10.1038%2Fs41591-026-04717-8/MediaObjects/41591_2026_4717_MOESM4_ESM.xlsx"),
        "vaccine_peptide_length_counts": {str(k): v for k, v in ovarian_lengths.items()}, "status": "not_qualified_for_same_endpoint", "reasons": [
            "The vaccine table's IMP stimuli are long peptides. A response to a long peptide cannot be assigned to every predicted short HLA-I core.",
            "A sufficiently large directly assayed, patient-linked class-I short peptide panel with matching RNA and EL features was not verified."]})

    li_text = (RAW / "li_neot_supplement.txt").read_text()
    li_ids = re.findall(r"^\s*(C\d{3}-\d+)\s", li_text, flags=re.M)
    cases.append({"study": "Li-NeoT-2023", "publication": "https://doi.org/10.1038/s41467-023-39225-7",
        "sources": [source_entry("li_neot_supplement.pdf", "https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-023-39225-7/MediaObjects/41467_2023_39225_MOESM1_ESM.pdf"),
                    source_entry("li_neot_source.xlsx", "https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-023-39225-7/MediaObjects/41467_2023_39225_MOESM4_ESM.xlsx")],
        "table_S3_peptide_rows_by_patient": dict(Counter(u.split("-")[0] for u in li_ids)),
        "status": "not_qualified_for_complete_T_cell_labels", "reasons": [
            "Table S3 has peptide sequences, HLA and measured TPM for two patients, but its FI column is a T2 binding assay, not a T-cell recognition label.",
            "Table S2 reports selected tetramer measurements rather than complete mapped positive-negative calls for those panels. Unlisted peptides were not assigned negative labels.",
            "EL percentiles would require regeneration and assay thresholds and peptide-ID mapping need adjudication."]})

    same_study = json.loads((OUT / "unused_same_study_donor_feature_overlap.json").read_text())
    result = {"date": "2026-11-25", "status": "no_complete_fresh_independent_cohort_verified",
        "comparison_run": False, "confirmed_hit_gain": None, "new_model_trained_or_tuned": False,
        "frozen_models_unchanged": True, "protocol_sha256": digest(OUT / "protocol.json"),
        "qualification_code_sha256": digest(Path(__file__)), "downloaded_source_studies_checked": cases,
        "prior_used_study_exclusion_evidence": [
            "outputs/research_outreach_20261123/reserve_outcome_access.json: Ketelaars reserve was evaluated by v03",
            "scripts/develop_assay_ranker_v04.py: full IMPROVE, NCI, HiTIDE, TESLA and former reserve are inspected",
            "outputs/public_cohort_screen_20261124/qualification.json: earlier screened public candidates and missing fields"],
        "unused_same_study_extension": {**same_study,
            "decision": "Not used as a replacement for a new independent-study test. PT05 has a near-sequence warning against prior NCI training data. PT06 is one unused donor from the same source paper; absence of sequence matches does not establish independent patient provenance."},
        "other_primary_literature_checks": [
            {"study": "VACCIMEL-2025", "url": "https://doi.org/10.3389/fimmu.2024.1496204",
             "gap": "Allogeneic vaccine/cell-line RNA and TCGA expression context do not supply patient-matched tumor RNA for an independent private-neoantigen panel; several tumor-only results reuse an older publication."},
            {"study": "Nonmetastatic-bladder-2025", "url": "https://doi.org/10.3389/fimmu.2025.1627914",
             "gap": "Large first cohort screened peptide pools; measured RNA described for separate UC cohort. Complete short peptide-HLA/RNA/individual assay join not verified."},
            {"study": "SNAP-TIL-2026", "url": "https://pmc.ncbi.nlm.nih.gov/articles/PMC13348959/",
             "gap": "HLA-II credentialing and mixed TIL/pool endpoints are not a matched class-I individual peptide benchmark."},
            {"study": "Public-CRC-2026", "url": "https://doi.org/10.3389/fimmu.2026.1686224",
             "gap": "Human functional screens use 25-mer stimuli; short-core computational predictions cannot serve as individual assay labels."}],
        "interpretation": "This search produced no new estimate of peptide-feature benefit. Missing eligibility is not a negative biological result. Earlier gains remain exploratory.",
        "closest_actionable_gap": "For BNT221 clinical patients, obtain exact patient/gene/variant-linked quantitative tumor RNA expression, units, sample timepoint and normalization provenance; regenerate EL ranks on exact short peptide-HLA units; finish patient/sequence overlap audit and freeze nominations before outcome decoding."}
    ranker.save(OUT / "qualification.json", result)
    print(json.dumps({"status": result["status"], "comparison_run": False,
        "GBM_candidates": dict(gbm_counts), "BNT221_short_rows": dict(clinical_counts),
        "lung_short_classI": dict(counts), "NESSIE_CRC135_panel": len(panel),
        "ovarian_lengths": dict(ovarian_lengths), "Li_table_S3": result["downloaded_source_studies_checked"][-1]["table_S3_peptide_rows_by_patient"]}, indent=2))


if __name__ == "__main__":
    main()
