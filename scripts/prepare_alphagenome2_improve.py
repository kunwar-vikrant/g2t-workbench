"""Prepare outcome-free IMPROVE bladder SNV inputs; perform no inference.

Run without arguments from any directory. Only the two JSON preparation
artifacts are written, using the comparison module's atomic publication.
"""

from collections import Counter, defaultdict
import csv
import hashlib
import io
import math
from pathlib import Path
import re
import sys
from zipfile import ZipFile


ROOT = Path(__file__).resolve().parents[1]
sys.dont_write_bytecode = True
sys.path.insert(0, str(ROOT / "handoff/blinded_comparison"))
import compare


SOURCE = ROOT / "work/independent_validation_20261123/improve_data.zip"
SOURCE_SHA256 = "adf02eb5054a8aa4b6eccd3b6e0ff1200889d41ae05655fd6e55c5c347f720d9"
WORK = ROOT / "work/alphagenome2_improve"
CANDIDATES = "data/02_feature_data/02_Validated_neoepitopes_calculated_features.tsv"
CONFIRMATION = "data/02_feature_data/Validated_RNA_seq/confirm_rnaseq_all_cohorts.csv"
RNA = "data/01_data/RNA_data/01_2_RNA_all_data.txt"
CANDIDATE_COLUMNS = (
    "Patient", "Sample", "Mut_peptide", "HLA_allele", "Gene_Symbol", "Gene_ID",
    "Expression_Level", "RankEL_4.1", "Genomic_Position", "cohort",
)
CONFIRMATION_COLUMNS = (
    "Patient", "Sample", "Mut_peptide", "HLA_allele", "Cohort", "Chr",
    "Genomic_Position", "Genomic_Position_vcf", "REF", "ALT",
)
FIELDS = (
    "unit_ref", "patient", "peptide", "hla", "gene", "gene_id",
    "measured_rna_tpm", "measured_gene_rna", "el_percentile",
    "chromosome", "position", "ref", "alt",
)
EXCLUSIONS = (
    "invalid_exact_key", "conflicting_candidate_annotations", "invalid_patient_sample",
    "invalid_gene_identity", "ambiguous_gene_symbol", "invalid_candidate_expression",
    "invalid_el_percentile", "missing_confirmation", "nonunique_confirmation",
    "confirmation_identity_mismatch", "not_single_nucleotide_substitution",
    "invalid_snv_coordinate", "missing_gene_rna", "nonunique_gene_rna",
    "invalid_gene_rna",
)


def finite_nonnegative(value):
    try:
        number = float(value)
    except (ValueError, TypeError, OverflowError):
        return None
    return number if math.isfinite(number) and number >= 0 else None


def exact_key(row):
    """Only normalize the optional allele asterisk; never alter peptides."""
    patient, peptide, hla = (row[c] for c in ("Patient", "Mut_peptide", "HLA_allele"))
    allele = re.fullmatch(r"HLA-([ABC])\*?(\d{2}):(\d{2})", hla, re.ASCII)
    if not (re.fullmatch(r"BC-[1-9]\d*", patient, re.ASCII)
            and re.fullmatch(r"[ACDEFGHIKLMNPQRSTVWY]{8,12}", peptide)
            and allele):
        return None
    return patient, peptide, "HLA-{}*{}:{}".format(*allele.groups())


def project_table(archive, name, columns, parsing):
    """Read only allowlisted cells; other fields are identified by header only.

    csv.reader tokenizes a complete record, but no unselected cell is inspected,
    converted, retained, or used in a selection decision.
    """
    with archive.open(name) as raw, io.TextIOWrapper(raw, encoding="utf-8-sig", newline="") as stream:
        reader = csv.reader(stream, delimiter="\t", strict=True)
        header = next(reader)
        if len(set(header)) != len(header) or not set(columns) <= set(header):
            raise ValueError(f"Unexpected or duplicate header in {name}")
        indices = [header.index(column) for column in columns]
        details = parsing[name] = {
            "delimiter": "tab", "header_columns": len(header), "rows": 0,
            "unnamed_leading_index_rows": 0, "selected_columns": list(columns),
            "unread_columns": [column for column in header if column not in columns],
        }
        expected_offset = 1 if name == CONFIRMATION else 0
        for cells in reader:
            if len(cells) != len(header) + expected_offset:
                raise ValueError(f"Unexpected field count in {name}, row {reader.line_num}")
            if expected_offset:
                if not re.fullmatch(r"[1-9]\d*", cells[0], re.ASCII):
                    raise ValueError(f"Invalid unnamed row index in {name}")
                details["unnamed_leading_index_rows"] += 1
            details["rows"] += 1
            yield {column: cells[index + expected_offset]
                   for column, index in zip(columns, indices)}


def gene_rna(archive, wanted, parsing):
    """Index exact sample/symbol rows without averaging or choosing duplicates."""
    matches = defaultdict(list)
    details = parsing[RNA] = {
        "delimiter": "whitespace", "unnamed_leading_index_rows": 0,
        "rows": 0, "embedded_header_rows_skipped": 0,
        "selected_columns": ["Sample", "hugo_symbol", "mean_exp"],
        "requested_sample_gene_keys": len(wanted), "matched_rows": 0,
    }
    with archive.open(RNA) as raw, io.TextIOWrapper(raw, encoding="utf-8-sig") as stream:
        if next(stream).split() != details["selected_columns"]:
            raise ValueError("Unexpected gene-RNA header")
        for line in stream:
            cells = line.split()
            if len(cells) != 4 or not re.fullmatch(r"[1-9]\d*", cells[0], re.ASCII):
                raise ValueError("Unexpected gene-RNA row layout")
            details["rows"] += 1
            details["unnamed_leading_index_rows"] += 1
            _, sample, symbol, value = cells
            if (symbol, value) == ("hugo_symbol", "mean_exp"):
                details["embedded_header_rows_skipped"] += 1
                continue
            if (sample, symbol) in wanted:
                matches[sample, symbol].append(finite_nonnegative(value))
                details["matched_rows"] += 1
    details["matched_sample_gene_keys"] = len(matches)
    details["nonunique_sample_gene_keys"] = sum(len(v) != 1 for v in matches.values())
    details["missing_sample_gene_keys"] = len(wanted - matches.keys())
    return matches


def save_pair(artifacts):
    """Preflight both files; resume partial or concurrent identical publication."""
    for path, value in artifacts:
        if path.exists() and compare.load(path) != value:
            raise ValueError(f"Existing artifact differs; refusing to overwrite {path}")
    WORK.mkdir(parents=True, exist_ok=True)
    for path, value in artifacts:
        if not path.exists():
            try:
                compare.atomic_json(path, value)
            except FileExistsError:
                if compare.load(path) != value:
                    raise ValueError(f"Concurrent artifact differs: {path}") from None


def prepare():
    source_hash = compare.digest(SOURCE)
    if source_hash != SOURCE_SHA256:
        raise ValueError("Unexpected IMPROVE archive checksum")
    parsing, hashes = {}, {}
    grouped = defaultdict(list)
    patients = defaultdict(lambda: {"input_rows": 0, "exact_keys": 0, "retained": 0,
                                    "excluded_rows": Counter(), "excluded_keys": Counter()})
    excluded_rows, excluded_keys = Counter(), Counter()

    def exclude(reason, patient, row_count=1, key_count=1):
        excluded_rows[reason] += row_count
        excluded_keys[reason] += key_count
        patients[patient]["excluded_rows"][reason] += row_count
        patients[patient]["excluded_keys"][reason] += key_count

    with ZipFile(SOURCE) as archive:
        for name in (CANDIDATES, CONFIRMATION, RNA):
            if archive.namelist().count(name) != 1:
                raise ValueError(f"Missing or nonunique archive member: {name}")
            digest = hashlib.sha256()
            with archive.open(name) as stream:
                for chunk in iter(lambda: stream.read(1024 * 1024), b""):
                    digest.update(chunk)
            hashes[name] = {"sha256": digest.hexdigest(),
                            "uncompressed_bytes": archive.getinfo(name).file_size}

        for row in project_table(archive, CANDIDATES, CANDIDATE_COLUMNS, parsing):
            if row["cohort"] != "bladder":
                continue
            patient = row["Patient"]
            patients[patient]["input_rows"] += 1
            key = exact_key(row)
            if key is None:
                exclude("invalid_exact_key", patient, key_count=0)
                continue
            grouped[key].append(row)
        if len(patients) != 24:
            raise ValueError(f"Expected all 24 bladder patients, found {len(patients)}")

        confirmations = defaultdict(list)
        confirmation_bladder_rows = 0
        for row in project_table(archive, CONFIRMATION, CONFIRMATION_COLUMNS, parsing):
            if row["Cohort"] != "Bladder":
                continue
            confirmation_bladder_rows += 1
            key = exact_key(row)
            if key in grouped:
                confirmations[key].append(row)
        parsing[CONFIRMATION]["bladder_rows"] = confirmation_bladder_rows
        parsing[CONFIRMATION]["matched_exact_keys"] = len(confirmations)

        wanted = {(row["Sample"], row["Gene_Symbol"])
                  for rows in grouped.values() for row in rows}
        rna = gene_rna(archive, wanted, parsing)

    # A symbol must identify one Ensembl gene throughout the bladder source.
    symbol_ids = defaultdict(set)
    for rows in grouped.values():
        for row in rows:
            symbol_ids[row["Gene_Symbol"]].add(row["Gene_ID"])

    records = []
    duplicate_rows_collapsed = 0
    for key, rows in sorted(grouped.items()):
        patient, peptide, hla = key
        patients[patient]["exact_keys"] += 1

        def reject(reason):
            exclude(reason, patient, row_count=len(rows))

        if len({tuple(row[c] for c in CANDIDATE_COLUMNS) for row in rows}) != 1:
            reject("conflicting_candidate_annotations")
            continue
        row = rows[0]
        if patient != "BC-" + row["Sample"]:
            reject("invalid_patient_sample")
            continue
        if not (row["Gene_Symbol"] and re.fullmatch(r"ENSG\d{11}", row["Gene_ID"], re.ASCII)):
            reject("invalid_gene_identity")
            continue
        if len(symbol_ids[row["Gene_Symbol"]]) != 1:
            reject("ambiguous_gene_symbol")
            continue
        expression = finite_nonnegative(row["Expression_Level"])
        el = finite_nonnegative(row["RankEL_4.1"])
        if expression is None:
            reject("invalid_candidate_expression")
            continue
        if el is None:
            reject("invalid_el_percentile")
            continue
        confirmation = confirmations.get(key, [])
        if len(confirmation) != 1:
            reject("missing_confirmation" if not confirmation else "nonunique_confirmation")
            continue
        variant = confirmation[0]
        if (variant["Sample"] != row["Sample"]
                or variant["Genomic_Position"] != row["Genomic_Position"]):
            reject("confirmation_identity_mismatch")
            continue
        ref, alt = variant["REF"], variant["ALT"]
        if ref not in ("A", "C", "G", "T") or alt not in ("A", "C", "G", "T") or ref == alt:
            reject("not_single_nucleotide_substitution")
            continue
        position, chromosome = variant["Genomic_Position_vcf"], variant["Chr"]
        if (not re.fullmatch(r"[1-9]\d*", position, re.ASCII)
                or position != variant["Genomic_Position"]
                or chromosome not in {str(i) for i in range(1, 23)} | {"X", "Y", "MT"}):
            reject("invalid_snv_coordinate")
            continue
        gene_values = rna.get((row["Sample"], row["Gene_Symbol"]), [])
        if len(gene_values) != 1:
            reject("missing_gene_rna" if not gene_values else "nonunique_gene_rna")
            continue
        if gene_values[0] is None:
            reject("invalid_gene_rna")
            continue
        records.append({
            "unit_ref": "u_" + compare.sha(compare.canonical(key))[:32],
            "patient": patient, "peptide": peptide, "hla": hla,
            "gene": row["Gene_Symbol"], "gene_id": row["Gene_ID"],
            "measured_rna_tpm": expression, "measured_gene_rna": gene_values[0],
            "el_percentile": el,
            "chromosome": "chrM" if chromosome == "MT" else "chr" + chromosome,
            "position": int(position), "ref": ref, "alt": alt,
        })
        patients[patient]["retained"] += 1
        duplicate_rows_collapsed += len(rows) - 1

    if (not records or any(not p["retained"] for p in patients.values())
            or len({r["unit_ref"] for r in records}) != len(records)):
        raise ValueError("Incomplete patient coverage, empty candidates, or unit-ref collision")
    input_rows = sum(p["input_rows"] for p in patients.values())
    if input_rows != len(records) + duplicate_rows_collapsed + sum(excluded_rows.values()):
        raise ValueError("Exclusion accounting does not reconcile")
    if compare.digest(SOURCE) != source_hash:
        raise ValueError("Source changed during preparation")

    audit = {
        "study": "IMPROVE", "cohort": "bladder", "schema_version": 1,
        "scope": "Variant-capable input readiness only; no prediction or evaluation performed",
        "source": {"path": str(SOURCE.relative_to(ROOT)), "sha256": source_hash,
                   "members": hashes},
        "parsing": parsing,
        "selection": {
            "candidate_pool": CANDIDATES,
            "cohort_values": {"candidate": "bladder", "confirmation": "Bladder"},
            "exact_key": ["patient", "peptide", "hla"],
            "unit_ref": "u_ + first 32 hex characters of SHA256(compare.canonical([patient, peptide, hla]))",
            "peptide": "8-12 canonical uppercase amino acids; no I/L equivalence or trimming",
            "hla": "Exact class-I two-field allele; optional asterisk standardized",
            "numeric_inputs": "Finite nonnegative Expression_Level, RankEL_4.1, and gene-RNA mean_exp",
            "candidate_duplicates": "Collapse identical input projections; reject conflicting keys",
            "confirmation_join": "Exactly one patient/peptide/HLA row with identical sample and source genomic position",
            "gene_rna_join": "Exactly one Sample/hugo_symbol row; gene symbol must identify one Gene_ID in bladder candidates",
            "exclusion_counts": "Sequential first-failure reasons; rows and exact keys counted separately",
        },
        "coordinates": {
            "assembly": "GRCh38",
            "assembly_basis": "Source confirmation coordinates, as specified for this preparation; no liftover or independent FASTA validation",
            "position": "1-based Genomic_Position_vcf; must equal candidate and confirmation Genomic_Position",
            "alleles": "Confirmation REF/ALT; distinct single A/C/G/T bases only",
            "chromosome": "chr-prefixed primary chromosome; MT becomes chrM",
        },
        "field_sources": {
            "gene": "Candidate Gene_Symbol", "gene_id": "Candidate Gene_ID",
            "measured_rna_tpm": "Candidate Expression_Level, retained as supplied candidate-associated TPM",
            "measured_gene_rna": "Separate sample/gene mean_exp from gene-RNA table; no substitution, rescaling, or equivalence to Expression_Level assumed",
            "el_percentile": "Candidate RankEL_4.1; no recomputation",
            "chromosome_position_ref_alt": "Confirmation Chr/Genomic_Position_vcf/REF/ALT",
        },
        "candidate_schema": {field: ("integer" if field == "position" else "number" if field in
                             {"measured_rna_tpm", "measured_gene_rna", "el_percentile"} else "string")
                             for field in FIELDS},
        "counts": {
            "bladder_input_rows": input_rows, "bladder_input_patients": len(patients),
            "canonical_exact_keys": len(grouped), "duplicate_rows_collapsed": duplicate_rows_collapsed,
            "excluded_rows": {reason: excluded_rows[reason] for reason in EXCLUSIONS},
            "excluded_exact_keys": {reason: excluded_keys[reason] for reason in EXCLUSIONS},
            "retained_candidates": len(records), "retained_patients": len(patients),
            "retained_genes": len({r["gene_id"] for r in records}),
        },
        "patients": dict(sorted(patients.items())),
        "candidates_canonical_sha256": compare.sha(compare.canonical(records)),
        "outcome_cells_accessed": False,
    }
    save_pair([(WORK / "candidates.json", records), (WORK / "preparation_audit.json", audit)])
    print(f"Prepared {len(records)} SNV candidates across {len(patients)}/24 bladder patients; no inference or evaluation.")
    print("Excluded rows: " + str(dict(sorted(excluded_rows.items()))))


if __name__ == "__main__":
    if len(sys.argv) != 1:
        raise SystemExit("This preparation runner accepts no arguments")
    prepare()
