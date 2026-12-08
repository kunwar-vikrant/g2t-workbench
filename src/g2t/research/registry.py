from __future__ import annotations

from datetime import UTC, datetime
import hashlib
import json
import math
from pathlib import Path
import re
import sqlite3
from typing import Any

from ..contracts import ValidationError, load_json, object_value, text_value


FEATURES = ("binding_ic50_nm", "binding_percentile", "presentation_percentile", "expression_tpm",
            "expression_decile", "rna_vaf", "vaf_decile", "rna_variant_present")
ROLES = {"development", "inspected_evaluation", "sealed_test"}
ID = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]{1,95}$")
HLA = re.compile(r"^HLA-(?:A|B|C)\*[0-9]{2,3}:[0-9]{2,3}(?::[0-9]{2,3})?$")


def canonical(value: Any) -> str:
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)


def digest(value: Any) -> str:
    return hashlib.sha256(canonical(value).encode()).hexdigest()


def file_digest(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def _identifier(value, name):
    if not isinstance(value, str) or not ID.fullmatch(value):
        raise ValidationError(f"{name} must be a pseudonymous identifier")
    return value


def normalize_dataset(document: dict, role: str) -> dict:
    document = object_value(document, "research dataset")
    if role not in ROLES:
        raise ValidationError("unknown dataset role")
    required = {"dataset_id", "study_id", "subject_namespace", "endpoint", "unit", "assay_method",
                "label_definition", "source", "feature_methods", "upstream_predictor", "records"}
    if set(document) != required:
        raise ValidationError("dataset fields differ from the research contract: " + ", ".join(sorted(set(document) ^ required)))
    for name in ("study_id", "subject_namespace", "assay_method", "label_definition"):
        text_value(document[name], name)
    _identifier(document["dataset_id"], "dataset_id")
    if document["endpoint"] not in {"t_cell_response", "peptide_presentation"}:
        raise ValidationError("unsupported experimental endpoint")
    if document["unit"] not in {"peptide_hla", "mutation_window"}:
        raise ValidationError("unit must be peptide_hla or mutation_window")
    source = object_value(document["source"], "source")
    if set(source) != {"url", "sha256", "license", "version"}:
        raise ValidationError("source requires url, sha256, license, and version")
    if not isinstance(source["url"], str) or not source["url"].startswith("https://"):
        raise ValidationError("source URL must be HTTPS")
    if not isinstance(source["sha256"], str) or not re.fullmatch(r"[0-9a-f]{64}", source["sha256"]):
        raise ValidationError("invalid source digest")
    for key in ("license", "version"):
        text_value(source[key], f"source.{key}")
    methods = object_value(document["feature_methods"], "feature methods")
    if set(methods) != set(FEATURES):
        raise ValidationError("every supported feature needs a method/units description, including missing features")
    for key, value in methods.items():
        text_value(value, key)
    predictor = object_value(document["upstream_predictor"], "upstream predictor")
    if set(predictor) != {"name", "version", "training_overlap"}:
        raise ValidationError("upstream predictor requires name, version, training_overlap")
    for key, value in predictor.items():
        text_value(value, f"upstream predictor {key}")
    rows = document["records"]
    if not isinstance(rows, list) or not 1 <= len(rows) <= 200000:
        raise ValidationError("research dataset requires 1-200000 records; partition larger studies explicitly")
    normalized, ids, units = [], set(), {}
    keys = {"record_id", "subject_id", "peptide", "hla_allele", "assay_context", "source_row", "features", "label"}
    for row in rows:
        row = object_value(row, "research record")
        if set(row) != keys:
            raise ValidationError("research record fields differ from the contract")
        _identifier(row["record_id"], "record_id")
        _identifier(row["subject_id"], "subject_id")
        if row["record_id"] in ids:
            raise ValidationError("duplicate research record ID")
        ids.add(row["record_id"])
        peptide = row["peptide"]
        if not isinstance(peptide, str) or not re.fullmatch(r"[ACDEFGHIKLMNPQRSTVWY]{8,512}", peptide):
            raise ValidationError("research sequence must contain 8-512 canonical amino acids")
        if document["unit"] == "peptide_hla" and len(peptide) > 30:
            raise ValidationError("peptide_hla records must not contain long mutation windows")
        hla = row["hla_allele"]
        if hla is not None and (not isinstance(hla, str) or not HLA.fullmatch(hla)):
            raise ValidationError("research HLA must use canonical class-I allele syntax or null")
        if document["unit"] == "peptide_hla" and hla is None:
            raise ValidationError("peptide_hla requires a restricting HLA allele")
        for key in ("assay_context", "source_row"):
            text_value(row[key], key)
        label = row["label"]
        if role == "sealed_test":
            if label is not None:
                raise ValidationError("sealed_test import must omit all outcome labels")
        elif type(label) is not bool:
            raise ValidationError("labeled research datasets require literal boolean outcomes")
        features = object_value(row["features"], "features")
        if set(features) != set(FEATURES):
            raise ValidationError("unsupported or missing feature keys; use explicit nulls")
        for name, value in features.items():
            if value is not None:
                if type(value) not in (int, float) or value < 0 or value > 1e12 or not math.isfinite(value):
                    raise ValidationError(f"invalid raw numeric feature {name}")
                if name == "rna_vaf" and value > 1:
                    raise ValidationError("RNA VAF must be in [0,1]")
                if name.endswith("percentile") and value > 100:
                    raise ValidationError("percentiles must be in [0,100]")
                if name.endswith("decile") and value > 10:
                    raise ValidationError("deciles must be in [0,10]")
                if name == "rna_variant_present" and value not in (0, 1):
                    raise ValidationError("RNA variant presence must be 0 or 1")
        normalized_features = {k: None if v is None else float(v) for k, v in features.items()}
        unit_key = (row["subject_id"], peptide, hla, row["assay_context"])
        if unit_key in units and units[unit_key] != label:
            raise ValidationError("conflicting outcomes for the same subject, sequence, HLA, and assay context")
        units[unit_key] = label
        normalized.append({**row, "features": normalized_features})
    return {**document, "records": sorted(normalized, key=lambda row: row["record_id"])}


class Registry:
    """Append-only API with source snapshots and a verifiable event hash chain.

    Local filesystem/SQLite administrators remain trusted. Hashes are integrity
    controls, not independent evidence of blinding, consent, or authorship.
    """
    def __init__(self, root: Path):
        self.root = root
        root.mkdir(parents=True, exist_ok=True)
        self.db = sqlite3.connect(root / "registry.sqlite")
        self.db.row_factory = sqlite3.Row
        self.db.execute("PRAGMA foreign_keys=ON")
        self.db.executescript("""
        CREATE TABLE IF NOT EXISTS datasets (
          dataset_id TEXT PRIMARY KEY, role TEXT NOT NULL, document TEXT NOT NULL,
          document_digest TEXT NOT NULL, registered_at TEXT NOT NULL);
        CREATE TABLE IF NOT EXISTS objects (
          object_id TEXT PRIMARY KEY, kind TEXT NOT NULL, document TEXT NOT NULL,
          document_digest TEXT NOT NULL, registered_at TEXT NOT NULL);
        CREATE TABLE IF NOT EXISTS events (
          sequence INTEGER PRIMARY KEY AUTOINCREMENT, timestamp TEXT NOT NULL,
          action TEXT NOT NULL, payload TEXT NOT NULL, previous_hash TEXT NOT NULL,
          event_hash TEXT NOT NULL);
        CREATE TABLE IF NOT EXISTS reveals (
          dataset_id TEXT PRIMARY KEY REFERENCES datasets(dataset_id), run_id TEXT NOT NULL,
          outcomes_digest TEXT NOT NULL, revealed_at TEXT NOT NULL);
        """)

    def close(self):
        self.db.close()

    def _event(self, action: str, payload: dict):
        previous = self.db.execute("SELECT event_hash FROM events ORDER BY sequence DESC LIMIT 1").fetchone()
        previous_hash = previous[0] if previous else "0" * 64
        timestamp = datetime.now(UTC).isoformat()
        content = {"timestamp": timestamp, "action": action, "payload": payload, "previous_hash": previous_hash}
        self.db.execute("INSERT INTO events(timestamp,action,payload,previous_hash,event_hash) VALUES(?,?,?,?,?)",
                        (timestamp, action, canonical(payload), previous_hash, digest(content)))

    def register(self, document: dict, *, raw_artifact: Path, role: str) -> dict:
        document = normalize_dataset(document, role)
        if file_digest(raw_artifact) != document["source"]["sha256"]:
            raise ValidationError("raw source digest mismatch")
        checksum = digest(document)
        identifier = document["dataset_id"]
        # Retain the exact source in the operator-controlled registry. Names are
        # digests; no source-provided pathname is used.
        raw_root = self.root / "sources"
        raw_root.mkdir(exist_ok=True)
        destination = raw_root / document["source"]["sha256"]
        if destination.exists():
            if destination.is_symlink() or file_digest(destination) != document["source"]["sha256"]:
                raise ValidationError("registry source snapshot was altered")
        else:
            import shutil
            with raw_artifact.open("rb") as source, destination.open("xb") as target:
                shutil.copyfileobj(source, target)
            if file_digest(destination) != document["source"]["sha256"]:
                raise ValidationError("source changed while snapshotting")
        with self.db:
            previous = self.db.execute("SELECT document_digest, role FROM datasets WHERE dataset_id=?", (identifier,)).fetchone()
            if previous:
                if previous[0] != checksum or previous[1] != role:
                    raise ValidationError("dataset ID already exists; immutable IDs cannot be replaced or relabeled")
                return self.summary(identifier)
            self.db.execute("INSERT INTO datasets VALUES(?,?,?,?,?)", (identifier, role, canonical(document), checksum, datetime.now(UTC).isoformat()))
            self._event("dataset_registered", {"dataset_id": identifier, "role": role, "digest": checksum})
        return self.summary(identifier)

    def dataset(self, identifier: str) -> tuple[dict, str]:
        row = self.db.execute("SELECT document,document_digest,role FROM datasets WHERE dataset_id=?", (identifier,)).fetchone()
        if row is None:
            raise ValidationError(f"unknown dataset: {identifier}")
        document = load_json(row[0])
        if digest(document) != row[1]:
            raise ValidationError("registry dataset digest mismatch")
        return document, row[2]

    def summary(self, identifier: str) -> dict:
        document, role = self.dataset(identifier)
        labels = [r["label"] for r in document["records"]]
        revealed = self.db.execute("SELECT run_id FROM reveals WHERE dataset_id=?", (identifier,)).fetchone()
        source_reveals = []
        for other in self.db.execute("SELECT dataset_id,run_id FROM reveals").fetchall():
            inspected, _ = self.dataset(other[0])
            if inspected["source"]["sha256"] == document["source"]["sha256"]:
                source_reveals.append(other[1])
        return {"dataset_id": identifier, "role": role, "study_id": document["study_id"], "unit": document["unit"],
                "endpoint": document["endpoint"], "record_count": len(labels),
                "subject_count": len({r["subject_id"] for r in document["records"]}),
                "positive_count": None if role == "sealed_test" else sum(labels),
                "missing_features": {name: sum(r["features"][name] is None for r in document["records"]) for name in FEATURES},
                "document_digest": digest(document), "source_sha256": document["source"]["sha256"],
                "upstream_training_overlap": document["upstream_predictor"]["training_overlap"],
                "revealed_in_run": revealed[0] if revealed else None,
                "source_revealed_in_runs": sorted(source_reveals),
                "current_status": "inspected_after_reveal" if role == "sealed_test" and source_reveals else role}

    def list_datasets(self) -> list[dict]:
        return [self.summary(r[0]) for r in self.db.execute("SELECT dataset_id FROM datasets ORDER BY dataset_id").fetchall()]

    def put_object(self, identifier: str, kind: str, document: dict):
        _identifier(identifier, "object_id")
        with self.db:
            existing = self.db.execute("SELECT document_digest FROM objects WHERE object_id=?", (identifier,)).fetchone()
            if existing:
                raise ValidationError("object ID already exists; plans/models/predictions cannot be overwritten")
            self.db.execute("INSERT INTO objects VALUES(?,?,?,?,?)", (identifier, kind, canonical(document), digest(document), datetime.now(UTC).isoformat()))
            self._event(f"{kind}_recorded", {"object_id": identifier, "digest": digest(document)})

    def get_object(self, identifier: str, kind: str | None = None) -> dict:
        row = self.db.execute("SELECT * FROM objects WHERE object_id=?", (identifier,)).fetchone()
        if row is None or (kind is not None and row["kind"] != kind):
            raise ValidationError("unknown object or wrong object kind")
        document = load_json(row["document"])
        if digest(document) != row["document_digest"]:
            raise ValidationError("registry object digest mismatch")
        return document

    def reveal_once(self, identifier: str, run_id: str, outcomes: list[dict]):
        document, role = self.dataset(identifier)
        predictions = self.get_object(run_id, "predictions")
        if role != "sealed_test" or predictions.get("test_id") != identifier or predictions.get("test_digest") != digest(document):
            raise ValidationError("revealing outcomes requires matching, previously frozen test predictions")
        with self.db:
            if self.db.execute("SELECT 1 FROM reveals WHERE dataset_id=?", (identifier,)).fetchone():
                raise ValidationError("test outcomes already revealed; this cohort is now inspected")
            self.db.execute("INSERT INTO reveals VALUES(?,?,?,?)", (identifier, run_id, digest(outcomes), datetime.now(UTC).isoformat()))
            self._event("test_outcomes_revealed", {"dataset_id": identifier, "run_id": run_id, "digest": digest(outcomes)})

    def verify(self) -> dict:
        previous, count = "0" * 64, 0
        registrations, objects, reveals = {}, {}, {}
        for row in self.db.execute("SELECT * FROM events ORDER BY sequence"):
            content = {"timestamp": row["timestamp"], "action": row["action"], "payload": load_json(row["payload"]), "previous_hash": previous}
            if row["previous_hash"] != previous or digest(content) != row["event_hash"]:
                raise ValidationError("registry event chain mismatch")
            previous, count = row["event_hash"], count + 1
            payload = content["payload"]
            if row["action"] == "dataset_registered":
                registrations[payload["dataset_id"]] = (payload["digest"], payload["role"])
            elif row["action"] == "test_outcomes_revealed":
                reveals[payload["dataset_id"]] = (payload["run_id"], payload["digest"])
            elif "object_id" in payload:
                objects[payload["object_id"]] = (payload["digest"], row["action"][:-9])
        if set(registrations) != {r[0] for r in self.db.execute("SELECT dataset_id FROM datasets")}:
            raise ValidationError("dataset registration events do not match stored datasets")
        if set(objects) != {r[0] for r in self.db.execute("SELECT object_id FROM objects")}:
            raise ValidationError("object registration events do not match stored objects")
        for row in self.db.execute("SELECT dataset_id FROM datasets").fetchall():
            document, role = self.dataset(row[0])
            if registrations[row[0]] != (digest(document), role):
                raise ValidationError("dataset differs from its registration event")
            source = self.root / "sources" / document["source"]["sha256"]
            if source.is_symlink() or file_digest(source) != document["source"]["sha256"]:
                raise ValidationError("registry raw source snapshot mismatch")
        for row in self.db.execute("SELECT object_id,kind FROM objects").fetchall():
            if objects[row[0]] != (digest(self.get_object(row[0])), row[1]):
                raise ValidationError("object differs from its registration event")
        stored_reveals = {r[0]: (r[1], r[2]) for r in self.db.execute("SELECT dataset_id,run_id,outcomes_digest FROM reveals")}
        if reveals != stored_reveals:
            raise ValidationError("reveal events do not match stored reveals")
        return {"verified": True, "event_count": count, "head_hash": previous,
                "scope": "local integrity; no external timestamp, authority, or blindness attestation"}
