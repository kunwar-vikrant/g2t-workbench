from __future__ import annotations

import json
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import urlparse

from . import __version__
from .contracts import load_json
from .pipeline import analyze_payload
from .validation import ValidationError


PROJECT_ROOT = Path(__file__).resolve().parents[2]
STATIC_ROOT = PROJECT_ROOT / "static"
EXAMPLE_ROOT = PROJECT_ROOT / "examples"
SCHEMA_ROOT = PROJECT_ROOT / "schemas"
VALIDATION_ROOT = PROJECT_ROOT / "outputs" / "independent_validation_20261123"
COHORT_ROOT = PROJECT_ROOT / "outputs" / "patient_linked_validation_20261123"
OUTREACH_ROOT = PROJECT_ROOT / "outputs" / "research_outreach_20261123"
PROVIDER_ROOT = PROJECT_ROOT / "outputs" / "provider_review_20261123"
ASSAY_ROOT = PROJECT_ROOT / "outputs" / "assay_ranker_v03_20261123"
DEVELOPMENT_ROOT = PROJECT_ROOT / "outputs" / "assay_development_v04_20261123"
MAX_REQUEST_BYTES = 5 * 1024 * 1024


class WorkbenchHandler(BaseHTTPRequestHandler):
    server_version = "G2TWorkbench/0.2"

    def setup(self) -> None:
        super().setup()
        self.connection.settimeout(10)

    def _headers(self, status: int, content_type: str) -> None:
        self.send_response(status)
        self.send_header("Content-Type", content_type)
        self.send_header("Cache-Control", "no-store")
        self.send_header("X-Content-Type-Options", "nosniff")
        self.send_header("X-Frame-Options", "DENY")
        self.send_header("Referrer-Policy", "no-referrer")
        self.end_headers()

    def _json(self, status: int, payload: dict[str, object]) -> None:
        data = json.dumps(payload, indent=2).encode("utf-8")
        self._headers(status, "application/json; charset=utf-8")
        self.wfile.write(data)

    def _file(self, path: Path, content_type: str) -> None:
        try:
            data = path.read_bytes()
        except OSError:
            self._json(HTTPStatus.NOT_FOUND, {"error": "not found"})
            return
        self._headers(HTTPStatus.OK, content_type)
        self.wfile.write(data)

    def do_GET(self) -> None:  # noqa: N802
        path = urlparse(self.path).path
        routes = {
            "/": (STATIC_ROOT / "index.html", "text/html; charset=utf-8"),
            "/app.js": (STATIC_ROOT / "app.js", "text/javascript; charset=utf-8"),
            "/styles.css": (STATIC_ROOT / "styles.css", "text/css; charset=utf-8"),
            "/examples/demo_case.json": (EXAMPLE_ROOT / "demo_case.json", "application/json; charset=utf-8"),
            "/examples/hcc1395_reference.json": (PROJECT_ROOT / "outputs" / "hcc1395_v02_case.json", "application/json; charset=utf-8"),
            "/api/schema": (SCHEMA_ROOT / "case.schema.json", "application/schema+json; charset=utf-8"),
            "/validation": (VALIDATION_ROOT / "report.html", "text/html; charset=utf-8"),
            "/validation/": (VALIDATION_ROOT / "report.html", "text/html; charset=utf-8"),
            "/validation/human.json": (VALIDATION_ROOT / "human_peptide_01" / "evaluation.json", "application/json; charset=utf-8"),
            "/validation/human_peptide_01/evaluation.json": (VALIDATION_ROOT / "human_peptide_01" / "evaluation.json", "application/json; charset=utf-8"),
            "/validation/canine.json": (VALIDATION_ROOT / "canine_binding_audit.json", "application/json; charset=utf-8"),
            "/validation/canine_binding_audit.json": (VALIDATION_ROOT / "canine_binding_audit.json", "application/json; charset=utf-8"),
            "/validation/software.json": (VALIDATION_ROOT / "software_verification_full.json", "application/json; charset=utf-8"),
            "/validation/software_verification_full.json": (VALIDATION_ROOT / "software_verification_full.json", "application/json; charset=utf-8"),
            "/validation/manifest.json": (VALIDATION_ROOT / "download_manifest.json", "application/json; charset=utf-8"),
            "/validation/download_manifest.json": (VALIDATION_ROOT / "download_manifest.json", "application/json; charset=utf-8"),
            "/validation/README.txt": (VALIDATION_ROOT / "README.txt", "text/plain; charset=utf-8"),
            "/validation/patient-linked/": (COHORT_ROOT / "report.html", "text/html; charset=utf-8"),
            "/research-outreach/": (OUTREACH_ROOT / "report.html", "text/html; charset=utf-8"),
            "/validation/provider-review/": (PROVIDER_ROOT / "report.html", "text/html; charset=utf-8"),
            "/validation/model-development/": (DEVELOPMENT_ROOT / "report.html", "text/html; charset=utf-8"),
        }
        # Fixed filenames only: public research results, never arbitrary paths.
        for name in ("human_model_02/evaluation.json", "human_model_02/development_cv.json",
                     "source_qualification.json", "canine_linked_audit.json", "unexposed_subset_evaluation.json",
                     "software_verification.json", "numeric_verification.json", "validation_status.json"):
            routes["/validation/patient-linked/" + name] = (COHORT_ROOT / name, "application/json; charset=utf-8")
        for name in ("README.txt", "human_data_request.txt", "canine_data_request.txt"):
            routes["/validation/patient-linked/" + name] = (COHORT_ROOT / name, "text/plain; charset=utf-8")
        for name in ("messages.json", "sent_items_verified.json", "dataset_qualification.json", "reserve_plan.json",
                     "source_manifest.json", "ketelaars_candidate_features.json", "tg4050_candidate_features.json"):
            routes["/research-outreach/" + name] = (OUTREACH_ROOT / name, "application/json; charset=utf-8")
        routes["/research-outreach/README.txt"] = (OUTREACH_ROOT / "README.txt", "text/plain; charset=utf-8")
        for name in ("summary.json", "evaluation.json", "software_verification.json", "numeric_verification.json"):
            routes["/validation/provider-review/" + name] = (PROVIDER_ROOT / name, "application/json; charset=utf-8")
        for name in ("evaluation.json", "development_cv.json"):
            routes["/validation/provider-review/assay-ranker/" + name] = (ASSAY_ROOT / name, "application/json; charset=utf-8")
        routes["/validation/provider-review/README.txt"] = (PROVIDER_ROOT / "README.txt", "text/plain; charset=utf-8")
        for name in ("summary.json", "failure_summary.json", "mechanism_evidence.json", "nested_evaluation.json",
                     "final_selection.json", "secondary_evaluation.json", "assay_unit_sensitivity.json",
                     "numeric_verification.json", "software_verification.json", "expression_difference_detail.json"):
            routes["/validation/model-development/" + name] = (DEVELOPMENT_ROOT / name, "application/json; charset=utf-8")
        routes["/validation/model-development/README.txt"] = (DEVELOPMENT_ROOT / "README.txt", "text/plain; charset=utf-8")
        for name in ("summary.json", "nested_evaluation.json", "secondary_evaluation.json", "mechanism_evidence.json",
                     "numeric_verification.json", "software_verification.json", "expression_difference_detail.json"):
            routes["/validation/model-development/" + name] = (DEVELOPMENT_ROOT / name, "application/json; charset=utf-8")
        routes["/validation/model-development/README.txt"] = (DEVELOPMENT_ROOT / "README.txt", "text/plain; charset=utf-8")
        if path in {"/validation", "/validation/patient-linked", "/validation/provider-review", "/validation/model-development", "/research-outreach"}:
            self.send_response(HTTPStatus.FOUND)
            self.send_header("Location", path + "/")
            self.send_header("Cache-Control", "no-store")
            self.end_headers()
            return
        if path == "/api/health":
            self._json(HTTPStatus.OK, {"status": "ok", "version": __version__, "mode": "research_use_only"})
        elif path in routes:
            self._file(*routes[path])
        else:
            self._json(HTTPStatus.NOT_FOUND, {"error": "not found"})

    def do_POST(self) -> None:  # noqa: N802
        if urlparse(self.path).path != "/api/analyze":
            self._json(HTTPStatus.NOT_FOUND, {"error": "not found"})
            return

        try:
            content_length = int(self.headers.get("Content-Length", "0"))
        except ValueError:
            self._json(HTTPStatus.BAD_REQUEST, {"error": "invalid Content-Length"})
            return
        if content_length <= 0 or content_length > MAX_REQUEST_BYTES:
            self._json(HTTPStatus.REQUEST_ENTITY_TOO_LARGE, {"error": "request must be between 1 byte and 5 MiB"})
            return

        try:
            payload = load_json(self.rfile.read(content_length))
            result = analyze_payload(payload, evidence_root=getattr(self.server, "evidence_root", None))
        except (json.JSONDecodeError, UnicodeDecodeError):
            self._json(HTTPStatus.BAD_REQUEST, {"error": "body must be valid UTF-8 JSON"})
            return
        except TimeoutError:
            self._json(HTTPStatus.REQUEST_TIMEOUT, {"error": "request body timed out"})
            return
        except (KeyError, TypeError, ValidationError, ValueError) as exc:
            self._json(HTTPStatus.UNPROCESSABLE_ENTITY, {"error": str(exc)})
            return

        self._json(HTTPStatus.OK, result)

    def log_message(self, format: str, *args: object) -> None:
        print(f"{self.address_string()} - {format % args}")


def serve(host: str = "127.0.0.1", port: int = 8787, *, evidence_root: Path | None = None) -> None:
    server = ThreadingHTTPServer((host, port), WorkbenchHandler)
    server.evidence_root = evidence_root
    print(f"G2T Workbench {__version__} running at http://{host}:{port}")
    print("Research use only. Press Ctrl-C to stop.")
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        server.server_close()
