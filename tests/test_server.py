from __future__ import annotations

import json
import threading
import unittest
import urllib.error
import urllib.request
from http.server import ThreadingHTTPServer
from pathlib import Path

from g2t.server import WorkbenchHandler


ROOT = Path(__file__).resolve().parents[1]


class ServerTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        try:
            cls.server = ThreadingHTTPServer(("127.0.0.1", 0), WorkbenchHandler)
        except PermissionError as exc:
            raise unittest.SkipTest("runtime sandbox does not permit loopback sockets") from exc
        cls.thread = threading.Thread(target=cls.server.serve_forever, daemon=True)
        cls.thread.start()
        cls.base_url = f"http://127.0.0.1:{cls.server.server_port}"

    @classmethod
    def tearDownClass(cls) -> None:
        cls.server.shutdown()
        cls.server.server_close()
        cls.thread.join(timeout=2)

    def test_health(self) -> None:
        with urllib.request.urlopen(f"{self.base_url}/api/health") as response:
            payload = json.load(response)
        self.assertEqual(payload["status"], "ok")
        self.assertEqual(payload["mode"], "research_use_only")

    def test_validation_routes_are_fixed_and_do_not_expose_paths(self) -> None:
        report = ROOT / "outputs" / "independent_validation_20261123" / "report.html"
        if report.exists():
            with urllib.request.urlopen(f"{self.base_url}/validation") as response:
                self.assertIn(b"Human and dog validation", response.read())
        for path in ("/validation/../model.json", "/validation/predictions.json", "/validation/arbitrary.json"):
            with self.assertRaises(urllib.error.HTTPError) as context:
                urllib.request.urlopen(self.base_url + path)
            self.assertEqual(context.exception.code, 404)
            context.exception.close()

    def test_patient_linked_results_have_fixed_routes(self) -> None:
        report = ROOT / "outputs" / "patient_linked_validation_20261123" / "report.html"
        if report.exists():
            with urllib.request.urlopen(f"{self.base_url}/validation/patient-linked/") as response:
                self.assertIn(b"Patient-linked human and dog", response.read())
        with self.assertRaises(urllib.error.HTTPError) as context:
            urllib.request.urlopen(self.base_url + "/validation/patient-linked/human_model_02/models.json")
        self.assertEqual(context.exception.code, 404)
        context.exception.close()

    def test_reference_loader_endpoint_is_explicitly_whitelisted(self) -> None:
        # A clean checkout can lack the downloaded fixture; no arbitrary file
        # path may be used as a substitute for this one public reference route.
        reference = ROOT / "outputs" / "hcc1395_v02_case.json"
        if reference.exists():
            with urllib.request.urlopen(f"{self.base_url}/examples/hcc1395_reference.json") as response:
                payload = json.load(response)
            self.assertEqual(payload["case"]["case_id"], "HCC1395-REFERENCE")
        else:
            with self.assertRaises(urllib.error.HTTPError) as context:
                urllib.request.urlopen(f"{self.base_url}/examples/hcc1395_reference.json")
            self.assertEqual(context.exception.code, 404)
            context.exception.close()

    def test_analysis(self) -> None:
        data = (ROOT / "examples" / "demo_case.json").read_bytes()
        request = urllib.request.Request(
            f"{self.base_url}/api/analyze",
            data=data,
            headers={"Content-Type": "application/json"},
            method="POST",
        )
        with urllib.request.urlopen(request) as response:
            payload = json.load(response)
        self.assertEqual(payload["summary"]["candidate_count"], 6)
        self.assertEqual(payload["summary"]["selected_count"], 0)

    def test_invalid_payload_returns_422(self) -> None:
        request = urllib.request.Request(
            f"{self.base_url}/api/analyze",
            data=b"{}",
            headers={"Content-Type": "application/json"},
            method="POST",
        )
        with self.assertRaises(urllib.error.HTTPError) as context:
            urllib.request.urlopen(request)
        self.assertEqual(context.exception.code, 422)
        context.exception.close()

    def test_false_string_and_duplicate_json_return_422(self) -> None:
        payload = json.loads((ROOT / "examples" / "demo_case.json").read_text())
        payload["case"]["matched_normal"] = "false"
        for content in (json.dumps(payload).encode(), b'{"case":{},"case":{}}', b'{"candidates":NaN}', b'null'):
            with self.subTest(content=content[:70]):
                request = urllib.request.Request(f"{self.base_url}/api/analyze", data=content,
                                                 headers={"Content-Type": "application/json"}, method="POST")
                with self.assertRaises(urllib.error.HTTPError) as context:
                    urllib.request.urlopen(request)
                self.assertEqual(context.exception.code, 422)
                context.exception.close()


if __name__ == "__main__":
    unittest.main()
