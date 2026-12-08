"""Fetch bounded, public source artifacts only; never run downloaded code."""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import urllib.request
import zipfile


def checksum(path, algorithm="sha256"):
    h = hashlib.new(algorithm, usedforsecurity=False)
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024*1024), b""):
            h.update(block)
    return h.hexdigest()


def retrieve(spec, root):
    path = root / spec["filename"]
    existed = path.exists() and path.stat().st_size > 0
    if not existed:
        request = urllib.request.Request(spec["url"], headers={"User-Agent": "G2T-public-research-reproduction/1"})
        with urllib.request.urlopen(request, timeout=45) as response, path.open("xb") as output:
            total = 0
            for block in iter(lambda: response.read(1024*1024), b""):
                total += len(block)
                if total > spec["max_bytes"]:
                    raise ValueError("source exceeds download cap")
                output.write(block)
    if path.stat().st_size == 0 or path.stat().st_size > spec["max_bytes"]:
        raise ValueError("empty or oversized source artifact")
    if spec.get("md5") and checksum(path, "md5") != spec["md5"]:
        raise ValueError("source MD5 mismatch for " + spec["filename"])
    if spec["filename"].endswith(".xlsx") and not zipfile.is_zipfile(path):
        raise ValueError("spreadsheet response is not a real XLSX archive")
    return {**spec, "path": str(path), "sha256": checksum(path), "size_bytes": path.stat().st_size,
            "acquisition": "verified existing download" if existed else "downloaded", "verified": True}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path("work/public_validation_20261123"))
    parser.add_argument("--manifest", type=Path, default=Path("outputs/public_validation_20261123/download_manifest.json"))
    args = parser.parse_args()
    if args.manifest.exists():
        raise ValueError("manifest exists; do not overwrite recorded downloads")
    args.root.mkdir(parents=True, exist_ok=True)
    specs = [{"filename": "NCI_NmersTestingSet_original.txt", "url": "https://ndownloader.figshare.com/files/26040932",
              "md5": "437cd447fb50c44a8c89119fa16c9c1f", "max_bytes": 10000000,
              "species": "human", "license": "CC BY 4.0; Jared Gartner, NIH Figshare v2",
              "publication": "https://doi.org/10.1038/s43018-021-00197-6", "role": "already-inspected retrospective reproduction"}]
    for i in range(2, 7):
        specs.append({"filename": f"canine_DataS{i}.xlsx",
                      "url": f"https://ars.els-cdn.com/content/image/1-s2.0-S2589004226013507-mmc{i+1}.xlsx",
                      "max_bytes": 2000000, "species": "canine", "license": "CC BY-NC-ND 4.0; Kaabinejadian et al., 2026; original files unchanged",
                      "publication": "https://doi.org/10.1016/j.isci.2026.115975", "role": "presentation-positive assay data, not T-cell labels"})
    metadata_path = args.root / "canine_dataverse_metadata.json"
    metadata = json.loads(metadata_path.read_text())
    version = metadata["data"]["latestVersion"]
    if metadata["status"] != "OK" or version["versionNumber"] != 1 or version["versionMinorNumber"] != 0:
        raise ValueError("unexpected Dataverse metadata/version; review before downloading")
    for record in version["files"]:
        f = record["dataFile"]
        if f["checksum"]["type"] != "MD5" or type(f["id"]) is not int or f["filesize"] > 1000000:
            raise ValueError("unexpected public assay-file metadata")
        specs.append({"filename": f"canine_panel_{f['id']}.RCC", "url": f"https://dataverse.harvard.edu/api/access/datafile/{f['id']}",
                      "md5": f["checksum"]["value"], "max_bytes": 1000000, "species": "canine",
                      "original_filename": f["filename"], "license": "CC0 1.0; Harvard Dataverse doi:10.7910/DVN/5ZECKM v1",
                      "publication": "https://doi.org/10.1136/jitc-2025-011817", "role": "NanoString gene-panel counts, not WES/RNA-seq variants"})
    with ThreadPoolExecutor(max_workers=4) as pool:
        results = list(pool.map(lambda spec: retrieve(spec, args.root), specs))
    result = {"run_date": "2026-11-23", "files": results, "source_artifacts": len(results),
              "dataverse_metadata_sha256": checksum(metadata_path),
              "not_acquired": [
                  {"url": "https://ndownloader.figshare.com/files/41359212", "status": "HTTP 403", "description": "NeoRanking human mutation-feature table; not used"},
                  {"url": "https://figshare.com/s/2462b62bb6630fe2d257", "status": "empty response in this environment", "description": "author-linked human mutation table landing page; not data"},
                  {"url": "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC13200046/supplementaryFiles", "status": "XML service connection-error response, not ZIP data", "description": "publisher XLSX files acquired instead"}],
              "clinical_use": "none; downloaded public retrospective research artifacts only"}
    args.manifest.parent.mkdir(parents=True, exist_ok=True)
    with args.manifest.open("x", encoding="utf-8") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")
    print(f"Verified {len(results)} public source artifacts; saved {args.manifest}")


if __name__ == "__main__":
    main()
