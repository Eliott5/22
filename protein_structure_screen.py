#!/usr/bin/env python3
"""Search structurally similar proteins from online structure databases.

Enhancements:
1) support --query-pdb-id to fetch query structure directly from RCSB.
2) include clickable target URLs (RCSB / AlphaFold) in terminal output and CSV.
"""

from __future__ import annotations

import argparse
import csv
import json
import mimetypes
import re
import tempfile
import time
import urllib.error
import urllib.request
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

DEFAULT_API_BASE = "https://search.foldseek.com/api"
DEFAULT_DATABASES = ["pdb100"]
SUPPORTED_SUFFIXES = {".pdb", ".cif", ".mmcif", ".ent"}


@dataclass
class RemoteHit:
    rank: int
    target: str
    target_url: str
    evalue: Optional[str]
    bits: Optional[str]
    fident: Optional[str]
    alnlen: Optional[str]
    source_db: str


def validate_query_file(query_path: Path) -> None:
    if not query_path.exists() or not query_path.is_file():
        raise FileNotFoundError(f"Query file not found: {query_path}")
    if query_path.suffix.lower() not in SUPPORTED_SUFFIXES:
        raise ValueError(
            f"Unsupported format: {query_path.suffix}. Use one of {sorted(SUPPORTED_SUFFIXES)}"
        )


def download_pdb_query(pdb_id: str) -> Tuple[tempfile.TemporaryDirectory, Path]:
    pdb_id = pdb_id.strip().lower()
    if not re.fullmatch(r"[a-z0-9]{4}", pdb_id):
        raise ValueError("--query-pdb-id must be 4 alphanumeric chars, e.g. 1crn")

    url = f"https://files.rcsb.org/download/{pdb_id.upper()}.pdb"
    tmp_dir = tempfile.TemporaryDirectory(prefix="foldseek_query_")
    out_path = Path(tmp_dir.name) / f"{pdb_id}.pdb"

    req = urllib.request.Request(url, headers={"User-Agent": "protein-structure-screen/1.0"})
    try:
        with urllib.request.urlopen(req, timeout=60) as resp:
            data = resp.read()
    except urllib.error.HTTPError as exc:
        tmp_dir.cleanup()
        raise RuntimeError(f"Failed to download PDB {pdb_id.upper()} from RCSB: HTTP {exc.code}") from exc

    out_path.write_bytes(data)
    return tmp_dir, out_path


def _multipart_form_data(fields: List[tuple[str, str]], file_field: tuple[str, Path]) -> tuple[bytes, str]:
    boundary = f"----FoldseekBoundary{int(time.time() * 1000)}"
    chunks: List[bytes] = []

    for name, value in fields:
        chunks.extend(
            [
                f"--{boundary}\r\n".encode(),
                f'Content-Disposition: form-data; name="{name}"\r\n\r\n'.encode(),
                f"{value}\r\n".encode(),
            ]
        )

    field_name, file_path = file_field
    mime = mimetypes.guess_type(file_path.name)[0] or "application/octet-stream"
    file_bytes = file_path.read_bytes()
    chunks.extend(
        [
            f"--{boundary}\r\n".encode(),
            (
                f'Content-Disposition: form-data; name="{field_name}"; '
                f'filename="{file_path.name}"\r\n'
            ).encode(),
            f"Content-Type: {mime}\r\n\r\n".encode(),
            file_bytes,
            b"\r\n",
        ]
    )

    chunks.append(f"--{boundary}--\r\n".encode())
    body = b"".join(chunks)
    content_type = f"multipart/form-data; boundary={boundary}"
    return body, content_type


def _http_json(req: urllib.request.Request, timeout_sec: int) -> Dict:
    with urllib.request.urlopen(req, timeout=timeout_sec) as resp:
        data = resp.read().decode("utf-8")
    return json.loads(data)


def submit_ticket(
    api_base: str,
    query_file: Path,
    databases: Sequence[str],
    mode: str,
    iterative: bool,
    timeout_sec: int,
) -> str:
    url = f"{api_base.rstrip('/')}/ticket"
    fields: List[tuple[str, str]] = [("mode", mode), ("iterativesearch", str(iterative).lower())]
    fields.extend(("database[]", db) for db in databases)
    body, content_type = _multipart_form_data(fields, ("q", query_file))

    req = urllib.request.Request(
        url,
        data=body,
        method="POST",
        headers={"Content-Type": content_type, "Accept": "application/json"},
    )
    payload = _http_json(req, timeout_sec)
    ticket_id = payload.get("id")
    if not ticket_id:
        raise RuntimeError(f"Ticket submission failed: {json.dumps(payload, ensure_ascii=False)}")
    return str(ticket_id)


def poll_until_complete(
    api_base: str,
    ticket_id: str,
    poll_interval: float,
    timeout_sec: int,
) -> Dict:
    status_url = f"{api_base.rstrip('/')}/ticket/{ticket_id}"
    start = time.time()

    while True:
        if time.time() - start > timeout_sec:
            raise TimeoutError(f"Timed out waiting for Foldseek ticket {ticket_id}.")

        req = urllib.request.Request(status_url, headers={"Accept": "application/json"})
        payload = _http_json(req, timeout_sec)
        status = str(payload.get("status", "")).upper()

        if status == "COMPLETE":
            return payload
        if status == "ERROR":
            raise RuntimeError(f"Foldseek returned ERROR for ticket {ticket_id}: {payload}")

        time.sleep(poll_interval)


def fetch_results(api_base: str, ticket_id: str, timeout_sec: int) -> Dict:
    result_url = f"{api_base.rstrip('/')}/result/{ticket_id}/0"
    req = urllib.request.Request(result_url, headers={"Accept": "application/json"})
    return _http_json(req, timeout_sec)


def _target_to_url(target: str, source_db: str) -> str:
    db = source_db.lower()

    if "afdb" in db or target.startswith("AF-"):
        m = re.search(r"AF-([A-Z0-9]+)-F\d", target)
        if m:
            return f"https://alphafold.ebi.ac.uk/entry/{m.group(1)}"
        return ""

    # PDB target examples can be: 1abc, 1abc_A, 1abc.pdb
    m = re.match(r"([0-9][a-zA-Z0-9]{3})", target)
    if m:
        return f"https://www.rcsb.org/structure/{m.group(1).upper()}"

    return ""


def extract_hits(result_payload: Dict, top_k: int) -> List[RemoteHit]:
    hits: List[RemoteHit] = []

    result_sets = result_payload.get("results", [])
    if isinstance(result_sets, list):
        for rset in result_sets:
            db = str(rset.get("db") or rset.get("database") or "unknown")
            alignments = rset.get("alignments") or rset.get("hits") or []
            for ali in alignments:
                target = str(ali.get("target") or ali.get("t") or "unknown")
                hits.append(
                    RemoteHit(
                        rank=0,
                        target=target,
                        target_url=_target_to_url(target, db),
                        evalue=_safe_str(ali.get("evalue") or ali.get("eval")),
                        bits=_safe_str(ali.get("bits")),
                        fident=_safe_str(ali.get("fident") or ali.get("pident")),
                        alnlen=_safe_str(ali.get("alnlen")),
                        source_db=db,
                    )
                )

    if not hits and isinstance(result_payload.get("alignments"), list):
        db = str(result_payload.get("db") or "unknown")
        for ali in result_payload["alignments"]:
            target = str(ali.get("target") or "unknown")
            hits.append(
                RemoteHit(
                    rank=0,
                    target=target,
                    target_url=_target_to_url(target, db),
                    evalue=_safe_str(ali.get("evalue")),
                    bits=_safe_str(ali.get("bits")),
                    fident=_safe_str(ali.get("fident")),
                    alnlen=_safe_str(ali.get("alnlen")),
                    source_db=db,
                )
            )

    def score(h: RemoteHit) -> float:
        try:
            return float(h.evalue) if h.evalue is not None else float("inf")
        except ValueError:
            return float("inf")

    hits.sort(key=score)
    trimmed = hits[:top_k]
    for idx, hit in enumerate(trimmed, start=1):
        hit.rank = idx
    return trimmed


def _safe_str(value: object) -> Optional[str]:
    if value is None:
        return None
    return str(value)


def write_csv(hits: Iterable[RemoteHit], output_csv: Path) -> None:
    output_csv.parent.mkdir(parents=True, exist_ok=True)
    with output_csv.open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(["rank", "target", "target_url", "database", "evalue", "bits", "fident", "alnlen"])
        for h in hits:
            writer.writerow([h.rank, h.target, h.target_url, h.source_db, h.evalue, h.bits, h.fident, h.alnlen])


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Search similar protein structures from online databases via Foldseek API."
    )
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--query", type=Path, help="Query structure file (.pdb/.cif/.mmcif)")
    source.add_argument("--query-pdb-id", help="Use RCSB PDB ID as query, e.g. 1crn")
    parser.add_argument(
        "--databases",
        nargs="+",
        default=DEFAULT_DATABASES,
        help="Online databases, e.g. pdb100 afdb50",
    )
    parser.add_argument("--mode", default="3diaa", help="Foldseek mode: 3diaa, tmalign, etc.")
    parser.add_argument("--iterative", action="store_true", help="Enable iterative search")
    parser.add_argument("--top-k", type=int, default=20, help="Top K hits to save")
    parser.add_argument("--output-csv", type=Path, default=Path("results/remote_similar_hits.csv"))
    parser.add_argument("--api-base", default=DEFAULT_API_BASE, help="Foldseek API base URL")
    parser.add_argument("--poll-interval", type=float, default=2.0, help="Polling interval in seconds")
    parser.add_argument("--timeout-sec", type=int, default=300, help="HTTP timeout / overall poll timeout")
    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    tmp_dir: Optional[tempfile.TemporaryDirectory] = None
    try:
        if args.query_pdb_id:
            tmp_dir, query_path = download_pdb_query(args.query_pdb_id)
            print(f"Downloaded query from RCSB: {query_path}")
        else:
            query_path = args.query
            validate_query_file(query_path)

        ticket_id = submit_ticket(
            api_base=args.api_base,
            query_file=query_path,
            databases=args.databases,
            mode=args.mode,
            iterative=args.iterative,
            timeout_sec=args.timeout_sec,
        )
        print(f"Ticket submitted: {ticket_id}")

        complete_payload = poll_until_complete(
            api_base=args.api_base,
            ticket_id=ticket_id,
            poll_interval=args.poll_interval,
            timeout_sec=args.timeout_sec,
        )

        try:
            result_payload = fetch_results(args.api_base, ticket_id, args.timeout_sec)
        except urllib.error.HTTPError:
            result_payload = complete_payload

        hits = extract_hits(result_payload, top_k=args.top_k)
        write_csv(hits, args.output_csv)

        if not hits:
            print("No hits found (or API payload format not recognized).")
            print(f"Saved empty/partial result CSV: {args.output_csv}")
            return 0

        print("Top hits:")
        for h in hits:
            print(
                f"{h.rank:>2}. target={h.target} | db={h.source_db} | "
                f"evalue={h.evalue} | url={h.target_url or 'N/A'}"
            )
        print(f"CSV saved: {args.output_csv}")
        return 0
    finally:
        if tmp_dir is not None:
            tmp_dir.cleanup()


if __name__ == "__main__":
    raise SystemExit(main())
