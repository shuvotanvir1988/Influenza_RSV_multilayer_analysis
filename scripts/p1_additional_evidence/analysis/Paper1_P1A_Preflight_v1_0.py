#!/usr/bin/env python3
"""Paper 1 additional evidence: G0/G1 inventory and metadata-only preflight."""
import argparse
import collections
import csv
import datetime as dt
import gzip
import hashlib
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys

VERSION = "1.0"
ACCESSION = "GSE111368"
URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE111nnn/GSE111368/matrix/GSE111368_series_matrix.txt.gz"
GEO = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE111368"
TARGET = Path("results/p1_additional_evidence")
EXPECTED_N = 359
TEXT_EXT = {".txt", ".tsv", ".csv", ".md", ".r", ".py", ".sh", ".log", ".json", ".yaml", ".yml"}
SKIP_DIRS = {".git", ".venv", "venv", "__pycache__", ".conda", "node_modules"}
KEYWORDS = re.compile(r"strict[_ -]?10|table[_ .-]*s[_ .-]*11(?![0-9])|all[_ -]?170|(?:^|[^0-9])170[_ -]?(?:gene|program)|session37.*(?:manifest|sha256)|session40.*(?:reproducibility|sha256)", re.I)

def sha256(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()

def write_tsv(path, header, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)

def inventory(root, out):
    candidates, exposures = [], []
    scanned = skipped_large = errors = 0
    for dirname, dirs, files in os.walk(root, followlinks=False):
        d = Path(dirname)
        dirs[:] = sorted(x for x in dirs if x not in SKIP_DIRS and not (d / x).is_symlink() and (d / x).relative_to(root) != TARGET)
        for name in sorted(files):
            p = d / name
            if p.is_symlink():
                continue
            rel = str(p.relative_to(root))
            try:
                size = p.stat().st_size
                if KEYWORDS.search(name) or (re.search(r"session37", rel, re.I) and re.search(r"s11", name, re.I)):
                    candidates.append((rel, size, sha256(p) if size <= 25_000_000 else "NOT_HASHED_SIZE_LIMIT"))
                if ACCESSION.lower() in rel.lower():
                    exposures.append(("PATH_MATCH", rel))
                if p.suffix.lower() in TEXT_EXT:
                    if size > 2_000_000:
                        skipped_large += 1
                    else:
                        scanned += 1
                        # Match accession only; never expose or summarize expression values.
                        if ACCESSION.lower().encode() in p.read_bytes().lower():
                            exposures.append(("TEXT_MATCH", rel))
            except OSError:
                errors += 1
    write_tsv(out / "frozen_input_candidates.tsv", ["relative_path", "bytes", "sha256"], sorted(set(candidates)))
    write_tsv(out / "prior_accession_mentions.tsv", ["match_type", "relative_path"], sorted(set(exposures)))
    return candidates, exposures, scanned, skipped_large, errors

def parse_header(path):
    series = {}
    sample_rows = []
    with gzip.open(path, "rt", encoding="utf-8-sig", errors="strict", newline="") as f:
        for line in f:
            if line.rstrip("\r\n") == "!series_matrix_table_begin":
                table = next(f, "")
                matrix_header = next(csv.reader([table], delimiter="\t"))
                break
            # Only accession-level and sample-level metadata are read.
            if line.startswith(("!Sample_", "!Series_")):
                parts = next(csv.reader([line], delimiter="\t"))
                if parts[0].startswith("!Sample_"):
                    sample_rows.append((parts[0][8:], parts[1:]))
                else:
                    series.setdefault(parts[0][8:], []).extend(parts[1:])
        else:
            raise ValueError("Missing series_matrix_table_begin")
    accessions = [v for k, v in sample_rows if k == "geo_accession"]
    if len(accessions) != 1:
        raise ValueError("Expected exactly one Sample_geo_accession row")
    ids = accessions[0]
    if not ids or len(set(ids)) != len(ids) or not all(re.fullmatch(r"GSM\d+", x) for x in ids):
        raise ValueError("GSM accession row is empty, duplicate, or malformed")
    if matrix_header != ["ID_REF", *ids]:
        raise ValueError("Matrix sample header differs from metadata accessions/order")
    if ACCESSION not in series.get("geo_accession", []):
        raise ValueError("Wrong series accession")
    records = [dict(gsm=x) for x in ids]
    repeated = collections.Counter()
    fields = ["gsm"]
    characteristics = []
    for key, vals in sample_rows:
        if len(vals) != len(ids):
            raise ValueError(f"Sample metadata width mismatch: {key}: {len(vals)} vs {len(ids)}")
        repeated[key] += 1
        col = key if repeated[key] == 1 else f"{key}__{repeated[key]}"
        fields.append(col)
        for rec, val in zip(records, vals):
            rec[col] = val
        if key.startswith("characteristics_ch"):
            characteristics.append(col)
    # Retain all original metadata and derive a lossless, key-based characteristics table.
    char_keys = set()
    for rec in records:
        mapping = collections.defaultdict(list)
        for col in characteristics:
            raw = rec[col].strip()
            if ":" in raw:
                k, v = raw.split(":", 1)
                k = "char_" + re.sub(r"[^a-z0-9]+", "_", k.strip().lower()).strip("_")
                mapping[k].append(v.strip())
        for k, v in mapping.items():
            rec[k] = " || ".join(v)
            char_keys.add(k)
    fields += sorted(char_keys)
    return series, records, fields

def report_metadata(records, fields, out, log):
    write_tsv(out / "sample_metadata_raw.tsv", fields, ([r.get(k, "") for k in fields] for r in records))
    field_summary = []
    dist = []
    for col in fields:
        vals = collections.Counter(r.get(col, "").strip() for r in records)
        missing = sum(n for v,n in vals.items() if v.lower() in {"", "na", "n/a", "not available", "unknown", "null", "nan"})
        field_summary.append((col, len(records), missing, len(vals)))
        # Summaries are metadata only. Do not print patient identifiers or arbitrary high-cardinality values.
        if col.startswith("char_") and len(vals) <= 30:
            for v, n in sorted(vals.items()):
                dist.append((col, v, n))
    write_tsv(out / "metadata_field_summary.tsv", ["field","n_samples","missing_like","distinct_values"], field_summary)
    write_tsv(out / "metadata_value_counts.tsv", ["field","metadata_value","n_samples"], dist)
    log(f"METADATA_SAMPLE_COUNT={len(records)} (GEO listing expected {EXPECTED_N})")
    log(f"SAMPLE_COUNT_MATCH={'PASS' if len(records)==EXPECTED_N else 'REVIEW_REQUIRED'}")
    for field, n, missing, distinct in field_summary:
        if field.startswith("char_") or field in {"title", "source_name_ch1", "platform_id"}:
            log(f"FIELD {field}: n={n}; missing_like={missing}; distinct={distinct}")
    for field, val, n in dist:
        if re.search(r"severity|influenza|subtype|virus|sampling|timepoint|time_point|bacterial|coinfect|sex|gender|platform", field, re.I):
            if not re.search(r"patient|subject|identifier|_id$", field, re.I):
                log(f"COUNT {field} | {val!r} | {n}")
    # This diagnostic is not an inclusion decision; titles are not authoritative labels.
    patterns = collections.Counter()
    subjects = collections.defaultdict(set)
    for rec in records:
        title = rec.get("title", "")
        match = re.fullmatch(r"(.+)_([^_]+)_(T\d+|HC)", title)
        if match:
            subject, subtype, visit = match.groups()
            patterns[(subtype, visit)] += 1
            subjects[subject].add(visit)
        else:
            patterns[("UNPARSED_TITLE", "")] += 1
    write_tsv(out / "title_pattern_diagnostic.tsv", ["title_subtype_token","title_visit_token","n_samples"], ((a,b,n) for (a,b),n in sorted(patterns.items())))
    log("TITLE_PATTERN_DIAGNOSTIC_ONLY:")
    for (subtype, visit), n in sorted(patterns.items()):
        log(f"  {subtype} | {visit}: {n}")
    log(f"TITLE_SUBJECT_TOKENS={len(subjects)} (not a verified patient denominator)")
    log("NO_COHORT_SELECTION_OR_STATISTICAL_TESTS_PERFORMED")

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root", type=Path, required=True)
    ap.add_argument("--matrix", type=Path, help="Existing GSE111368 series matrix .gz; copied into isolated preflight")
    ap.add_argument("--inventory-only", action="store_true", help="Skip acquisition and metadata audit")
    args = ap.parse_args()
    root = args.root.expanduser().resolve(strict=True)
    if not root.is_dir() or not (root / "results").is_dir():
        ap.error("Expected the existing Influenza_RSV_Project root containing results/")
    stamp = dt.datetime.now(dt.timezone.utc).strftime("%Y%m%dT%H%M%S_%fZ")
    out = root / TARGET / "preflight" / ("P1A_" + stamp)
    # Refuse to follow a pre-existing output-path symlink.
    for parent in (root / TARGET, root / TARGET / "preflight"):
        if parent.is_symlink():
            ap.error(f"Refusing symlinked output directory: {parent}")
    out.mkdir(parents=True, exist_ok=False)
    report = out / "P1A_preflight_report.txt"
    with report.open("w", encoding="utf-8") as fp:
        def log(msg):
            print(msg, flush=True)
            print(msg, file=fp, flush=True)
        log(f"=== PAPER 1 | P1-A PREFLIGHT v{VERSION} | {stamp} ===")
        log(f"ROOT={root}")
        log(f"OUT={out}")
        log(f"SOURCE={GEO}")
        log("SCOPE=metadata and provenance only; no expression-value or clinical outcome tests")
        candidates, exposures, scanned, skipped, errors = inventory(root, out)
        log(f"FROZEN_CANDIDATE_FILES={len(candidates)}")
        for path, size, _ in candidates[:40]:
            log(f"  CANDIDATE {path} ({size} bytes)")
        log(f"EXISTING_ACCESSION_MENTIONS={len(set(exposures))}")
        for kind, path in sorted(set(exposures))[:40]:
            log(f"  {kind} {path}")
        log(f"TEXT_FILES_SCANNED={scanned}; LARGE_TEXT_FILES_SKIPPED={skipped}; IO_ERRORS={errors}")
        log("G0=REVIEW_REQUIRED: identify exact frozen 170-gene directions and Strict10 Table S11; review prior exposure and overlap. Inventory is not proof of independence.")
        if args.inventory_only:
            log("G1=NOT_RUN")
            log("G2=NOT_RUN; G3=NOT_RUN; G4=NOT_RUN")
            return 0
        matrix = out / "GSE111368_series_matrix.txt.gz"
        try:
            if args.matrix is not None:
                src = args.matrix.expanduser().resolve(strict=True)
                shutil.copyfile(src, matrix)
                origin = f"local copy:{src}"
            else:
                if not shutil.which("curl"):
                    raise RuntimeError("curl not found; use --matrix with an already downloaded file")
                partial = matrix.with_suffix(matrix.suffix + ".part")
                log(f"DOWNLOAD_URL={URL}")
                subprocess.run(["curl", "--fail", "--location", "--retry", "3", "--connect-timeout", "30", "--max-time", "900", "--silent", "--show-error", "--output", str(partial), URL], check=True)
                partial.replace(matrix)
                origin = URL
            if matrix.stat().st_size == 0:
                raise ValueError("Empty matrix file")
            # Integrity test reads compressed bytes only, not biological values.
            with gzip.open(matrix, "rb") as f:
                for _ in iter(lambda: f.read(1024 * 1024), b""):
                    pass
            checksum = sha256(matrix)
            write_tsv(out / "file_provenance.tsv", ["accession","source_url","acquired_from","retrieved_utc","bytes","sha256","license_status"], [(ACCESSION,GEO,origin,stamp,matrix.stat().st_size,checksum,"Public GEO deposit; reuse terms require review")])
            log(f"MATRIX_BYTES={matrix.stat().st_size}")
            log(f"MATRIX_SHA256={checksum}")
            series, records, fields = parse_header(matrix)
            log("GZIP_AND_METADATA_MATRIX_HEADER_JOIN=PASS")
            platforms = sorted({r.get("platform_id", "") for r in records})
            log("PLATFORM_IDS=" + ",".join(platforms))
            log(f"PLATFORM_MATCH={'PASS' if platforms == ['GPL10558'] else 'REVIEW_REQUIRED'}")
            report_metadata(records, fields, out, log)
            log("G1=PARTIAL: file/header checks passed; sample-label interpretation, exact patient mapping, platform annotation, gene coverage, and license review pending")
        except (OSError, ValueError, RuntimeError, subprocess.SubprocessError, EOFError, UnicodeError) as exc:
            log(f"G1=BLOCKED: {type(exc).__name__}: {exc}")
            log("G2=NOT_RUN; G3=NOT_RUN; G4=NOT_RUN")
            log(f"REPORT={report}")
            return 2
        log("G2=NOT_RUN; G3=NOT_RUN; G4=NOT_RUN")
        log("NEXT=review original article and sample metadata, confirm first eligible IAV visit; freeze exact memberships and model only after eligibility review")
        log(f"REPORT={report}")
        return 0

if __name__ == "__main__":
    sys.exit(main())
