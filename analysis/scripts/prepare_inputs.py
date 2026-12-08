#!/usr/bin/env python3
"""Download and prepare public inputs for the GSE234171 MCF7 AI analysis.

Uses only Python's standard library (Python 3.9 or later). From the project root:
    python3 analysis/scripts/prepare_inputs.py
Files are written to the data folder: $MCF7_DATA_DIR if set, else
~/P00_Final_Project_Data if it exists (the course CoCalc data folder), else
analysis/data/ in this repository (large files there are git-ignored). The R code
reads from the same place (analysis/scripts/data_location.R). Existing downloads
are reused, so an interrupted run can simply be restarted.

The study's Kallisto reference is GRCh38.96 (GEO sample metadata). Therefore
the transcript-to-gene map is built from Ensembl release 96's full cDNA FASTA,
including alternate loci and retaining exact transcript version suffixes.
No current-release ID substitution is performed.
"""
from __future__ import annotations

import argparse
import concurrent.futures
import csv
import datetime
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil
import urllib.request


SOFT_URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE234nnn/GSE234171/soft/GSE234171_family.soft.gz"
FASTA_URL = "https://ftp.ensembl.org/pub/release-96/fasta/homo_sapiens/cdna/Homo_sapiens.GRCh38.cdna.all.fa.gz"
HISTONE_URL = "https://ndownloader.figshare.com/files/46022868"
# Sample-selection rule (checked against the GEO metadata in main()):
#   keep  - shared pretreatment (POT) and estrogen-deprived (AI) MCF7 samples at
#           dormancy month 1 (D30), dormancy month 2 (D60), and awakening;
#   drop  - tamoxifen and untreated arms (different treatment question),
#           terminal end-point (TEP) samples (not part of the awakening stage),
#           AI latency days 7 and 14 (transition into dormancy, not established
#           dormancy), and AI dormancy month 3 (day 90; Supplementary Table 8 has
#           no day-90 histone measurement, so RNA could not be compared with it).
KEEP_STAGES = {"Dormancy-1month", "Dormancy-2months", "Awakening"}
SELECTED = [
    "GSM7451128", "GSM7451129", "GSM7451130",  # shared pretreatment POT
    "GSM7451145", "GSM7451147",                # AI dormancy, month 1
    "GSM7451151", "GSM7451152",                # AI dormancy, month 2
    "GSM7451163", "GSM7451168", "GSM7451170", "GSM7451171", "GSM7451172",  # AI awakening
]


def characteristics(sample: dict) -> dict:
    """Parse GEO 'key: value' characteristics into a dictionary."""
    chars = {}
    for value in sample.get("characteristics_ch1", []):
        if ": " in value:
            key, val = value.split(": ", 1)
            if key in chars and chars[key] != val:
                raise ValueError(f"Conflicting metadata: {key}")
            chars[key] = val
    return chars


def rule_based_selection(samples: dict) -> list[str]:
    """Return every GEO sample that meets the selection rule above."""
    keep = []
    for accession, sample in samples.items():
        chars = characteristics(sample)
        stage, treatment = chars.get("Stage"), chars.get("treatment")
        if (stage == "POT" and treatment == "POT") or (
                treatment == "Oestrogen deprived" and stage in KEEP_STAGES):
            keep.append(accession)
    return sorted(keep)


def default_data_dir() -> Path:
    """Same search order as analysis/scripts/data_location.R."""
    from_env = os.environ.get("MCF7_DATA_DIR")
    if from_env:
        return Path(from_env).expanduser()
    course_folder = Path.home() / "P00_Final_Project_Data"
    if course_folder.is_dir():
        return course_folder
    return Path(__file__).resolve().parents[1] / "data"


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def download(url: str, path: Path, accession: str = "") -> dict:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not path.exists() or path.stat().st_size == 0:
        temporary = path.with_name(path.name + ".part")
        last_error = None
        for attempt in range(3):
            try:
                req = urllib.request.Request(url, headers={"User-Agent": "BIOM5350-reproducible-analysis/1.0"})
                with urllib.request.urlopen(req, timeout=180) as response, temporary.open("wb") as out:
                    if response.status != 200:
                        raise RuntimeError(f"Expected HTTP 200, got {response.status}: {url}")
                    shutil.copyfileobj(response, out, length=1024 * 1024)
                magic = temporary.open("rb").read(4)
                if path.name.endswith(".gz") and not magic.startswith(b"\x1f\x8b"):
                    raise ValueError(f"Downloaded content is not gzip: {url}")
                if path.name.endswith(".xlsx") and not magic.startswith(b"PK"):
                    raise ValueError(f"Downloaded content is not an XLSX archive: {url}")
                temporary.replace(path)
                break
            except Exception as error:
                last_error = error
                temporary.unlink(missing_ok=True)
        else:
            raise RuntimeError(f"Download failed after 3 attempts: {url}") from last_error
    print(f"Available: {path.name} ({path.stat().st_size:,} bytes)", flush=True)
    return {"accession": accession, "source_url": url, "path": str(path),
            "bytes": path.stat().st_size, "sha256": sha256(path)}


def read_soft(path: Path) -> dict:
    samples = {}
    current = None
    with gzip.open(path, "rt", encoding="utf-8") as source:
        for line in source:
            line = line.rstrip("\n")
            if line.startswith("^SAMPLE = "):
                current = line.split(" = ", 1)[1]
                samples[current] = {}
            elif line.startswith("^"):
                current = None
            elif current and line.startswith("!Sample_") and " = " in line:
                key, value = line.split(" = ", 1)
                samples[current].setdefault(key.removeprefix("!Sample_"), []).append(value)
    return samples


def write_csv(path: Path, rows: list[dict], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as out:
        writer = csv.DictWriter(out, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def sample_metadata(samples: dict, data: Path) -> tuple[list[dict], list[tuple]]:
    rows, files = [], []
    for order, accession in enumerate(SELECTED, 1):
        sample = samples[accession]
        chars = characteristics(sample)
        raw_stage, raw_treatment = chars["Stage"], chars["treatment"]
        if raw_stage == "POT" and raw_treatment == "POT":
            stage, treatment, day = "POT", "POT", 0
        elif raw_treatment == "Oestrogen deprived" and raw_stage in KEEP_STAGES:
            stage = "Awakening" if raw_stage == "Awakening" else "Dormancy"
            treatment = "AI (estrogen deprivation)"
            day = {"Dormancy-1month": 30, "Dormancy-2months": 60, "Awakening": "NA"}[raw_stage]
        else:
            raise ValueError(f"Unexpected selection metadata: {accession}: {chars}")
        urls = [v for k, values in sample.items() if k.startswith("supplementary_file") for v in values
                if v.endswith(".abundance.tsv.gz")]
        if len(urls) != 1:
            raise ValueError(f"Expected one Kallisto abundance file for {accession}: {urls}")
        url = urls[0].replace("ftp://", "https://", 1)
        name = url.rsplit("/", 1)[1]
        rows.append({"geo_accession": accession, "geo_title": sample["title"][0],
                     "stage": stage, "treatment": treatment, "nominal_day": day,
                     "reference_column_order": order, "filename": name,
                     "source_raw_stage": raw_stage, "source_raw_treatment": raw_treatment,
                     "source_url": url})
        files.append((url, data / "kallisto" / name, accession))
    return rows, files


def build_mapping(fasta: Path, output: Path) -> int:
    rows = []
    seen = set()
    with gzip.open(fasta, "rt", encoding="utf-8") as source:
        for line in source:
            if not line.startswith(">"):
                continue
            fields = line[1:].partition(" description:")[0].strip().split()
            transcript_id = fields[0]
            attrs = dict(token.split(":", 1) for token in fields[1:] if ":" in token)
            if transcript_id in seen:
                raise ValueError(f"Non-unique versioned transcript ID in FASTA: {transcript_id}")
            if "." not in transcript_id:
                raise ValueError(f"Missing transcript version in FASTA: {transcript_id}")
            seen.add(transcript_id)
            gene_full = attrs["gene"]
            gene_id, _, gene_version = gene_full.partition(".")
            positions = [token for token in fields if ":GRCh38:" in token]
            if len(positions) != 1:
                raise ValueError(f"Unexpected FASTA sequence-region annotation: {line.strip()}")
            chromosome = positions[0].split(":")[2]
            rows.append({"transcript_id": transcript_id, "gene_id": gene_id,
                         "gene_name": attrs.get("gene_symbol", gene_id),
                         "chromosome": chromosome, "gene_version": gene_version,
                         "gene_biotype": attrs.get("gene_biotype", ""),
                         "transcript_biotype": attrs.get("transcript_biotype", "")})
    output.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(output, "wt", newline="", encoding="utf-8") as out:
        writer = csv.DictWriter(out, delimiter="\t", fieldnames=[
            "transcript_id", "gene_id", "gene_name", "chromosome", "gene_version",
            "gene_biotype", "transcript_biotype"])
        writer.writeheader()
        writer.writerows(rows)
    print(f"Created exact-version map with {len(rows):,} transcripts", flush=True)
    return len(rows)


def validate_inputs(data: Path, rows: list[dict]) -> dict:
    with gzip.open(data / "inputs" / "transcript_to_gene_GRCh38_96.tsv.gz", "rt", newline="") as f:
        mapping = {r["transcript_id"]: r for r in csv.DictReader(f, delimiter="\t")}
    reference = None
    report = {}
    for row in rows:
        path = data / "kallisto" / row["filename"]
        with gzip.open(path, "rt") as f:
            reader = csv.DictReader(f, delimiter="\t")
            expected = {"target_id", "length", "eff_length", "est_counts", "tpm"}
            if not expected.issubset(reader.fieldnames or []):
                raise ValueError(f"Invalid Kallisto columns in {path}")
            ids = [r["target_id"] for r in reader]
        if len(ids) != len(set(ids)):
            raise ValueError(f"Duplicate transcript IDs in {path}")
        if reference is None:
            reference = ids
        elif ids != reference:
            raise ValueError(f"Transcript order differs in {path}")
        missing = sorted(set(ids) - set(mapping))
        report[row["geo_accession"]] = {"transcripts": len(ids), "mapped": len(ids)-len(missing),
                                        "unmapped": len(missing), "unmapped_examples": missing[:20]}
    report["annotation"] = {"release": "Ensembl 96", "assembly": "GRCh38",
                             "mapping_rows": len(mapping), "exact_transcript_versions": True}
    return report


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=default_data_dir())
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    data = args.data_dir.resolve()
    print(f"Data folder: {data}", flush=True)
    inputs = data / "inputs"
    inputs.mkdir(parents=True, exist_ok=True)
    soft = data / "sources" / "GSE234171_family.soft.gz"
    manifest = [download(SOFT_URL, soft, "GSE234171")]
    samples = read_soft(soft)
    if len(samples) != 51:
        raise ValueError(f"Expected 51 GEO samples; found {len(samples)}. Review source changes.")
    # The hard-coded list must equal the set implied by the documented rule.
    by_rule = rule_based_selection(samples)
    if by_rule != sorted(SELECTED):
        raise ValueError(f"Sample list does not match the selection rule: {by_rule}")
    print(f"Selection rule matches {len(SELECTED)} of {len(samples)} GEO samples.", flush=True)
    rows, jobs = sample_metadata(samples, data)
    write_csv(inputs / "sample_metadata.csv", rows, list(rows[0]))
    fasta = data / "sources" / "Homo_sapiens.GRCh38.cdna.all.fa.gz"
    jobs += [(FASTA_URL, fasta, "Ensembl96"), (HISTONE_URL, data / "histone" / "table8.xlsx", "Figshare46022868")]
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as executor:
        for result in executor.map(lambda job: download(*job), jobs):
            manifest.append(result)
    build_mapping(fasta, inputs / "transcript_to_gene_GRCh38_96.tsv.gz")
    validation = validate_inputs(data, rows)
    (inputs / "input_validation.json").write_text(json.dumps(validation, indent=2) + "\n")
    for item in manifest:
        item["path"] = str(Path(item["path"]).relative_to(data))
    write_csv(inputs / "download_manifest.csv", manifest, ["accession", "source_url", "path", "bytes", "sha256"])
    (inputs / "preparation_provenance.json").write_text(json.dumps({
        "generated_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "selection": "Shared POT plus estrogen-deprived MCF7 dormancy at months 1 and 2 and awakening; excludes TAM, UT, and terminal end points.",
        "day_note": "Days 30 and 60 are nominal labels for GEO's month 1 and month 2; awakening has no common collection day and is NA.",
        "annotation_source": FASTA_URL,
        "annotation_policy": "Exact versioned transcript IDs, unversioned Ensembl gene IDs; retain alternate loci as separate gene IDs.",
        "histone_source": HISTONE_URL,
        "histone_note": "Unmodified Supplementary Table 8 workbook; independent experiment, not matched RNA samples.",
    }, indent=2) + "\n")
    unmapped = {k: v["unmapped"] for k, v in validation.items() if k != "annotation" and v["unmapped"]}
    if unmapped:
        raise RuntimeError(f"Unmapped transcript IDs detected; inspect input_validation.json: {unmapped}")
    print("Public input preparation complete; checksums and validation are in data/inputs.", flush=True)


if __name__ == "__main__":
    main()
