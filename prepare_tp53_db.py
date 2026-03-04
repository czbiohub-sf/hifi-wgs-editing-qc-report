#!/usr/bin/env python3
"""Download and precompute TP53 flaggable mutations for WGS QC report generation.

Downloads MutationView_r21 and validated polymorphisms from tp53.cancer.gov,
bgzip-compresses the raw files, applies the LoF criteria filter, excludes
validated polymorphisms, and writes a compact precomputed lookup table.

Output files written to reference_data/:
  tp53_mutations.csv.gz      – full MutationView_r21 (bgzip -l9)
  tp53_polymorphisms.csv.gz  – validated polymorphism whitelist (bgzip -l9)
  tp53_flaggable.csv.gz      – pre-filtered LoF variants ready for report lookup

Usage:
  python prepare_tp53_db.py            # download + process
  python prepare_tp53_db.py --no-download  # reprocess existing raw files only
"""

import argparse
import csv
import gzip
import re
import shutil
import subprocess
import sys
import tempfile
import urllib.request
from pathlib import Path

REFERENCE_DIR = Path("reference_data")

MUTATION_URL = "https://tp53.cancer.gov/static/data/MutationView_r21.csv"
POLYMORPHISM_URL = "https://tp53.cancer.gov/download_dataset"
POLYMORPHISM_POST = (
    b"criteria_map=%7B%22include%22%3A%5B%7B%22column_name%22%3A%22polymorphism%22"
    b"%2C%22vals%22%3A%5B%22validated%22%5D%2C%22wrap_with%22%3A%22%5C%22%22%7D%5D"
    b"%2C%22exclude%22%3A%5B%5D%7D&filename=tp53db_validated_polymorphisms"
    b"&query_datatable=MutationView"
)

MUTATION_CSV_GZ = REFERENCE_DIR / "tp53_mutations.csv.gz"
POLYMORPHISM_CSV_GZ = REFERENCE_DIR / "tp53_polymorphisms.csv.gz"
FLAGGABLE_CSV_GZ = REFERENCE_DIR / "tp53_flaggable.csv.gz"

LOF_MIN_CRITERIA = 3


# ---------------------------------------------------------------------------
# Criteria logic (mirrors wgs_qc_report/core.py _count_tp53_lof_criteria)
# ---------------------------------------------------------------------------

def count_lof_criteria(row: dict) -> int:
    """Count how many LoF criteria are met by a MutationView row."""
    count = 0

    effect = row.get("Effect", "").lower().strip()
    if effect in ("fs", "splice", "nonsense"):
        count += 1

    if row.get("Hotspot", "").lower().strip() == "yes":
        count += 1

    agvgd = row.get("AGVGDClass", "").strip()
    if agvgd and agvgd not in ("C0", "NA", ""):
        count += 1

    try:
        if float(row.get("BayesDel", "")) >= 0.16:
            count += 1
    except (ValueError, TypeError):
        pass

    try:
        if float(row.get("REVEL", "")) > 0.5:
            count += 1
    except (ValueError, TypeError):
        pass

    if row.get("SIFTClass", "").lower().strip() == "damaging":
        count += 1

    if row.get("Polyphen2", "").strip() in ("D", "P"):
        count += 1

    if row.get("TransactivationClass", "").strip() == "non-functional":
        count += 1

    if row.get("DNE_LOFclass", "").strip() == "DNE_LOF":
        count += 1

    if row.get("DNEclass", "").lower().strip() == "yes":
        count += 1

    if row.get("StructureFunctionClass", "").strip() == "non-functional":
        count += 1

    if row.get("EffectGroup3", "").strip() == "4":
        count += 1

    return count


def parse_g_description(g_desc: str):
    """Parse g_description_GRCh38 for any HGVS variant type.

    Returns dict with 'start', 'end', 'type', and optionally 'ref'/'alt', or None if unparseable.
    Handles: SNV (A>T), del, dup, ins, delins (single and range forms).
    """
    if not g_desc or g_desc in ("NA", ""):
        return None

    # SNV: g.1234A>T
    m = re.match(r"^g\.(\d+)([A-Z])>([A-Z])$", g_desc)
    if m:
        pos = int(m.group(1))
        return {"start": pos, "end": pos, "type": "snv", "ref": m.group(2), "alt": m.group(3)}

    # Single-base deletion: g.1234del
    m = re.match(r"^g\.(\d+)del$", g_desc)
    if m:
        pos = int(m.group(1))
        return {"start": pos, "end": pos, "type": "del"}

    # Multi-base deletion: g.1234_5678del
    m = re.match(r"^g\.(\d+)_(\d+)del$", g_desc)
    if m:
        return {"start": int(m.group(1)), "end": int(m.group(2)), "type": "del"}

    # Single-base duplication: g.1234dup
    m = re.match(r"^g\.(\d+)dup$", g_desc)
    if m:
        pos = int(m.group(1))
        return {"start": pos, "end": pos, "type": "dup"}

    # Multi-base duplication: g.1234_5678dup
    m = re.match(r"^g\.(\d+)_(\d+)dup$", g_desc)
    if m:
        return {"start": int(m.group(1)), "end": int(m.group(2)), "type": "dup"}

    # Insertion: g.1234_1235insATCG or g.1234_1235ins22 (numeric length)
    m = re.match(r"^g\.(\d+)_(\d+)ins(\S+)$", g_desc)
    if m:
        return {"start": int(m.group(1)), "end": int(m.group(2)), "type": "ins"}

    # Deletion-insertion (range): g.1234_5678delinsATCG or g.1234_5678delins45
    m = re.match(r"^g\.(\d+)_(\d+)delins(\S+)$", g_desc)
    if m:
        return {"start": int(m.group(1)), "end": int(m.group(2)), "type": "delins"}

    # Deletion-insertion (single pos): g.1234delinsATCG or g.1234delins45
    m = re.match(r"^g\.(\d+)delins(\S+)$", g_desc)
    if m:
        pos = int(m.group(1))
        return {"start": pos, "end": pos, "type": "delins"}

    return None


# ---------------------------------------------------------------------------
# Download helpers
# ---------------------------------------------------------------------------

def _bgzip_file(path: Path, level: int = 9) -> Path:
    """Compress path with bgzip -l{level} -f, return .gz path."""
    out = path.with_suffix(path.suffix + ".gz")
    subprocess.run(
        ["bgzip", f"-l{level}", "-f", str(path)],
        check=True,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    )
    return out


def download_mutations(dest_gz: Path) -> None:
    """Download MutationView CSV, bgzip it to dest_gz."""
    print(f"Downloading MutationView from {MUTATION_URL} …")
    with tempfile.NamedTemporaryFile(suffix=".csv", delete=False) as tmp:
        tmp_path = Path(tmp.name)
    urllib.request.urlretrieve(MUTATION_URL, tmp_path)
    rows = sum(1 for _ in open(tmp_path)) - 1
    print(f"  Downloaded {rows:,} mutation rows")
    bgzipped = _bgzip_file(tmp_path)
    shutil.move(str(bgzipped), str(dest_gz))


def download_polymorphisms(dest_gz: Path) -> None:
    """Download validated polymorphisms via POST, bgzip to dest_gz."""
    print(f"Downloading validated polymorphisms from {POLYMORPHISM_URL} …")
    import urllib.request
    req = urllib.request.Request(
        POLYMORPHISM_URL,
        data=POLYMORPHISM_POST,
        headers={
            "accept": "text/csv",
            "content-type": "application/x-www-form-urlencoded",
            "origin": "https://tp53.cancer.gov",
            "referer": "https://tp53.cancer.gov/view_val_poly",
        },
    )
    with tempfile.NamedTemporaryFile(suffix=".csv", delete=False) as tmp:
        tmp_path = Path(tmp.name)
    with urllib.request.urlopen(req) as resp, open(tmp_path, "wb") as out:
        shutil.copyfileobj(resp, out)
    rows = sum(1 for _ in open(tmp_path)) - 1
    print(f"  Downloaded {rows:,} polymorphism rows")
    bgzipped = _bgzip_file(tmp_path)
    shutil.move(str(bgzipped), str(dest_gz))


# ---------------------------------------------------------------------------
# Recompress already-present raw files
# ---------------------------------------------------------------------------

def recompress_existing(csv_path: Path, dest_gz: Path, level: int = 9) -> None:
    """bgzip -l9 an existing uncompressed CSV and place it at dest_gz."""
    tmp = csv_path.parent / (csv_path.name + ".tmp_copy")
    shutil.copy2(str(csv_path), str(tmp))
    bgzipped = _bgzip_file(tmp, level)
    shutil.move(str(bgzipped), str(dest_gz))


# ---------------------------------------------------------------------------
# Precompute flaggable set
# ---------------------------------------------------------------------------

def build_flaggable(
    mutations_gz: Path,
    polymorphisms_gz: Path,
    flaggable_gz: Path,
    min_criteria: int = LOF_MIN_CRITERIA,
) -> None:
    """Filter MutationView to SNV entries that meet LoF criteria and are not
    validated polymorphisms. Writes bgzip-compressed CSV to flaggable_gz."""

    # Build polymorphism lookup set: raw g_description_GRCh38 strings (all parseable types)
    poly_set: set = set()
    print("Loading polymorphism whitelist …")
    with gzip.open(polymorphisms_gz, "rt", newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            g_desc = row.get("g_description_GRCh38", "")
            if parse_g_description(g_desc) is not None:
                poly_set.add(g_desc)
    print(f"  {len(poly_set):,} whitelist entries")

    # Scan MutationView, filter, and write to temp CSV
    total = parseable_total = criteria_pass = poly_excluded = 0
    print("Scanning MutationView …")

    with tempfile.NamedTemporaryFile(
        mode="w", suffix=".csv", delete=False, newline=""
    ) as tmp:
        tmp_path = Path(tmp.name)
        writer = None

        with gzip.open(mutations_gz, "rt", newline="") as f:
            reader = csv.DictReader(f)
            fieldnames = (reader.fieldnames or []) + ["criteria_met"]

            writer = csv.DictWriter(tmp, fieldnames=fieldnames)
            writer.writeheader()

            for row in reader:
                total += 1
                g_desc = row.get("g_description_GRCh38", "")
                if parse_g_description(g_desc) is None:
                    continue
                parseable_total += 1

                if g_desc in poly_set:
                    poly_excluded += 1
                    continue

                criteria = count_lof_criteria(row)
                if criteria < min_criteria:
                    continue

                criteria_pass += 1
                row["criteria_met"] = criteria
                writer.writerow(row)

    bgzipped = _bgzip_file(tmp_path)
    shutil.move(str(bgzipped), str(flaggable_gz))

    print(
        f"  {total:,} total rows → {parseable_total:,} parseable variants → "
        f"{poly_excluded:,} polymorphisms excluded → "
        f"{criteria_pass:,} flaggable variants written to {flaggable_gz}"
    )


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--no-download",
        action="store_true",
        help="Skip downloading; recompress and reprocess existing raw .csv files",
    )
    args = parser.parse_args()

    if not shutil.which("bgzip"):
        print("ERROR: bgzip not found on PATH. Install htslib and retry.", file=sys.stderr)
        sys.exit(1)

    REFERENCE_DIR.mkdir(exist_ok=True)

    raw_mutations = REFERENCE_DIR / "tp53_mutations.csv"
    raw_polymorphisms = REFERENCE_DIR / "tp53_polymorphisms.csv"

    if args.no_download:
        if not raw_mutations.exists():
            print(
                f"ERROR: {raw_mutations} not found. Remove --no-download to fetch.",
                file=sys.stderr,
            )
            sys.exit(1)
        if not raw_polymorphisms.exists():
            print(
                f"ERROR: {raw_polymorphisms} not found. Remove --no-download to fetch.",
                file=sys.stderr,
            )
            sys.exit(1)
        print("Recompressing existing raw CSV files …")
        recompress_existing(raw_mutations, MUTATION_CSV_GZ)
        recompress_existing(raw_polymorphisms, POLYMORPHISM_CSV_GZ)
        print(f"  {MUTATION_CSV_GZ}")
        print(f"  {POLYMORPHISM_CSV_GZ}")
    else:
        download_mutations(MUTATION_CSV_GZ)
        download_polymorphisms(POLYMORPHISM_CSV_GZ)

    build_flaggable(MUTATION_CSV_GZ, POLYMORPHISM_CSV_GZ, FLAGGABLE_CSV_GZ)

    print("\nDone.")
    print(f"  Mutations DB : {MUTATION_CSV_GZ}  ({MUTATION_CSV_GZ.stat().st_size // 1024} KB)")
    print(f"  Polymorphisms: {POLYMORPHISM_CSV_GZ}  ({POLYMORPHISM_CSV_GZ.stat().st_size // 1024} KB)")
    print(f"  Flaggable DB : {FLAGGABLE_CSV_GZ}  ({FLAGGABLE_CSV_GZ.stat().st_size // 1024} KB)")
    print()
    print("Reference the flaggable DB in config.py as TP53_FLAGGABLE_DB.")


if __name__ == "__main__":
    main()
