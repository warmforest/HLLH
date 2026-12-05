"""Build the MIT daily networks used in the paper from the unmodified official CSV.

Python 3.10+ and NumPy. Run from any working directory:
    python process_mit.py
    python process_mit.py --out rebuilt
"""

import argparse
import csv
import datetime as dt
import gzip
import hashlib
import io
import json
import math
from pathlib import Path
import zipfile

import numpy as np

START = dt.date(2004, 8, 23)
END = dt.date(2005, 7, 14)
EXPECTED_MD5 = "46d6bd7bf4e5108837f4bf3f3561bf96"
EXPECTED_NODES = 93
EXPECTED_DAYS = 314
BASE = Path(__file__).resolve().parent


def digest(path, algorithm="sha256"):
    h = hashlib.new(algorithm)
    with Path(path).open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def rows(path):
    with path.open("r", encoding="utf-8", newline="") as f:
        reader = csv.reader(f)
        if next(reader) != ["name", "name2", "time"]:
            raise ValueError("Expected the official name,name2,time CSV schema")
        for line, row in enumerate(reader, 2):
            if len(row) != 3:
                raise ValueError(f"Unexpected column count on line {line}")
            yield int(row[0]), int(row[1]), float(row[2])


def write_csv(path, header, records):
    with path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(header)
        writer.writerows(records)


def write_npz(path, **arrays):
    # Fixed ZIP timestamps make a rerun deterministic in the same environment.
    with zipfile.ZipFile(path, "w", compression=zipfile.ZIP_DEFLATED,
                         compresslevel=6) as archive:
        for name, array in arrays.items():
            buffer = io.BytesIO()
            np.save(buffer, array, allow_pickle=False)
            info = zipfile.ZipInfo(name + ".npy", (1980, 1, 1, 0, 0, 0))
            info.compress_type = zipfile.ZIP_DEFLATED
            archive.writestr(info, buffer.getvalue(), compresslevel=6)


def build(raw, out):
    raw = raw.resolve()
    out = out.resolve()
    source_md5 = digest(raw, "md5")
    source_sha256 = digest(raw)
    if source_md5 != EXPECTED_MD5:
        raise ValueError("Raw CSV does not match the official Figshare file")

    # Cohort is defined BEFORE date restriction, giving the 93 subjects of Zhang et al. (2024).
    node_set = set()
    total = 0
    for source, target, timestamp in rows(raw):
        total += 1
        if source != 0:
            node_set.add(source)
    node_ids = np.array(sorted(node_set), dtype=np.int64)
    if len(node_ids) != EXPECTED_NODES:
        raise ValueError(f"Expected 93 nodes, found {len(node_ids)}")
    lookup = {int(value): i for i, value in enumerate(node_ids)}
    n = len(node_ids)

    first_serial = START.toordinal() + 366
    last_serial = END.toordinal() + 366
    calendar_days = last_serial - first_serial + 1
    full = np.zeros((calendar_days, n, n), dtype=np.uint8)
    contacts = np.zeros(calendar_days, dtype=np.int64)
    self_contacts = np.zeros(calendar_days, dtype=np.int64)
    counts = dict(raw_rows=total, invalid_source_zero=0,
                  target_outside_cohort=0, cohort_before_start=0,
                  cohort_after_end=0, cohort_in_range=0,
                  in_range_self_contacts_excluded=0)
    for source, target, timestamp in rows(raw):
        if source == 0:
            counts["invalid_source_zero"] += 1
            continue
        if target not in lookup:
            counts["target_outside_cohort"] += 1
            continue
        if not math.isfinite(timestamp):
            raise ValueError("Nonfinite timestamp")
        # MATLAB datenum: retain the calendar date encoded in the source;
        # no rounding to nearest day and no timezone conversion.
        serial_day = math.floor(timestamp)
        if serial_day < first_serial:
            counts["cohort_before_start"] += 1
            continue
        if serial_day > last_serial:
            counts["cohort_after_end"] += 1
            continue
        k = serial_day - first_serial
        contacts[k] += 1
        counts["cohort_in_range"] += 1
        if source == target:
            self_contacts[k] += 1
            counts["in_range_self_contacts_excluded"] += 1
            continue
        i, j = lookup[source], lookup[target]
        full[k, i, j] = 1
        full[k, j, i] = 1

    # Retain dates with at least one within-cohort record. In this input, every
    # retained date also has at least one nonself edge after diagonal removal.
    offsets = np.flatnonzero(contacts > 0).astype(np.int32)
    dates = np.array([(START + dt.timedelta(days=int(k))).isoformat()
                      for k in offsets], dtype="U10")
    adjacency = full[offsets]
    if len(offsets) != EXPECTED_DAYS:
        raise ValueError(f"Expected 314 active days, found {len(offsets)}")
    if not np.array_equal(adjacency, adjacency.transpose(0, 2, 1)):
        raise ValueError("Adjacency is not symmetric")
    if adjacency.diagonal(axis1=1, axis2=2).any():
        raise ValueError("Nonzero diagonal")
    if not np.all(adjacency.sum(axis=(1, 2)) > 0):
        raise ValueError("A retained date has only self contacts")
    if dates[0] != START.isoformat() or dates[-1] != END.isoformat():
        raise ValueError("Unexpected date endpoints")

    # R/MATLAB column-major vec: X[i + 93*j, t] = adjacency[t, i, j].
    X = adjacency.transpose(0, 2, 1).reshape(len(dates), n*n).T.copy()
    edge_counts = adjacency.sum(axis=(1, 2), dtype=np.int64) // 2
    active_nodes = (adjacency.sum(axis=2) > 0).sum(axis=1)
    gaps = np.concatenate(([0], np.diff(offsets))).astype(np.int32)
    missing_dates = [(START + dt.timedelta(days=k)).isoformat()
                     for k in np.flatnonzero(contacts == 0).tolist()]
    out.mkdir(parents=True, exist_ok=True)

    write_npz(out / "mit_daily.npz", adjacency=adjacency, X=X, dates=dates,
              node_ids=node_ids, day_offsets=offsets)
    write_csv(out / "date_index.csv", [
        "time_index_0based", "time_index_1based", "date", "days_since_start",
        "days_since_previous", "contact_records", "self_contacts_excluded",
        "nonself_contact_records", "undirected_edges", "active_nodes"],
        ((t, t+1, dates[t], int(k), int(gaps[t]), int(contacts[k]),
          int(self_contacts[k]), int(contacts[k] - self_contacts[k]),
          int(edge_counts[t]), int(active_nodes[t])) for t, k in enumerate(offsets)))
    write_csv(out / "node_index.csv", [
        "node_index_0based", "node_index_1based", "original_node_id"],
        ((i, i+1, int(value)) for i, value in enumerate(node_ids)))

    # Portable R/Python input: each undirected edge appears once, with i < j.
    with (out / "daily_edges.csv.gz").open("wb") as binary:
        with gzip.GzipFile(filename="", fileobj=binary, mode="wb", mtime=0) as gz:
            with io.TextIOWrapper(gz, encoding="utf-8", newline="") as text:
                writer = csv.writer(text, lineterminator="\n")
                writer.writerow(["time_index_0based", "node_i_0based", "node_j_0based"])
                for t in range(len(dates)):
                    for i, j in zip(*np.where(np.triu(adjacency[t], 1))):
                        writer.writerow([t, int(i), int(j)])

    counts["in_range_nonself_contacts"] = (
        counts["cohort_in_range"] - counts["in_range_self_contacts_excluded"])
    if sum(counts[k] for k in ["invalid_source_zero", "target_outside_cohort",
                              "cohort_before_start", "cohort_after_end",
                              "cohort_in_range"]) != total:
        raise ValueError("Record disposition counts do not reconcile")
    if digest(raw) != source_sha256:
        raise ValueError("Raw source changed during processing")
    generated = ["mit_daily.npz", "date_index.csv", "node_index.csv", "daily_edges.csv.gz"]
    manifest = {
        "schema_version": 1,
        "source": {"file": "raw/mit.csv", "bytes": raw.stat().st_size,
                   "md5": source_md5, "sha256": source_sha256,
                   "download_url": "https://ndownloader.figshare.com/files/41862884",
                   "supplement_doi": "10.6084/m9.figshare.23866868.v2"},
        "processing": {"start_date_inclusive": START.isoformat(),
                       "end_date_inclusive": END.isoformat(),
                       "date_rule": "floor(MATLAB datenum); no timezone conversion",
                       "cohort_rule": "sorted unique nonzero source IDs in full raw file",
                       "edge_rule": "at least one within-cohort nonself contact on that date; binary undirected",
                       "self_loops": "excluded", "empty_dates": "omitted, not imputed",
                       "node_order": "ascending original numeric ID",
                       "vectorization": "X[i+93*j,t] = adjacency[t,i,j]; column-major vec"},
        "dimensions": {"calendar_days_in_range": calendar_days,
                       "active_days": len(dates), "nodes": n,
                       "adjacency_time_first": list(adjacency.shape),
                       "X_features_by_time": list(X.shape), "dtype": "uint8"},
        "record_counts": counts,
        "omitted_calendar_dates": missing_dates,
        "total_daily_undirected_edges": int(edge_counts.sum()),
        "checks": {"binary": True, "symmetric": True, "zero_diagonal": True,
                   "all_retained_days_have_nonself_edges": True,
                   "raw_file_unchanged": True},
        "files": {name: {"bytes": (out / name).stat().st_size,
                         "sha256": digest(out / name)} for name in generated},
        "note": "Missing calendar dates are not adjacent days. A zero denotes no recorded contact, not verified absence of proximity."
    }
    (out / "manifest.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"output": str(out), "dimensions": manifest["dimensions"],
                      "record_counts": counts, "missing_dates": missing_dates}, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", type=Path, default=BASE / "raw/mit.csv")
    parser.add_argument("--out", type=Path, default=BASE / "processed")
    args = parser.parse_args()
    build(args.raw, args.out)
