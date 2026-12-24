"""Portable reports. A manifest authenticates neither authorship nor input provenance."""

import json
import math
import platform
from datetime import datetime, timezone
from importlib.resources import files
from itertools import islice
from pathlib import Path

from . import __version__, reads, tables
from .tools import workdir


def studio(destination, data=None, plot=None):
    page = "quality.html" if data and data.get("kind") in ("quality", "compare") else "studio.html"
    if data and data.get("kind") in ("benchmark","sensitivity","joint"):
        page = data["kind"] + ".html"
        data = dict(data, plot=plot)
    template = files("biowzrd").joinpath(page).read_text(encoding="utf8")
    if page == "quality.html":
        fragment = files("biowzrd").joinpath("explore.html").read_text(encoding="utf8")
        template = template.replace("<!--EXPLORER-->", fragment)
        data = dict(data, plot=plot or {})
    payload = (
        json.dumps(data, allow_nan=False, ensure_ascii=True)
        .replace("<", r"\u003c")
        .replace(">", r"\u003e")
        .replace("&", r"\u0026")
    )
    with tables.output(destination) as stream:
        stream.write(template.replace("/*REPORT*/null", payload))
    return {"output": str(destination)}


def save(root, kind, title, summary, sections, notes, options=None, *, previews=(), plot=None):
    payload = {
        "schema_version": 1,
        "kind": kind,
        "title": title,
        "summary": summary,
        "notes": notes,
        "sections": [],
        "version": __version__,
        "created": datetime.now(timezone.utc).isoformat(),
        "settings": options or {},
        "python": platform.python_version(),
    }
    for name, records in sections.items():
        filename = name + ".tsv"
        if not records:
            continue
        n = tables.write_rows(root / filename, records)
        preview = []
        with_rows = tables.rows(root / filename)
        limit = 2500 if kind in ("quality", "compare") else 500
        paired = kind=="benchmark" and name in ("pairs","tests","effects")
        if paired:limit=5000
        for item in islice(with_rows, limit):
            if len(preview) * min(80, len(item)) >= (80000 if paired else 60000 if kind == "quality" else 12000):
                break
            if name in ("annotations","runs"):
                item = {k:v for k,v in item.items() if "contact" not in k.lower()}
            preview.append(dict(islice(item.items(), 80)))
            column_count = len(item)
        with_rows.close()
        payload["sections"].append(dict(name=name, rows=preview, total=n, columns=column_count))
    payload["sections"].extend(previews)
    with tables.output(root / "report.json") as f:
        json.dump(payload, f, ensure_ascii=False, allow_nan=False, indent=2)
    studio(root / "report.html", payload, plot)
    digests = {
        p.name: reads.fingerprint(p)
        for p in sorted(root.iterdir())
        if p.name != "INCOMPLETE" and p.is_file()
    }
    with tables.output(root / "checksums.json") as f:
        json.dump(digests, f, indent=2)
    return {"directory": str(root), "report": str(root / "report.html"), "summary": summary}


def verify(directory):
    root = Path(directory)
    if (root / "INCOMPLETE").exists() or not (root / "COMPLETE").is_file():
        raise ValueError("This run is incomplete. Use a completed report folder.")
    manifest = root / "checksums.json"
    if manifest.is_symlink():
        raise ValueError("Unexpected checksum link")
    data = json.loads(manifest.read_text(encoding="utf8"))
    if not isinstance(data, dict) or not {"report.html", "report.json"} <= data.keys():
        raise ValueError("Invalid report manifest")
    bad = []
    for name, digest in data.items():
        if not name or "/" in name or "\\" in name or ":" in name or name in (".", ".."):
            raise ValueError("Expected flat report filenames")
        p = root / name
        if p.is_symlink() or not p.is_file() or reads.fingerprint(p) != digest:
            bad.append(name)
    if bad:
        raise ValueError(f"Missing or changed: {', '.join(bad)}")
    count = len(data)
    if "run.lock.json" in data:
        from .pipelines import check_products

        lock = check_products(root)
        count += len(set(lock["products"]) - data.keys())
    return {"verified": count, "directory": str(root)}


def study(directory, output, samples=None, key="Run", hash_inputs=False):
    parts = study_parts(directory, samples, key, hash_inputs)
    with workdir(output) as root:
        return save(root, *parts)


def study_parts(directory, samples=None, key="Run", hash_inputs=False):
    index = {}
    if samples:
        for row in tables.rows(samples, [key]):
            name = row[key].strip()
            if not name or name in index:
                raise ValueError(f"Empty or duplicate sample key {name!r}")
            index[name] = row
        if not index:
            raise ValueError("Empty sample sheet")
    entries = list(reads.inventory(directory))
    names = {row["Accession"] for row in entries}
    if samples and names != index.keys():
        raise ValueError(
            f"Run IDs must match. Reads without metadata {sorted(names - index.keys())[:10]}, metadata without reads {sorted(index.keys() - names)[:10]}"
        )
    metrics = []
    sources = []
    seen = set()
    for entry in entries:
        name = entry["Accession"]
        paths = [Path(entry[field]) for field in ("Fastq1", "Fastq2") if entry[field]]
        before = [p.stat() for p in paths]
        for stat in before:
            identity = (stat.st_dev, stat.st_ino)
            if stat.st_ino and identity in seen:
                raise ValueError(f"Repeated physical input file at {name}")
            seen.add(identity)
        stats = reads.summarize(*paths)
        metrics.append({"Run": name, "layout": "paired" if len(paths) == 2 else "single", **stats})
        for p, stat in zip(paths, before):
            digest = reads.fingerprint(p) if hash_inputs else ""
            after = p.stat()
            if (stat.st_size, stat.st_mtime_ns, stat.st_ino) != (
                after.st_size,
                after.st_mtime_ns,
                after.st_ino,
            ):
                raise ValueError(f"Input changed during scan: {p}")
            sources.append({"Run": name, "file": p.name, "bytes": stat.st_size, "sha256": digest})
    sections = {"runs": metrics, "files": sources}
    if samples:
        joined = []
        for rec in metrics:
            meta = index[rec["Run"]]
            joined.append({**rec, **{"meta." + k: v for k, v in meta.items() if k != key}})
        sections["joined"] = joined
    total = sum(r["reads"] for r in metrics)
    summary = {
        "runs": len(metrics),
        "files": len(sources),
        "reads": total,
        "bases": sum(r["bases"] for r in metrics),
    }
    notes = [
        "Read counts include both mates. Q30 assumes Phred+33. GC uses A, C, G and T only.",
        "Structural checks cannot establish sample identity or biological suitability.",
    ]
    if samples:
        notes.append("The joined table includes sample metadata. Review before sharing.")
    return (
        "study",
        "Read quality",
        summary,
        sections,
        notes,
        {"hash_inputs": hash_inputs, "key": key},
    )


def audit(table, output, key=None):
    parts = audit_parts(table, key)
    with workdir(output) as root:
        return save(root, *parts)


def audit_parts(table, key=None):
    from collections import Counter

    counts = {}
    identifiers = set()
    duplicates = blank = 0
    n = 0
    for n, row in enumerate(tables.rows(table, [key] if key else []), 1):
        if key:
            value = row[key].strip()
            if not value:
                blank += 1
            elif value in identifiers:
                duplicates += 1
            else:
                identifiers.add(value)
        for col, raw in row.items():
            rec = counts.setdefault(col, Counter())
            val = raw.strip()
            rec["whitespace"] += int(raw != val)
            if not val:
                rec["blank"] += 1
                continue
            rec["present"] += 1
            try:
                number = float(val)
            except ValueError:
                rec["text"] += 1
            else:
                rec["numeric" if math.isfinite(number) else "nonfinite"] += 1
    if not n:
        raise ValueError("Empty data table")
    metrics = [
        {
            "column": col,
            **{k: rec[k] for k in ("present", "blank", "whitespace", "numeric", "text", "nonfinite")},
            "fraction_missing": rec["blank"] / n,
        }
        for col, rec in counts.items()
    ]
    summary = {"records": n, "columns": len(metrics), "blank_cells": sum(x["blank"] for x in metrics)}
    if key:
        summary.update(duplicate_keys=duplicates, blank_keys=blank)
    return (
        "audit",
        "Metadata audit",
        summary,
        {"columns": metrics},
        [
            "Only blank or whitespace-only fields count as missing. Key checks trim surrounding spaces. Duplicate counts exclude first occurrences."
        ],
        {"key": key},
    )


def fastp_file(path, root):
    if path.stat().st_size > 64 * 1024**2:
        raise ValueError(f"Report exceeds 64 MiB: {path}")
    try:
        summary = json.loads(path.read_text(encoding="utf-8-sig"))["summary"]
        record = {"run": str(path.relative_to(root))}
        for phase in ("before", "after"):
            item = summary[phase + "_filtering"]
            for field in ("total_reads", "total_bases", "q30_rate", "gc_content"):
                v = item[field]
                if field.startswith("total"):
                    if type(v) is not int or v < 0:
                        raise ValueError
                elif type(v) not in (float, int) or not 0 <= v <= 1:
                    raise ValueError
                record[phase + "_" + field] = v
        if (
            record["before_total_reads"] < record["after_total_reads"]
            or not record["before_total_reads"]
        ):
            raise ValueError
        record["retained_fraction"] = record["after_total_reads"] / record["before_total_reads"]
        return record
    except (KeyError, TypeError, ValueError, RecursionError) as e:
        raise ValueError(f"Invalid fastp summary: {path}") from e


def fastp_summary(directory, output):
    root = Path(directory)
    metrics = []
    for path in sorted(root.rglob("*.json")):
        if path.name != "fastp.json" and not path.name.endswith(("_report.json", ".fastp.json")):
            continue
        if (path.parent / "INCOMPLETE").exists():
            raise ValueError(f"Unfinished run at {path.parent}")
        metrics.append(fastp_file(path, root))
    if not metrics:
        raise ValueError("No fastp.json, *.fastp.json or *_report.json inputs found")
    before = sum(r["before_total_reads"] for r in metrics)
    after = sum(r["after_total_reads"] for r in metrics)
    with workdir(output) as root:
        return save(
            root,
            "fastp",
            "Filtering overview",
            dict(
                reports=len(metrics),
                reads_before=before,
                reads_after=after,
                retained_fraction=after / before,
            ),
            {"filtering": metrics},
            [
                "The overall retention fraction is the ratio of total reads after and before filtering. Runs with more reads have more weight.",
                "Filtering settings may differ between reports. Inspect the original fastp settings before comparing runs.",
            ],
        )
