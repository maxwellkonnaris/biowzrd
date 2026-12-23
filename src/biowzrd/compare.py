"""Cross-study exploration of verified quality reports and matched count matrices."""

import json
import math
from pathlib import Path

from . import annotations, public, reads, reports, tables, tools

LABELS = {"study", "sample", "group", "status", "qc_role", "qc_batch"}


def plot_data(rows, labels):
    if not rows:
        return {}
    keys = [k for k in rows[0] if k not in LABELS]
    # The interactive plots receive full columns, independent of the table preview.
    limit = min(64, 4_000_000 // len(rows))
    preferred = ["PC1", "PC2", "q30", "library_size", "detected", "reads", "unique_mapping"]
    keys.sort(key=lambda k: preferred.index(k) if k in preferred else len(preferred))
    metrics = {}
    for k in keys[:limit]:
        values = [float(r[k]) if r[k] != "" else None for r in rows]
        if any(v is not None for v in values):
            metrics[k] = values
    groups = {}
    for k in ("study", "group", "status", "qc_role", "qc_batch"):
        if k in rows[0]:
            groups[k] = [r[k] for r in rows]
    fields = sorted({k for row in labels for k in row}, key=lambda k: (not k.startswith("trait_"), k))
    for key in fields:
        if len(groups) >= min(32, 1_000_000 // len(rows)):
            break
        if "contact" in key.lower():
            continue
        values = [r.get(key, "") for r in labels]
        distinct = set(values) - {""}
        if (
            1 < len(distinct) <= 40
            and len(distinct) < len(rows)
            and all(len(v) <= 90 for v in distinct)
        ):
            groups["metadata · " + key] = values
    return dict(
        ids=[r["sample"] for r in rows],
        metrics=metrics,
        groups=groups,
        omitted=max(0, len(keys) - limit),
    )


def expression_matrix(studies):
    import numpy as np

    sums = {}
    blocks = []
    for path, digest, rows in studies:
        if path.is_symlink() or not path.is_file() or reads.fingerprint(path) != digest:
            raise ValueError("Count PCA requires unchanged data/counts.tsv from each download")
        if not all(r.get("library_size") and int(r["library_size"]) > 0 for r in rows):
            raise ValueError("Count PCA needs a positive library size for every sample")
        names = [r["sample"] for r in rows]
        sizes = np.array([int(r["library_size"]) for r in rows])
        blocks.append((path, digest, names, sizes))
        seen = set()
        for row in tables.rows(path):
            gene = row.pop(next(iter(row))).strip()
            if not seen and set(row) != set(names):
                raise ValueError("Count columns must match the measured sample IDs")
            if not gene or gene in seen:
                raise ValueError("Missing or repeated feature in count matrix")
            seen.add(gene)
            if len(blocks) > 1 and gene not in sums:
                continue
            x = np.log1p(1e6 * np.array([public.integer(row[n]) for n in names]) / sizes)
            a, b = sums.get(gene, (0, 0))
            sums[gene] = a + x.sum(), b + x @ x
        sums = {g: v for g, v in sums.items() if g in seen}
    n = sum(len(b[2]) for b in blocks)
    variances = {g: b - a * a / n for g, (a, b) in sums.items()}
    features = sorted(variances, key=lambda g: (-variances[g], g))[: min(500, 12_000_000 // n)]
    features = [g for g in features if variances[g] > 1e-10]
    if len(features) < 2:
        raise ValueError("Count PCA needs at least two shared variable feature IDs")
    matrix = np.empty((n, len(features)))
    index = {g: i for i, g in enumerate(features)}
    start = 0
    for path, digest, names, sizes in blocks:
        for row in tables.rows(path):
            gene = row.pop(next(iter(row))).strip()
            if gene in index:
                matrix[start : start + len(names), index[gene]] = np.log1p(
                    1e6 * np.array([public.integer(row[s]) for s in names]) / sizes
                )
        if reads.fingerprint(path) != digest:
            raise ValueError("Counts changed during comparison")
        start += len(names)
    return matrix, features, len(sums)


def project(rows, blocks, counts, summary, notes):
    try:
        import numpy as np
    except ImportError:
        if counts:
            raise ImportError("Count PCA needs NumPy. Use the native app or install biowzrd[analysis].")
        notes.append("Install NumPy or use the native app for QC principal components.")
        return []
    if counts:
        matrix, features, shared = expression_matrix(blocks)
        summary.update(shared_features=shared, projection="Count PCA")
        notes.append(
            "Centered log(1 + counts per million) on the most variable shared IDs. Verify reference builds, units, assay and feature definitions. No batch correction is applied."
        )
    else:
        features = [k for k in list(rows[0]) if k not in LABELS and all(r[k] != "" for r in rows)][:64]
        if len(features) < 2:
            notes.append("QC PCA requires two complete measurements across all samples.")
            return []
        matrix = np.array([[float(r[k]) for k in features] for r in rows])
        std = matrix.std(axis=0)
        matrix = matrix[:, std > 0] / std[std > 0]
        features = [k for k, s in zip(features, std) if s > 0]
        summary["projection"] = "QC PCA"
        notes.append(
            "QC PCA uses centered, unit-variance measurements present for every sample. Correlated measurements can overweight one aspect of quality."
        )
    means = matrix.mean(axis=0)
    matrix -= means
    eigenvalues, vectors = np.linalg.eigh(matrix.T @ matrix)
    if len(rows) < 3 or len(features) < 2 or eigenvalues[-2] <= max(1e-12, eigenvalues[-1] * 1e-12):
        if counts:
            raise ValueError("Count PCA needs at least three samples and two independent components")
        summary.pop("projection", None)
        notes.append("No two-dimensional QC projection was supported by the available variation.")
        return []
    axes = vectors[:, -1:-3:-1]
    for axis in axes.T:
        if axis[np.argmax(abs(axis))] < 0:
            axis *= -1
    scores = matrix @ axes
    top = np.argsort(-np.sum(axes**2, axis=1), kind="stable")[:12] if counts else []
    for i, (row, (x, y)) in enumerate(zip(rows, scores)):
        row.update(PC1=float(x), PC2=float(y))
        for j in top:
            row["log1p CPM · " + features[j]] = float(matrix[i, j] + means[j])
    summary.update(
        dimensions=len(features), variance=[float(v / eigenvalues.sum()) for v in eigenvalues[-1:-3:-1]]
    )
    return [dict(feature=f, PC1=float(a), PC2=float(b)) for f, (a, b) in zip(features, axes)]


def compare(studies, output, counts_pca=False):
    samples, labels, sources, blocks, downloads = [], [], [], [], []
    seen = set()
    for folder in studies:
        path = Path(folder)
        if (path / "quality").is_dir():
            path = path / "quality"
        if Path(folder).is_symlink() or path.is_symlink() or path.resolve() in seen:
            raise ValueError("Choose distinct, unlinked study folders")
        seen.add(path.resolve())
        if Path(output).resolve().is_relative_to(Path(folder).resolve()):
            raise ValueError("Save the comparison outside the study folders")
        reports.verify(path)
        files = json.loads((path / "checksums.json").read_text(encoding="utf8"))
        report = json.loads((path / "report.json").read_text(encoding="utf8"))
        if report["kind"] != "quality" or "samples.tsv" not in files:
            raise ValueError(f"{path.name} needs a quality report with samples")
        q = report["summary"]
        name = q.get("source") or (path.parent.name if path.name == "quality" else path.name)
        if any(s["study"] == name for s in sources):
            raise ValueError(
                f"Repeated study label {name}. Choose distinct sources or rename local reports."
            )
        rows = list(tables.rows(path / "samples.tsv", ["sample", "status", "group"]))
        if not rows or len(rows) != q["samples"] or len({r["sample"] for r in rows}) != len(rows):
            raise ValueError("Sample count mismatch or repeated ID")
        if len(rows) + len(samples) > 100000:
            raise ValueError("Compare up to 100,000 sample rows at a time")
        lookup = {}
        if "annotations.tsv" in files:
            for r in tables.rows(path / "annotations.tsv", ["sample"]):
                sample = r.pop("sample")
                lookup[sample] = {
                    k.removeprefix("field."): v
                    for k, v in r.items()
                    if v and k.startswith("field.") and "contact" not in k.lower()
                }
        if "downloads.tsv" in files:
            downloads.extend(dict(study=name, **r) for r in tables.rows(path / "downloads.tsv"))
        for r in rows:
            r["study"] = name
            labels.append(lookup.get(r["sample"], {}))
        samples.extend(rows)
        sources.append(
            dict(
                study=name,
                provider=q.get("provider", "Local"),
                samples=len(rows),
                blockers=q["blockers"],
                reviews=q["reviews"],
                downloaded=q.get("downloaded", ""),
                linked=q.get("linked", ""),
                report_sha256=files["report.json"],
            )
        )
        if counts_pca:
            if path == Path(folder) or q["blockers"] or (path.parent / "data").is_symlink():
                raise ValueError(
                    "Select the parent download folders for count PCA. Inputs must be unblocked with unlinked data directories."
                )
            blocks.append(
                (path.parent / "data" / "counts.tsv", report["settings"].get("counts_sha256"), rows)
            )
    if len(sources) < 2:
        raise ValueError("Select two or more completed studies")
    rows = annotations.wide(samples)
    if any(
        not math.isfinite(float(v))
        for row in rows
        for k, v in row.items()
        if k not in LABELS and v != ""
    ):
        raise ValueError("Non-finite measurement in report")
    summary = dict(
        studies=len(sources),
        samples=len(rows),
        blockers=sum(s["blockers"] for s in sources),
        reviews=sum(s["reviews"] for s in sources),
    )
    notes = [
        "Each row represents a study and a sample ID. The same ID in different studies remains separate. Points can reflect technical or study effects. Inspect metadata before interpreting separation."
    ]
    loadings = project(rows, blocks, counts_pca, summary, notes)
    annotations_table = annotations.wide(
        [
            {"study": s["study"], "sample": s["sample"], **{"field." + k: v for k, v in a.items()}}
            for s, a in zip(rows, labels)
            if a
        ]
    )
    sections = dict(
        studies=sources,
        samples=rows,
        loadings=loadings,
        downloads=downloads,
        annotations=annotations_table,
    )
    with tools.workdir(output) as root:
        return reports.save(
            root,
            "compare",
            "Compare studies",
            summary,
            sections,
            notes,
            dict(counts_pca=counts_pca),
            plot=plot_data(rows, labels),
        )
