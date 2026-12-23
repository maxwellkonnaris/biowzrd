"""Four matched preprocessing choices for read-level QC features."""

import random
from collections import Counter
from pathlib import Path

from . import reads, tables


def example(index):
    rng = random.Random(804 + index)
    for _ in range(320):
        length = rng.choice([65, 75, 85, 95, 105, 115])
        tail = rng.randrange(0, 7 + index * 2)
        sequence = rng.choices(b"ACGT", weights=[3, 2, 2, 3], k=length - tail)
        sequence += rng.choices(b"ACGT", weights=[1, 4, 4, 1], k=tail)
        score = rng.randrange(17, 39)
        yield (
            (
                b"read",
                bytes(sequence),
                bytes([score + 33]) * (length - tail) + b"%" * tail,
            ),
        )


def read_design(design, trim, mean):
    if not design:
        trim = 20 if trim is None else trim
        mean = 25 if mean is None else mean
        if not 1 <= trim <= 93 or not 1 <= mean <= 93:
            raise ValueError("Choose Phred thresholds from 1 to 93")
        return [
            dict(method=name, trim_q=t, mean_q=m)
            for name, t, m in (
                ("Original", 0, 0),
                ("Trim", trim, 0),
                ("Filter", 0, mean),
                ("Both", trim, mean),
            )
        ]
    if trim is not None or mean is not None:
        raise ValueError(
            "Specify thresholds in the design table or command options, not both"
        )
    settings = []
    for row in tables.rows(design, ["method", "trim_q", "mean_q"]):
        if set(row) - {"method", "trim_q", "mean_q", "min_length", "max_n"}:
            raise ValueError(
                "Allowed FASTQ settings are trim_q, mean_q, min_length and max_n"
            )
        name = row.pop("method").strip()
        if not name or any(r["method"] == name for r in settings):
            raise ValueError("Use unique, nonempty method names")
        for key, v in row.items():
            if not v.isdecimal() or (key.endswith("_q") and int(v) > 93):
                raise ValueError(
                    f"Invalid {key} for {name}. Use nonnegative integers and Phred scores up to 93"
                )
        settings.append(dict(method=name, **{k: int(v) for k, v in row.items()}))
        if len(settings) > 16:
            raise ValueError("Choose 2 to 16 settings")
    if len(settings) < 2:
        raise ValueError("Choose 2 to 16 settings")
    return settings


def tally(pairs, feature, settings):
    counts = [Counter() for _ in settings]
    groups = {}
    for i, row in enumerate(settings):
        low = bytes(range(33, 33 + row["trim_q"]))
        groups.setdefault(low, []).append((counts[i], row))
    for pair in pairs:
        for _, seq, q in pair:
            for low, methods in groups.items():
                quality = q.rstrip(low) if low else q
                length = len(quality)
                if not length:
                    continue
                score = sum(quality) - 33 * length
                bases = seq[:length].upper()
                if feature == "gc":
                    gc = bases.count(b"G") + bases.count(b"C")
                    called = gc + bases.count(b"A") + bases.count(b"T")
                    key = (
                        f"GC {round(100 * gc / called):03d}%" if called else "Uncalled"
                    )
                elif feature == "length":
                    key = f"{length} bp"
                else:
                    key = f"Mean Q{round(score / length):02d}"
                for counter, rule in methods:
                    if (
                        length < rule.get("min_length", 0)
                        or score < rule["mean_q"] * length
                    ):
                        continue
                    if "max_n" in rule and bases.count(b"N") > rule["max_n"]:
                        continue
                    counter[key] += 1
    return counts


def experiment(root, directory, demo, feature, trim, mean, design):
    settings = read_design(design, trim, mean)
    sources, samples = [], {}
    if demo:
        for i in range(16):
            samples[f"Demo-{i + 1:02}"] = tally(example(i), feature, settings)
    else:
        for row in reads.inventory(directory):
            sample = row["Accession"]
            paths = [Path(row[k]) for k in ("Fastq1", "Fastq2") if row[k]]
            before = [p.stat() for p in paths]
            samples[sample] = tally(reads.paired_records(*paths), feature, settings)
            for path, stat in zip(paths, before):
                sources.append(
                    dict(sample=sample, file=path.name, sha256=reads.fingerprint(path))
                )
                after = path.stat()
                if (stat.st_size, stat.st_mtime_ns, stat.st_ino) != (
                    after.st_size,
                    after.st_mtime_ns,
                    after.st_ino,
                ):
                    raise ValueError(f"Read file changed during benchmark: {path}")
    features = sorted(
        {f for group in samples.values() for counts in group for f in counts}
    )
    if not features:
        raise ValueError(
            "No retained reads in any method. Include an unfiltered baseline."
        )
    if (
        len(features) * len(samples) * len(settings) > 12_000_000
        or "feature" in samples
    ):
        raise ValueError("Too many read bins or reserved sample name 'feature'")
    paths = []
    for i, method in enumerate(settings):
        path = root / (
            f"method-{i + 1:02}.tsv" if design else method["method"] + ".tsv"
        )
        tables.write_rows(
            path,
            (
                {"feature": f, **{s: c[i][f] for s, c in samples.items()}}
                for f in features
            ),
        )
        paths.append(path)
    return paths, settings, sources
