"""Local, deterministic pipelines with typed steps, strict replay and fresh destinations."""

import hashlib
import json
import platform
import re
import sys
from datetime import datetime, timezone
from importlib.resources import files
from pathlib import Path

from . import __version__, aldex, automation, reads, reports, tables, tools

ALLOWED = {
    "quality",
    "geo-import",
    "subset",
    "gdc",
    "quant",
    "fastqc",
    "peaks",
    "methylation",
    "variants",
    "analyze",
    "study",
    "counts",
    "audit",
    "cells",
    "featurecounts",
    "enrich",
    "fastp-report",
    "merge",
    "manifest",
    "prepare",
}
FILE_STEPS = {"featurecounts", "merge", "manifest", "prepare"}


def step(command, output, **kwargs):
    return {"command": command, "arguments": dict(output=output, **kwargs)}


def recipes(group="Group", case="B", control="A", pair=None, gamma=0.5, draws=2000, seed=42):
    meta = "inputs/samples.tsv"
    counts = "inputs/counts.tsv"
    design = dict(group=group, case=case, control=control, gamma=gamma, draws=draws, seed=seed)
    if pair:
        design["pair"] = pair
    qc = step("audit", "metadata", table=meta, key="Sample")
    bulk = step("analyze", "study", metadata=meta, counts=counts)
    example = step("analyze", "example", demo=True, hash_inputs=True)
    fc = step("featurecounts", "matrix.tsv", path="inputs/featureCounts.txt")
    cells = step("cells", "cells", directory="inputs/matrix", metadata="inputs/barcodes.tsv")
    library = {
        "example": [
            example,
            step("audit", "sample-check", table="steps/example/example-samples.tsv", key="Sample"),
            step(
                "analyze",
                "composition",
                counts="steps/example/example-counts.tsv",
                metadata="steps/example/example-samples.tsv",
                group="Group",
                pseudocount=0.5,
                distances=True,
            ),
        ],
        "metadata": [qc],
        "quality": [step("quality", "audit", directory="inputs/dataset")],
        "read-quality": [
            qc,
            step(
                "study",
                "read-qc",
                directory="inputs/reads",
                samples=meta,
                key="Sample",
                hash_inputs=True,
            ),
        ],
        "fastp-summary": [step("fastp-report", "filtering", directory="inputs/qc")],
        "bulk": [qc, bulk],
        "cohort": [
            qc,
            step(
                "analyze",
                "cohort",
                counts=counts,
                metadata=meta,
                directory="inputs/reads",
                hash_inputs=True,
            ),
        ],
        "diversity": [
            qc,
            step("analyze", "diversity", counts=counts, metadata=meta, distances=True, pseudocount=0.5),
        ],
        "featurecounts": [qc, fc, step("analyze", "study", counts="steps/matrix.tsv", metadata=meta)],
        "single-cell": [
            qc,
            cells,
            step("analyze", "study", counts="steps/cells/pseudobulk.tsv", metadata=meta),
        ],
        "enrichment": [
            step(
                "enrich",
                "sets",
                selected="inputs/selected.txt",
                background="inputs/tested.txt",
                sets="inputs/sets.gmt",
            )
        ],
    }
    library.update(
        {
            "geo-study": [
                step(
                    "geo-import", "imported", counts="inputs/raw.tsv.gz", series="inputs/series.txt.gz"
                ),
                step(
                    "analyze",
                    "study",
                    counts="steps/imported/counts.tsv",
                    metadata="steps/imported/samples.tsv",
                ),
            ],
            "gdc": [
                qc,
                step("gdc", "genes", directory="inputs/star", metadata=meta),
                step("analyze", "study", counts="steps/genes/counts.tsv", metadata=meta),
            ],
            "fastqc": [step("fastqc", "quality", directory="inputs/qc")],
            "peaks": [step("peaks", "overlap", directory="inputs/peaks")],
            "methylation": [step("methylation", "coverage", path="inputs/sites.cov")],
            "variants": [step("variants", "genotypes", path="inputs/cohort.vcf")],
        }
    )
    for method in ("salmon", "kallisto", "rsem"):
        library[method] = [
            qc,
            step("quant", "estimates", method=method, directory="inputs/" + method, metadata=meta),
        ]
    for name in ("bulk", "featurecounts", "single-cell", "cohort", "gdc"):
        previous = library[name]
        library[name + "-da"] = [
            *previous[:-1],
            step(
                "analyze",
                "aldex3",
                **{**{k: v for k, v in previous[-1]["arguments"].items() if k != "output"}, **design},
            ),
        ]
    library["example-da"] = [
        example,
        step(
            "analyze",
            "aldex3",
            counts="steps/example/example-counts.tsv",
            metadata="steps/example/example-samples.tsv",
            **design,
        ),
    ]
    library["sensitivity-da"] = [qc] + [
        step("analyze", label, counts=counts, metadata=meta, **{**design, "gamma": value})
        for label, value in (("zero", 0.0), ("chosen", gamma), ("double", 2 * gamma))
    ]
    return library


def read_json(path, limit=2**20):
    with Path(path).open("rb") as stream:
        raw = stream.read(limit + 1)
    if len(raw) > limit:
        raise ValueError(f"JSON exceeds {limit} bytes")
    try:
        obj = json.loads(raw.decode("utf-8-sig"), object_pairs_hook=automation.unique_fields)
        json.dumps(obj, allow_nan=False)
    except (RecursionError, UnicodeError, json.JSONDecodeError) as exc:
        raise ValueError("Expected JSON encoded as UTF-8") from exc
    return obj


def identity(spec):
    package = files("biowzrd")
    if getattr(sys, "frozen", False):
        code = reads.fingerprint(sys.executable)
    else:
        h = hashlib.sha256()
        for f in sorted(package.iterdir(), key=lambda item: item.name):
            if f.name.endswith((".py", ".R", ".html", ".json")) and f.is_file():
                h.update(f.name.encode() + b"\0" + hashlib.sha256(f.read_bytes()).digest())
        code = h.hexdigest()
    result = dict(
        biowzrd=__version__,
        code_sha256=code,
        python=platform.python_version(),
        system=platform.system(),
        machine=platform.machine(),
    )
    if any(s["arguments"].get("case") for s in spec):
        result.update(aldex.runtime())
    if any(s["arguments"].get("pca") for s in spec):
        import numpy

        result["numpy"] = numpy.__version__
    return result


def validate(spec, inputs, destination):
    from .cli import parser
    from .workbench import local

    if not isinstance(spec, list) or not 1 <= len(spec) <= 24:
        raise ValueError("Supply a list of 1 to 24 pipeline steps")
    source = Path(inputs).resolve(strict=True) if inputs else None
    if source is not None and (
        not source.is_dir() or source == Path(source.anchor) or source == Path.home().resolve()
    ):
        raise ValueError("Use a dedicated input directory")
    destination = Path(destination).resolve()
    parser_root = parser()
    schema = {
        s["name"]: s["inputSchema"]["properties"] for s in automation.catalog(parser_root)["tools"]
    }
    previous = set()
    jobs = []
    paths = {}
    for item in spec:
        if (
            not isinstance(item, dict)
            or not isinstance(item.get("command"), str)
            or item["command"] not in ALLOWED
        ):
            raise ValueError(
                "Unsupported pipeline step. Only approved local analysis commands are allowed."
            )
        args = automation.prepare(parser_root, item)
        target = str(args.output)
        if (
            not re.fullmatch(r"[a-z][a-z0-9_-]{0,54}(?:\.tsv)?", target)
            or target in previous
            or (target.endswith(".tsv") != (args.command in FILE_STEPS))
        ):
            raise ValueError("Use unique lowercase step names and .tsv only for table outputs")
        for key, field in schema[args.command].items():
            if key == "output" or field.get("format") != "path" or getattr(args, key) is None:
                continue
            value = str(item["arguments"][key])
            parts = value.split("/")
            if len(parts) < 2 or any(not k or k.startswith(".") or "\\" in k or ":" in k for k in parts):
                raise ValueError("Use relative inputs/file or steps/name/file references")
            if parts[0] == "inputs" and source:
                path = local(source, Path(*parts[1:]))
                if not path.exists():
                    raise FileNotFoundError(value)
                if path.is_dir() and destination.is_relative_to(path):
                    raise ValueError("Keep outputs outside the scanned input folder")
                paths[value] = path
            elif parts[0] == "steps" and parts[1] in previous:
                path = destination.joinpath(*parts)
            else:
                raise ValueError(f"Missing input directory or unknown previous step for {value}")
            setattr(args, key, path)
        previous.add(target)
        args.output = destination / "steps" / target
        jobs.append(args)
    return jobs, paths


def inventory(paths):
    records = {}
    for name, path in sorted(paths.items()):
        if not path.exists() or path.is_symlink():
            raise ValueError(f"Missing or linked input {name}")
        for f in sorted(path.rglob("*")) if path.is_dir() else [path]:
            if (
                f.is_symlink()
                or (not f.is_dir() and not f.is_file())
                or not f.resolve().is_relative_to(path.resolve())
            ):
                raise ValueError("Pipeline inputs and results must be ordinary, unlinked files")
            if f.is_dir():
                continue
            if f.stat().st_nlink > 1:
                raise ValueError("Hard-linked files are unsupported")
            key = name + "/" + f.relative_to(path).as_posix() if f != path else name
            records[key] = reads.fingerprint(f)
    return records


def run(
    output,
    recipe="example",
    inputs=None,
    spec=None,
    group="Group",
    case="B",
    control="A",
    pair=None,
    gamma=0.5,
    draws=2000,
    seed=42,
    expected=None,
):
    from .cli import run_one

    if expected is not None:
        instructions = expected["steps"]
        recipe = expected["recipe"]
    elif spec:
        if recipe != "example" or (group, case, control, pair, gamma, draws, seed) != (
            "Group",
            "B",
            "A",
            None,
            0.5,
            2000,
            42,
        ):
            raise ValueError("Put custom settings inside the specification only")
        instructions = read_json(spec)
        recipe = "custom"
    else:
        if not recipe.endswith("-da") and (group, case, control, pair, gamma, draws, seed) != (
            "Group",
            "B",
            "A",
            None,
            0.5,
            2000,
            42,
        ):
            raise ValueError("Choose a -da recipe to supply ALDEx3 options")
        if recipe.startswith("example") and inputs is not None:
            raise ValueError("Examples use synthetic data. Choose a study recipe for your input folder.")
        instructions = recipes(group, case, control, pair, gamma, draws, seed)[recipe]
    if recipe == "sensitivity-da" and expected is None and gamma <= 0:
        raise ValueError("Sensitivity analysis requires a positive gamma")
    jobs, paths = validate(instructions, inputs, output)
    for job, instruction in zip(jobs, instructions):
        for name, value in vars(job).items():
            if name != "command" and name not in instruction["arguments"] and value is not None:
                instruction["arguments"][name] = value
    runtime = identity(instructions)
    sources = inventory(paths)
    if expected is not None:
        if runtime != expected["environment"]:
            raise ValueError(
                "Runtime differs from the original analysis. Restore the recorded software."
            )
        if sources != expected["inputs"]:
            raise ValueError("Inputs changed since the original analysis. No steps were run.")
    with tools.workdir(output) as root:
        (root / "steps").mkdir()
        started = datetime.now(timezone.utc).isoformat()
        rows = []
        previews = []
        for i, job in enumerate(jobs, 1):
            stage_start = datetime.now(timezone.utc).isoformat()
            code, result = run_one(job)
            if code:
                raise ValueError(f"Step {i} ({job.command}) failed. {result['message']}")
            rows.append(
                dict(
                    step=i,
                    command=job.command,
                    result=job.output.name,
                    status=result["summary"]["status"] if job.command == "quality" else "complete",
                    started=stage_start,
                    finished=datetime.now(timezone.utc).isoformat(),
                    exit_code=code,
                )
            )
            if job.output.is_dir():
                reports.verify(job.output)
                report = read_json(job.output / "report.json", 64 * 1024 * 1024)
                for section in report["sections"]:
                    if len(previews) < 23:
                        previews.append(dict(section, name=job.output.name + "/" + section["name"]))
        sections = {"stages": rows}
        if recipe == "sensitivity-da":
            outputs = [
                list(tables.rows(root / "steps" / folder / "contrast.tsv"))
                for folder in ("zero", "chosen", "double")
            ]

            def sensitivity():
                for entries in zip(*outputs, strict=True):
                    if len({r["feature"] for r in entries}) != 1:
                        raise ValueError("Feature order drift between sensitivity runs")
                    row = {"feature": entries[0]["feature"]}
                    for suffix, record in zip(("zero", "chosen", "double"), entries):
                        for field in ("mean_log2_effect", "p_adj_bh"):
                            row[field + "_" + suffix] = record[field]
                    yield row

            tables.write_rows(root / "steps" / "sensitivity.tsv", sensitivity())
            sections["sensitivity"] = tables.rows(root / "steps" / "sensitivity.tsv")
        if inventory(paths) != sources:
            raise ValueError("Inputs changed during the analysis")
        products = inventory({"steps": root / "steps"})
        analytical = {k: v for k, v in products.items() if k.endswith((".tsv", ".csv", ".fq"))}
        if expected is not None and analytical != expected["analytical"]:
            raise ValueError("Replay produced different analytical files. The run remains incomplete.")
        lock = dict(
            schema_version=1,
            started=started,
            recipe=recipe,
            steps=instructions,
            environment=runtime,
            inputs=sources,
            analytical=analytical,
            products=products,
            created=datetime.now(timezone.utc).isoformat(),
        )
        with tables.output(root / "run.lock.json") as stream:
            json.dump(lock, stream, sort_keys=True, indent=2, allow_nan=False)
        notes = [
            "Each stage has its own outputs under steps/. Open its report for methods, warnings and full tables.",
            "Replay compares the recorded runtime, SHA-256 input identities and exact analytical files. Timestamped presentation files are verified separately. A match does not establish scientific validity.",
        ]
        if any(j.command == "quality" for j in jobs):
            notes.append(
                "Read the quality stage status and open its report for sample-level findings. A completed run can contain data blockers."
            )
        if any(j.command == "analyze" and j.case for j in jobs):
            notes.append(
                "Only ALDEx3 was used for differential abundance. Check the contrast, gamma, design and R messages in the ALDEx3 stage."
            )
        if recipe == "sensitivity-da":
            notes.append(
                f"Matched seeds with gamma values 0, {instructions[2]['arguments']['gamma']} and {instructions[3]['arguments']['gamma']}. Each column uses its own BH family. Do not select the most significant setting."
            )
        result = reports.save(
            root,
            "pipeline",
            f"Pipeline · {recipe}",
            dict(
                steps=len(rows),
                inputs=len(sources),
                analytical_files=len(analytical),
                replayed=expected is not None,
            ),
            sections,
            notes,
            dict(recipe=recipe),
            previews=previews,
        )
        return dict(result, lock=str(root / "run.lock.json"))


def check_products(root):
    lock = read_json(root / "run.lock.json", 64 * 1024 * 1024)
    if isinstance(lock,dict) and lock.get("recipe")=="sensitivity":
        products={p.name:reads.fingerprint(p) for p in root.glob("*.tsv") if not p.is_symlink()}
        if (not products or products!=lock.get("products") or "design.tsv" not in products or
            lock.get("schema_version")!=1 or not isinstance(lock.get("options"),dict)):
            raise ValueError("Invalid sensitivity lock or changed tables")
        return lock
    if (
        not isinstance(lock, dict)
        or not isinstance(lock.get("recipe"), str)
        or lock.get("recipe") not in {*recipes(), "custom"}
        or lock.get("schema_version") != 1
        or not {"recipe", "steps", "environment", "inputs", "analytical", "products"} <= lock.keys()
    ):
        raise ValueError("Invalid pipeline lock")
    products = inventory({"steps": root / "steps"})
    if not isinstance(lock["steps"], list) or not isinstance(lock["recipe"], str):
        raise ValueError("Invalid step list")
    if products != lock["products"] or lock["analytical"] != {
        k: v for k, v in products.items() if k.endswith((".tsv", ".csv", ".fq"))
    }:
        raise ValueError("Missing or changed pipeline results")
    return lock


def replay(directory, output, inputs=None):
    reports.verify(directory)
    if not (directory / "run.lock.json").is_file() or (directory / "run.lock.json").is_symlink():
        raise ValueError("Choose a verified pipeline directory")
    lock = check_products(directory)
    if lock["recipe"]=="sensitivity":
        from .cli import parser
        from .sensitivity import sensitivity
        args=automation.prepare(parser(),dict(command="sensitivity",arguments={**{k:v for k,v in lock["options"].items() if v is not None},"output":str(output)}))
        if not set(lock["options"])<=vars(args).keys()-{"inputs","output","command","json"}:
            raise ValueError("Unexpected replay settings")
        genus_map = directory / "genus_map.tsv" if "genus_map.tsv" in lock["products"] else None
        return sensitivity(output, inputs=inputs, expected=lock, verified_genus=genus_map, **lock["options"])
    return run(output, inputs=inputs, expected=lock)
