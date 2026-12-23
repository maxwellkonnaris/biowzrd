"""Review upstream metadata without downloading workflow code or changing a run."""

import json
import re
from datetime import datetime, timezone
from importlib.resources import files
from urllib.request import Request, urlopen

from . import reports, tables, tools

SOURCE = "https://nf-co.re/pipelines.json"
FAMILIES = {
    "Microbiome": "ampliseq taxprofiler",
    "Data access and QC": "fetchngs demultiplex fastqrepair fastquorum genomeqc",
    "Transcriptomics": "rnaseq smrnaseq rnasplice isoseq riboseq nascent slamseq nanostring",
    "Single cell and imaging": "scrnaseq scnanoseq mcmicro pixelator",
    "Epigenomics": "atacseq chipseq cutandrun methylseq mnaseseq hic hicar",
    "Human variation": "sarek raredisease rnavar rnafusion circdna",
    "Long reads": "nanoseq",
}
FAMILY = {k: g for g, names in FAMILIES.items() for k in names.split()}


def snapshot(raw):
    if not isinstance(raw, dict) or not isinstance(raw.get("remote_workflows"), list):
        raise ValueError("Unexpected upstream workflow catalog")
    records = {}
    for row in raw["remote_workflows"]:
        name = row.get("name") if isinstance(row, dict) else None
        if not isinstance(name, str) or name not in FAMILY:
            continue
        if (
            row.get("full_name") != "nf-core/" + name
            or row.get("archived", True)
            or row.get("disabled", True)
            or row.get("private", True)
        ):
            continue
        if name in records:
            raise ValueError(f"Duplicate workflow {name}")
        releases = []
        for r in row.get("releases") or []:
            if not isinstance(r, dict) or not re.fullmatch(
                r"v?\d+(?:\.\d+){1,2}", str(r.get("tag_name", ""))
            ):
                continue
            if not re.fullmatch(r"[a-f0-9]{40}", str(r.get("tag_sha", ""))) or not r.get("published_at"):
                raise ValueError(f"Missing release identity for {name}")
            when = datetime.fromisoformat(r["published_at"].replace("Z", "+00:00"))
            if when.tzinfo is None:
                raise ValueError("Missing release time zone")
            releases.append((tuple(map(int, r["tag_name"].lstrip("v").split("."))), when, r))
        if not releases:
            continue
        _, when, r = max(releases, key=lambda v: v[:2])
        tag = r["tag_name"]
        stars = row.get("stargazers_count")
        if type(stars) is not int or stars < 0:
            raise ValueError(f"Missing interest metric for {name}")
        records[name] = dict(
            name=name,
            area=FAMILY[name],
            version=tag,
            released=when.date().isoformat(),
            stars=stars,
            revision=r["tag_sha"],
            nextflow=str(r.get("nextflow_version") or "unspecified")[:60],
            documentation=f"https://nf-co.re/{name}/{tag}",
            source=f"https://github.com/nf-core/{name}/tree/{r['tag_sha']}",
        )
    if not records:
        raise ValueError("No reviewed workflows in the response")
    return {
        "source": SOURCE,
        "retrieved": datetime.now(timezone.utc).isoformat(),
        "entries": sorted(records.values(), key=lambda r: (r["area"], r["name"])),
    }


def bundled():
    return json.loads(files("biowzrd").joinpath("workflows.json").read_text(encoding="utf8"))


def fetch():
    with urlopen(
        Request(SOURCE, headers={"User-Agent": "biowzrd public catalog"}), timeout=25
    ) as response:
        if response.url != SOURCE:
            raise ValueError("Unexpected catalog redirect")
        raw = response.read(32 * 1024 * 1024 + 1)
    if len(raw) > 32 * 1024 * 1024:
        raise ValueError("Upstream catalog exceeds 32 MiB")
    return snapshot(json.loads(raw))


def changes(old, new):
    a, b = ({v["name"]: v for v in d["entries"]} for d in (old, new))
    result = []
    for name in sorted(a.keys() | b.keys()):
        x, y = a.get(name, {}), b.get(name, {})
        if not y:
            state = "unavailable"
        elif not x:
            state = "new"
        elif x["version"] != y["version"]:
            state = "version changed"
        elif x["revision"] != y["revision"]:
            state = "retagged"
        else:
            continue
        result.append(
            dict(
                name=name,
                status=state,
                previous=x.get("version", ""),
                candidate=y.get("version", ""),
                previous_revision=x.get("revision", ""),
                candidate_revision=y.get("revision", ""),
            )
        )
    return result


def catalog(output, online=False, query=None):
    from .pipelines import recipes

    baseline = bundled()
    current = fetch() if online else baseline
    diff = changes(baseline, current)

    def matches(row):
        return not query or query.casefold() in " ".join(str(v) for v in row.values()).casefold()

    local = [
        dict(
            recipe=name,
            steps=" → ".join(x["command"] for x in spec),
            requires="R + ALDEx3" if name.endswith("-da") else "built in",
        )
        for name, spec in recipes().items()
    ]
    local = [r for r in local if matches(r)]
    remote = [r for r in current["entries"] if matches(r)]
    if not local and not remote:
        raise ValueError("No matching workflows. Try a broader search.")
    with tools.workdir(output) as root:
        with tables.output(root / "catalog.json") as f:
            json.dump(current, f, indent=2, sort_keys=True)
        return reports.save(
            root,
            "catalog",
            "Workflow library",
            dict(recipes=len(local), external=len(remote), changes=len(diff)),
            {"recipes": local, "external": remote, "changes": diff},
            [
                "Recipes run inside biowzrd. External entries are reference links to stable upstream releases. No upstream code is installed or launched.",
                "Stars measure repository interest, not scientific validity or the number of successful analyses. Release data and changes cover a curated list. Changes are compared to the bundled snapshot before search filtering.",
                "Source " + current["source"] + " · retrieved " + current["retrieved"],
            ],
            dict(online=online, query=query),
        )
