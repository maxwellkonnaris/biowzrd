"""One typed tool catalog for CLI discovery, Python callers and JSON clients."""

import argparse
import json
import math
import sys
from pathlib import Path

from . import __version__


class UsageError(ValueError):
    pass


class Parser(argparse.ArgumentParser):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, allow_abbrev=False, **kwargs)

    def error(self, message):
        raise UsageError(message)


def commands(root):
    group = next(a for a in root._actions if isinstance(a, argparse._SubParsersAction))
    return {k: v for k, v in group.choices.items() if k not in ("schema", "request", "workbench")}


def definition(name, parser):
    props = {}
    required = []
    for action in parser._actions:
        if action.dest == "help":
            continue
        kind = "string"
        if isinstance(action, argparse._StoreTrueAction):
            kind = "boolean"
        elif action.type is float:
            kind = "number"
        elif action.type is int or getattr(action.type, "__name__", "") == "positive":
            kind = "integer"
        item = {"type": kind}
        if action.type is Path or (name, action.dest) in {
            ("merge", "read"),
            ("merge", "sample"),
            ("manifest", "run"),
            ("manifest", "study"),
            ("tree", "tree"),
            ("tree", "keep"),
            ("embed", "model"),
            ("embed", "table"),
        }:
            item["format"] = "path"
        if kind == "integer":
            item["minimum"] = 0 if action.dest == "matched_runs" else 1
        if action.choices:
            item["enum"] = list(action.choices)
        if action.nargs in ("*", "+"):
            item = {"type": "array", "items": item, "minItems": int(action.nargs == "+")}
        if action.help:
            item["description"] = action.help
        if action.required and action.nargs != "*":
            required.append(action.dest)
        elif action.default is not None:
            item["default"] = action.default
        props[action.dest] = item
    return {
        "name": name,
        "description": parser.description,
        "inputSchema": {
            "type": "object",
            "properties": props,
            "required": required,
            "additionalProperties": False,
        },
        "network": name
        in (
            "catalog",
            "runs",
            "pubmed",
            "mgnify",
            "mgrast",
            "kegg",
            "search",
            "discover",
            "get",
            "geo",
            "download",
            "hmp",
        ),
        "writes": "output" in props,
        "external": name
        in ("pipeline", "replay", "analyze","sensitivity", "hmp", "qc", "kmers", "profile", "counts-16s"),
    }


def catalog(root, name=None):
    options = commands(root)
    if name and name not in options:
        raise UsageError("Unknown tool. Run biowzrd schema for the supported commands.")
    return {
        "schema_version": 1,
        "version": __version__,
        "tools": [definition(k, v) for k, v in options.items() if not name or name == k],
    }


def validate(value, spec, key):
    kind = spec["type"]
    if kind == "array":
        if not isinstance(value, list) or len(value) < spec["minItems"]:
            raise UsageError(f"Expected an array for {key}")
        return [validate(v, spec["items"], key) for v in value]
    ok = {
        "boolean": type(value) is bool,
        "integer": type(value) is int,
        "number": type(value) in (int, float),
        "string": isinstance(value, str),
    }[kind]
    if not ok or ("enum" in spec and value not in spec["enum"]):
        raise UsageError(f"Invalid {key}. Expected {kind} within the documented choices.")
    if kind == "integer" and value < spec["minimum"]:
        raise UsageError(f"{key} must be positive")
    if kind == "number" and (abs(value) > sys.float_info.max or not math.isfinite(value)):
        raise UsageError(f"{key} must be finite")
    if kind == "string" and (not value.strip() or "\0" in value):
        raise UsageError(f"Expected a nonempty {key}")
    return value


def prepare(root, spec, allow_transfer=False):
    if not isinstance(spec, dict) or set(spec) != {"command", "arguments"}:
        raise UsageError("Each request needs exactly command and arguments")
    name, values = spec["command"], spec["arguments"]
    options = commands(root)
    if not isinstance(name, str) or name not in options or not isinstance(values, dict):
        raise UsageError("Unknown tool or invalid arguments object")
    parser = options[name]
    schema = definition(name, parser)["inputSchema"]
    if values.keys() - schema["properties"].keys() or set(schema["required"]) - values.keys():
        raise UsageError(f"Missing or unexpected arguments for {name}. See biowzrd schema {name}")
    if values.get("execute") and not allow_transfer:
        raise UsageError("A transfer requires an explicit --allow-transfer from the caller")
    fields = {}
    for action in parser._actions:
        key = action.dest
        if key == "help":
            continue
        if key not in values:
            fields[key] = [] if action.nargs == "*" else action.default
            continue
        val = validate(values[key], schema["properties"][key], key)
        if action.type is Path:
            val = [Path(x) for x in val] if isinstance(val, list) else Path(val)
        fields[key] = val
    return argparse.Namespace(command=name, **fields)


def unique_fields(fields):
    record = dict(fields)
    if len(record) != len(fields):
        raise UsageError("Duplicate JSON property")
    return record


def load_jobs(path, root, allow_transfer):
    if path == "-":
        raw = sys.stdin.buffer.read(1024 * 1024 + 1)
    else:
        with Path(path).open("rb") as f:
            raw = f.read(1024 * 1024 + 1)
    if len(raw) > 1024 * 1024:
        raise UsageError("Request exceeds 1 MiB")
    try:
        data = json.loads(raw.decode("utf-8-sig"), object_pairs_hook=unique_fields)
    except (UnicodeError, json.JSONDecodeError, RecursionError) as e:
        raise UsageError("Invalid UTF-8 JSON request") from e
    jobs = data if isinstance(data, list) else [data]
    if not 1 <= len(jobs) <= 100:
        raise UsageError("Supply between 1 and 100 requests")
    return [prepare(root, item, allow_transfer) for item in jobs]
