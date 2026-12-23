"""One explicit differential-abundance backend. Neither code nor data is downloaded."""

import math
import os
import shutil
import subprocess
import sys
import tempfile
from collections import Counter
from importlib.resources import as_file, files
from pathlib import Path

from . import tables


def call(args, folder=None):
    exe = shutil.which("Rscript")
    if not exe:
        raise ImportError(
            "ALDEx3 requires Rscript on PATH. Activate your R environment and run biowzrd doctor."
        )
    env = os.environ.copy()
    if getattr(sys, "frozen", False):
        env["LD_LIBRARY_PATH"] = env.get("LD_LIBRARY_PATH_ORIG", "")
    with as_file(files("biowzrd").joinpath("aldex_bridge.R")) as bridge:
        proc = subprocess.run(
            [exe, "--vanilla", str(bridge.resolve()), *args],
            cwd=folder,
            env=env,
            capture_output=True,
            text=True,
            errors="replace",
            timeout=45 if folder is None else None,
        )
    if proc.returncode:
        if "Install ALDEx3" in proc.stderr:
            raise ImportError("ALDEx3 is unavailable in the active R library. No substitute was run.")
        raise ValueError("ALDEx3 failed. " + proc.stderr[-1500:])
    return proc


def runtime():
    fields = call(["version"]).stdout.strip().split("\t")
    if len(fields) != 3:
        raise ValueError("Unexpected ALDEx3 version output")
    return dict(zip(("R", "ALDEx3", "revision"), fields))


def compare(features, samples, data, lookup, case, control, pairs, draws, gamma, seed):
    if case == control or set(lookup.values()) != {case, control}:
        raise ValueError("The two observed groups must match --case and --control exactly")
    if min(Counter(lookup.values()).values()) < 2 or len(features) < 2:
        raise ValueError(
            "ALDEx3 requires at least two features and two biological samples per group here."
        )
    if not (2 <= draws <= 100000 and 1 <= seed <= 2147483647 and math.isfinite(gamma) and gamma >= 0):
        raise ValueError("Use 2–100000 draws, a positive 32-bit seed and finite nonnegative gamma.")
    subjects = {}
    if pairs is not None:
        by_group = Counter((pairs[s], lookup[s]) for s in samples)
        subjects = {p: i + 1 for i, p in enumerate(sorted(set(pairs.values())))}
        if not all(subjects) or not all(by_group[p, g] == 1 for p in subjects for g in (case, control)):
            raise ValueError(
                "Every pair must contain one case and one control with a nonempty subject ID."
            )
    ids = [f"S{i}" for i in range(len(samples))]
    design = "paired" if pairs is not None else "independent"
    with tempfile.TemporaryDirectory() as temp:
        root = Path(temp)
        tables.write_rows(
            root / "matrix.tsv",
            ({"id": f"F{i}", **dict(zip(ids, values))} for i, values in enumerate(data)),
        )
        tables.write_rows(
            root / "design.tsv",
            (
                dict(
                    id=k,
                    condition=int(lookup[s] == case),
                    subject=subjects[pairs[s]] if pairs is not None else 0,
                )
                for k, s in zip(ids, samples)
            ),
        )
        proc = call([str(seed), str(draws), str(gamma), design], root)
        details = dict(
            line.split("\t", 1)
            for line in (root / "runtime.tsv").read_text(encoding="utf8").splitlines()
        )
        results = []
        for i, row in enumerate(
            tables.rows(root / "result.tsv", ["id", "mean_log2_effect", "mean_hc3_se", "p", "p_adj_bh"])
        ):
            if i >= len(features) or row.pop("id") != f"F{i}":
                raise ValueError("Unexpected ALDEx3 output ordering")
            rec = {"feature": features[i]}
            for name, value in row.items():
                if not value:
                    rec[name] = ""
                    continue
                v = float(value)
                if not math.isfinite(v) or (name in ("p", "p_adj_bh") and not 0 <= v <= 1):
                    raise ValueError(f"Invalid ALDEx3 {name} value")
                rec[name] = v
            results.append(rec)
        if len(results) != len(features):
            raise ValueError("Incomplete ALDEx3 output")
    details.update(
        engine="ALDEx3",
        design=design,
        case=case,
        control=control,
        scale="clr.sm",
        gamma=gamma,
        draws=draws,
        seed=seed,
        test="t.HC3",
        adjustment="BH",
    )
    notes = [
        f"ALDEx3 estimates {case} minus {control} on a log2 scale using raw retained counts and clr.sm with gamma {gamma}. Descriptive CLR offsets do not enter this model.",
        "Mean log2 effect and mean HC3 standard error average across Monte Carlo draws. The latter is not a pooled interval. The two-sided p-values and BH-adjusted values are returned by ALDEx3. Blank entries are unavailable.",
        "The result depends on the scale model, design, feature filtering and Monte Carlo precision. Counts alone do not identify absolute abundance. Pairing includes a subject fixed effect. No other confounders are modeled.",
    ]
    if proc.stderr.strip():
        notes.append("R messages • " + proc.stderr.strip()[:1200])
    return results, details, notes
