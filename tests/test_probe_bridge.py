import json
from importlib.resources import files

import pytest

from biowzrd import automation, cli, tools


def test_standalone_commands(monkeypatch, capsys):
    monkeypatch.setattr(cli, "probe_available", lambda: False)
    tools = {x["name"] for x in automation.catalog(cli.parser())["tools"]}
    assert {"get", "quality", "compare"} <= tools
    assert not tools.intersection(cli.PROBE_COMMANDS)
    for command in cli.PROBE_COMMANDS:
        assert cli.main(["--json", command, "--help-me"]) == 2
        error = json.loads(capsys.readouterr().out)["error"]
        assert "maxwellkonnaris/PROBE" in error["message"]


def test_probe_commands_when_installed():
    names = set(automation.commands(cli.parser()))
    assert set(cli.PROBE_COMMANDS).intersection(names) == (
        set(cli.PROBE_COMMANDS) if cli.probe_available() else set()
    )


def test_probe_registration_and_handoff(tmp_path, monkeypatch):
    import sys
    from types import SimpleNamespace

    def register(cmd):
        for name in cli.PROBE_COMMANDS:
            cmd(name, "PROBE bridge fixture")

    bridge = SimpleNamespace(
        register=register, dispatch=lambda args: {"from_probe": args.command}
    )
    monkeypatch.setitem(sys.modules, "probe_sequencing.cli", bridge)
    monkeypatch.setattr(cli, "probe_available", lambda: True)
    for name in cli.PROBE_COMMANDS:
        args = cli.parser().parse_args([name])
        assert cli.run_one(args) == (0, {"from_probe": name})


@pytest.mark.parametrize("version", ["0.1.0.dev2", "0.0.99", "unknown", "0.1.0rc1", "0.2.0", "1.0.0"])
def test_incompatible_probe_keeps_core_usable(version, monkeypatch, capsys):
    monkeypatch.setattr(cli, "probe_version", lambda: version)
    names = set(automation.commands(cli.parser()))
    assert "quality" in names and not names.intersection(cli.PROBE_COMMANDS)
    assert cli.main(["--json", "sensitivity"]) == 2
    message = json.loads(capsys.readouterr().out)["error"]["message"]
    assert version in message and "refs/tags/v0.1.0.zip" in message


@pytest.mark.parametrize("version", ["0.1.0", "0.1.10"])
def test_compatible_probe_versions(version, monkeypatch):
    monkeypatch.setattr(cli, "probe_version", lambda: version)
    assert cli.probe_available()


def test_shared_adapters_match_pinned_probe():
    if cli.probe_version() != cli.PROBE_TAG[1:]:
        pytest.skip("Install the pinned PROBE release for adapter parity")
    for name in ("run_dada2.R", "aldex_bridge.R", "aldex.py"):
        source = files("probe_sequencing").joinpath(name)
        copy = tools.asset(name) if name == "run_dada2.R" else files("biowzrd").joinpath(name)
        assert copy.read_bytes() == source.read_bytes(), name
