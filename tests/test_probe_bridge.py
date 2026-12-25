import json

from biowzrd import automation, cli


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
