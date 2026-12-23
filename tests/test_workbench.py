import http.client
import json
import threading
import time

import pytest

from biowzrd import workbench


@pytest.mark.parametrize(
    "value", ["../other", "data/../other", "/outside", ".git/config", "x:y", "visible/.private"]
)
def test_workspace_paths(tmp_path, value):
    with pytest.raises(ValueError):
        workbench.local(tmp_path, value)


def test_link_and_nested_path(tmp_path):
    (tmp_path / "batch.csv").write_text("Sample,Path\nA,../outside.csv\n")
    with pytest.raises(ValueError):
        workbench.prepare(
            tmp_path, dict(command="combine", arguments=dict(manifest="batch.csv", output="result.tsv"))
        )
    with pytest.raises(ValueError):
        workbench.prepare(
            tmp_path,
            dict(command="tree", arguments=dict(tree="tree", keep="../private", output="result.tree")),
        )
    with pytest.raises(ValueError):
        workbench.prepare(
            tmp_path, dict(command="tokenize", arguments=dict(files=["ok", "../bad"], output="model"))
        )
    try:
        (tmp_path / "link").symlink_to(tmp_path.parent, target_is_directory=True)
    except OSError:
        pytest.skip("Symbolic links unavailable")
    with pytest.raises(ValueError):
        workbench.local(tmp_path, "link/a.csv")


def test_real_server(tmp_path):
    with workbench.make_server(tmp_path) as server:
        thread = threading.Thread(target=server.serve_forever, daemon=True)
        thread.start()

        def request(path, data=None, **extra):
            conn = http.client.HTTPConnection(*server.server_address, timeout=10)
            headers = {"X-Biowzrd": server.session.token, "Content-Type": "application/json", **extra}
            conn.request(
                "GET" if data is None else "POST",
                path,
                body=json.dumps(data) if data is not None else None,
                headers=headers,
            )
            response = conn.getresponse()
            content = response.read()
            conn.close()
            return response.status, content

        try:
            assert b"Study analysis" in request("/")[1]
            assert request("/api/catalog", **{"X-Biowzrd": "bad"})[0] == 403
            assert request("/api/catalog", Host="unrelated.invalid")[0] == 403
            assert request("/api/catalog", Origin="https://unrelated.invalid")[0] == 403
            assert request("/api/files?folder=..")[0] == 400
            catalog = json.loads(request("/api/catalog")[1])
            assert len(catalog["tools"]) >= 37
            assert request("/api/run", {"unexpected": 1})[0] == 400
            status, raw = request(
                "/api/run",
                dict(request=dict(command="analyze", arguments=dict(demo=True, output="study"))),
            )
            assert status == 202
            job_id = json.loads(raw)["id"]
            for _ in range(200):
                job = json.loads(request("/api/jobs")[1])[0]
                if job["state"] != "running":
                    break
                time.sleep(0.05)
            assert job["state"] == "complete", job
            uri = "/api/export?id=" + job_id + "&name="
            assert request(uri + "report.html")[1] == (tmp_path / "study/report.html").read_bytes()
            assert request(uri + "../file")[0] == 400
        finally:
            server.shutdown()
            thread.join(timeout=5)
