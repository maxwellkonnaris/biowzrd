"""Single-user, loopback-only browser front end to the typed command catalog."""

import json
import secrets
import threading
import webbrowser
from datetime import datetime, timedelta, timezone
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from importlib.resources import files
from pathlib import Path
from urllib.parse import parse_qs, urlsplit

from . import automation, cli, tables


def local(root, value):
    path = Path(value)
    if path.anchor or any(part.startswith(".") or ":" in part for part in path.parts):
        raise ValueError("Choose a visible relative path in the workspace")
    result = root
    for part in path.parts:
        result = result / part
        if result.is_symlink() or (
            result.exists()
            and not result.is_dir()
            and (not result.is_file() or result.stat().st_nlink > 1)
        ):
            raise ValueError("Linked or special files are not supported in the browser")
    if not result.resolve().is_relative_to(root):
        raise ValueError("Path outside workspace")
    return result


def prepare(root, spec, allow_transfer=False):
    parser = cli.parser()
    args = automation.prepare(parser, spec, allow_transfer)
    schema = automation.catalog(parser, args.command)["tools"][0]["inputSchema"]
    for key, field in schema["properties"].items():
        value = getattr(args, key)
        if value is None or field.get("items", field).get("format") != "path":
            continue

        def resolve(item):
            path = local(root, item)
            if key != "output" and path.is_dir():
                recursive = args.command in ("quality", "compare", "fastp-report", "embed", "profile","sensitivity","replay")
                for child in path.rglob("*") if recursive else path.iterdir():
                    if (
                        child.is_symlink()
                        or (not child.is_dir() and (not child.is_file() or child.stat().st_nlink > 1))
                        or not child.resolve().is_relative_to(root)
                    ):
                        raise ValueError("Choose an input directory without linked files")
            return path

        setattr(args, key, [resolve(v) for v in value] if isinstance(value, list) else resolve(value))
    if args.command in ("combine", "counts-16s"):
        source, column = (args.manifest, "Path") if args.command == "combine" else (args.input, "Fastq1")
        for item in tables.rows(source, [column]):
            path = source.parent / item[column]
            local(root, path.relative_to(root))
            if args.command == "counts-16s" and item.get("Fastq2"):
                local(root,(source.parent/item["Fastq2"]).relative_to(root))
    return args


class Session:
    def __init__(self, root):
        self.root = root
        self.token = secrets.token_urlsafe(32)
        self.lock = threading.Lock()
        self.jobs = []
        self.exports = {}

    def automatic(self):
        marker = local(self.root, "biowzrd-weekly-checks.txt")
        if not marker.exists():
            return False
        if (
            not marker.is_file()
            or marker.stat().st_size > 4
            or marker.read_bytes() not in (b"yes", b"no")
        ):
            raise ValueError("Unexpected weekly check settings file")
        return marker.read_bytes() == b"yes"

    def set_automatic(self, value):
        if type(value) is not bool:
            raise ValueError("Expected a boolean setting")
        with self.lock:
            self.automatic()
            path = local(self.root, "biowzrd-weekly-checks.txt")
            if path.exists():
                path.write_bytes(b"yes" if value else b"no")
            else:
                with path.open("xb") as stream:
                    stream.write(b"yes" if value else b"no")
        return {"automatic": value}

    def last_check(self):
        directory = local(self.root, "release-checks")
        dates = []
        if directory.is_dir():
            for path in directory.iterdir():
                if path.is_symlink() or not path.is_dir() or not (path / "COMPLETE").is_file():
                    continue
                try:
                    stamp = datetime.strptime(path.name, "%Y%m%dT%H%M%S").replace(tzinfo=timezone.utc)
                except ValueError:
                    continue
                if stamp <= datetime.now(timezone.utc):
                    dates.append(stamp)
        return max(dates, default=None)

    def check_if_due(self):
        if self.automatic():
            last = self.last_check()
            now = datetime.now(timezone.utc)
            if last is None or now - last >= timedelta(days=7):
                return self.start(
                    {
                        "request": {
                            "command": "catalog",
                            "arguments": {
                                "online": True,
                                "output": "release-checks/" + now.strftime("%Y%m%dT%H%M%S"),
                            },
                        }
                    }
                )

    def start(self, body):
        if (
            not isinstance(body, dict)
            or set(body) - {"request", "allow_transfer"}
            or "request" not in body
        ):
            raise ValueError("Invalid job")
        with self.lock:
            if self.jobs and self.jobs[0]["state"] == "running":
                raise ValueError("A job is already running")
            spec = body["request"]
            if not isinstance(spec, dict) or not isinstance(spec.get("command"), str):
                raise ValueError("Expected a command")
            job = dict(id=secrets.token_hex(8), command=spec["command"], state="running", request=spec)
            self.jobs.insert(0, job)
            for old in self.jobs[20:]:
                self.exports.pop(old["id"], None)
            del self.jobs[20:]
            threading.Thread(
                target=self.run, args=(job, body.get("allow_transfer") is True), daemon=True
            ).start()
            return {"id": job["id"]}

    def run(self, job, allow):
        paths = {}
        try:
            args = prepare(self.root, job["request"], allow)
            code, data = cli.run_one(args)
            output = getattr(args, "output", None)
            if (not code or data.get("code") == "quality_gate") and output and not data.get("plan_only"):
                if args.command == "get":
                    if data["provider"] == "GEO" and not data["summary"].get("metadata_only"):
                        paths["data/report.json"] = output / "data" / "report.json"
                    output = output / "quality"
                paths_to_show = output.iterdir() if output.is_dir() else [output]
                if args.command in ("pipeline", "replay"):
                    paths_to_show = output.rglob("*")
                for path in paths_to_show:
                    if path.is_file() and not path.is_symlink() and path.name != "COMPLETE":
                        paths[path.relative_to(output).as_posix() if output.is_dir() else path.name] = (
                            path
                        )
            result = cli.envelope(args.command, code, data)
            json.dumps(result, allow_nan=False)
        except Exception as exc:
            result = cli.envelope(job["command"], 1, dict(code="job_failed", message=str(exc)))
        with self.lock:
            self.exports[job["id"]] = paths
            job.update(
                result=result, files=sorted(paths), state="complete" if result["ok"] else "failed"
            )


class Handler(BaseHTTPRequestHandler):
    def log_message(self, *args):
        pass

    def reply(self, value, status=200, html=False):
        data = value if html else json.dumps(value, allow_nan=False).encode()
        self.send_response(status)
        self.send_header(
            "Content-Type", ("text/html" if html else "application/json") + "; charset=utf-8"
        )
        self.send_header("Content-Length", str(len(data)))
        self.send_header("Cache-Control", "no-store")
        self.send_header("X-Content-Type-Options", "nosniff")
        self.send_header("Referrer-Policy", "no-referrer")
        self.send_header(
            "Content-Security-Policy",
            "default-src 'none'; script-src 'unsafe-inline'; style-src 'unsafe-inline'; connect-src 'self'; frame-src blob:; frame-ancestors 'none'; base-uri 'none'; form-action 'none'",
        )
        self.end_headers()
        self.wfile.write(data)

    def handle_request(self):
        session = self.server.session
        host = f"127.0.0.1:{self.server.server_port}"
        route = urlsplit(self.path)
        if (
            self.headers.get("Host") != host
            or self.headers.get("Origin", "http://" + host) != "http://" + host
        ):
            return self.reply({"error": "Local use only"}, 403)
        if self.command == "GET" and route.path == "/":
            return self.reply(files("biowzrd").joinpath("workbench.html").read_bytes(), html=True)
        if not secrets.compare_digest(
            self.headers.get("X-Biowzrd", "").encode(), session.token.encode()
        ):
            return self.reply({"error": "Open the session link printed by biowzrd."}, 403)
        params = parse_qs(route.query)
        if self.command == "POST":
            length = int(self.headers.get("Content-Length", "0"))
            if (
                route.path not in ("/api/run", "/api/preferences")
                or self.headers.get_content_type() != "application/json"
                or not 0 < length <= 1048576
            ):
                raise ValueError("Expected a JSON request up to 1 MiB")
            body = json.loads(self.rfile.read(length), object_pairs_hook=automation.unique_fields)
            json.dumps(body, allow_nan=False)
            if route.path == "/api/preferences":
                if not isinstance(body, dict) or set(body) != {"automatic"}:
                    raise ValueError("Invalid preference")
                return self.reply(session.set_automatic(body["automatic"]))
            return self.reply(session.start(body), 202)
        if route.path == "/api/catalog":
            last = session.last_check()
            return self.reply(
                dict(
                    automation.catalog(cli.parser()),
                    workspace=str(session.root),
                    automatic=session.automatic(),
                    last_check=last.isoformat() if last else None,
                )
            )
        if route.path == "/api/files":
            folder = local(session.root, params.get("folder", ["."])[0])
            entries = []
            for path in folder.iterdir():
                if (
                    path.name.startswith(".")
                    or path.is_symlink()
                    or not (path.is_file() or path.is_dir())
                ):
                    continue
                entries.append(dict(name=path.name, folder=path.is_dir()))
            entries.sort(key=lambda e: (not e["folder"], e["name"].lower()))
            return self.reply(dict(entries=entries))
        if route.path == "/api/jobs":
            with session.lock:
                jobs = [dict(j) for j in session.jobs]
            return self.reply(jobs)
        if route.path == "/api/export":
            with session.lock:
                path = session.exports[params["id"][0]][params["name"][0]]
            path = local(session.root, path.relative_to(session.root))
            with path.open("rb") as stream:
                self.send_response(200)
                self.send_header("Content-Type", "application/octet-stream")
                self.send_header("Content-Disposition", "attachment")
                self.send_header("Content-Length", str(path.stat().st_size))
                self.send_header("Cache-Control", "no-store")
                self.send_header("X-Content-Type-Options", "nosniff")
                self.end_headers()
                while chunk := stream.read(1024 * 1024):
                    self.wfile.write(chunk)
            return
        self.reply({"error": "Unknown route"}, 404)

    def do_GET(self):
        try:
            self.handle_request()
        except (BrokenPipeError, ConnectionResetError):
            return
        except (ValueError, OSError, KeyError, RecursionError, RuntimeError) as e:
            self.reply({"error": str(e)}, 400)

    do_POST = do_GET


def make_server(workspace, port=0):
    root = Path(workspace).resolve(strict=True)
    if not root.is_dir() or root == Path(root.anchor) or root == Path.home().resolve():
        raise ValueError("Choose a dedicated project folder with --workspace")
    if not 0 <= port <= 65535:
        raise ValueError("Port must be between 0 and 65535")
    server = ThreadingHTTPServer(("127.0.0.1", port), Handler)
    server.session = Session(root)
    return server


def serve(workspace, no_browser=False, port=0):
    with make_server(workspace, port) as server:
        url = f"http://127.0.0.1:{server.server_port}/#{server.session.token}"
        server.session.check_if_due()
        print(url, flush=True)
        if not no_browser:
            webbrowser.open(url)
        try:
            server.serve_forever()
        except KeyboardInterrupt:
            pass
    return {"status": "closed"}
