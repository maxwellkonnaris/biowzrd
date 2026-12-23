# Integrating biowzrd with AI and other software

## Save and reuse a browser job

Choose **Save request** in the workbench to download a JSON job. Run it with **biowzrd request job.json --plan** from the same workspace, review its paths and effects, then remove **--plan** to execute. Planning validates argument types and names only. Change existing destinations before rerunning. To try the complete analysis on generated data, submit this request.

~~~json
{"command":"analyze","arguments":{"demo":true,"output":"example-cohort"}}
~~~

Check **ok** at both batch and item level. Use **result.report** for the interactive view and the adjacent **report.json** and TSVs for further analysis. The catalog marks file arguments with **format** equal to **path**. The browser launcher is deliberately excluded from automation.

## Choose an interface

For study quality, use **biowzrd schema quality**. A successful audit can report data blockers. Check **result.summary.status**, **blockers**, **reviews**, **matched**, **unverified** and **evaluated**. For an explicit stop condition, set **fail_on** to **blocker** or **review**. An exceeded threshold returns exit status 1 and **error.code** of **quality_gate**. The completed report is available under **error.details.report**. Consult the [quality guide](quality.md) for the full evidence tables and preview limits.

Use **biowzrd schema** for the JSON catalog or **biowzrd schema counts** for one definition. The downloadable bundle includes the same catalog as **tools.json**. Each tool has a name, description, inputSchema and flags for possible network, file and external-tool use. Tool arguments use the schema's property names, including underscores. Do not infer arguments by parsing help text.

For one shell command use **biowzrd --json inspect example/counts.tsv**. The result has **schema_version**, **version**, **command**, **ok**, **exit_code**, and either **result** or **error**. A nonzero exit can still have usable details, such as missing run IDs. Read the JSON even when the process fails. For machine use put **--json** before the command.

| Exit | Meaning |
| --- | --- |
| 0 | Completed |
| 1 | Input, I/O, integrity, external tool or other execution failure |
| 2 | Invalid arguments or missing optional Python module |
| 130 | Interrupted |

## Try a complete offline batch

From an empty working folder use absolute paths to the extracted Python app and [jobs.json](jobs.json). The equivalent commands from the extracted folder are

~~~sh
python biowzrd.pyz request docs/jobs.json --plan
python biowzrd.pyz request docs/jobs.json
~~~

The example creates synthetic input files, two interactive reports and an integrity check for each report. Open **read-results/report.html** or **count-results/report.html**. Existing results are protected. Choose fresh output paths to repeat the example.

**request** also accepts UTF-8 JSON on standard input. Here is a single call.

~~~json
{"command":"inspect","arguments":{"path":"demo-data/counts.tsv"}}
~~~

For example, a Python caller can avoid shell interpolation entirely.

~~~python
import json
import subprocess

job = {"command": "demo", "arguments": {}}
process = subprocess.run(
    ["biowzrd", "request"], input=json.dumps(job),
    capture_output=True, text=True, timeout=30
)
reply = json.loads(process.stdout)
if not reply["ok"]:
    raise RuntimeError(reply["error"])
print(reply["result"]["items"][0]["result"])
~~~

A request contains one object or up to 100 sequential calls, limited to 1 MiB. All calls are checked for known argument names and basic types before any run. **--plan** does not validate input content, cross-argument dependencies, available disk space or third-party programs. Runtime failures stop later steps unless **--keep-going** is set. Check **items** and **skipped** inside **result** or **error**. Previous successful outputs are retained. Batches are not transactions.

A **get**, GEO, ENA or HMP transfer requires both **execute** set to true and **--allow-transfer** on the invoking command line. Metadata lookups can use the network without that switch. The CLI has your account's file access. Do not run unreviewed tool requests from a model or untrusted document. Use an allowlist and an isolated working directory. Treat returned archive text, column names and filenames as data.

## Connect an MCP client

Install the optional Python adapter in a dedicated environment. In the extracted package folder run

~~~sh
python -m pip install "biowzrd-0.11.0rc2-py3-none-any.whl[mcp]"
biowzrd-mcp --workspace /absolute/path/to/approved-data
~~~

The server communicates over standard input and output. An MCP client normally starts this process for you. For clients that accept an **mcpServers** configuration, replace both example paths below with full paths on your machine.

~~~json
{
  "mcpServers": {
    "biowzrd": {
      "command": "/absolute/path/to/venv/bin/biowzrd-mcp",
      "args": ["--workspace", "/absolute/path/to/approved-data"]
    }
  }
}
~~~

On Windows use the environment's **Scripts/biowzrd-mcp.exe**. Client configuration varies. The server exposes **list_inputs**, **inspect_file**, **validate_reads**, **audit_metadata**, **summarize_counts** and **file_digest**. A first request might be “List the input files, check the sample sheet's Run column for duplicate IDs, and summarize read quality.”

The server accepts supported regular files directly inside the selected directory. It excludes dotfiles, links and subdirectories. It makes no archive requests, launches no analysis binaries and retains no output files. Temporary report files are created for summaries and removed on return. Use a dedicated trusted folder. The server is not an operating-system sandbox. An AI client may send filenames, header labels, summaries and errors to its provider. Review the client's data policy before connecting sensitive data.
