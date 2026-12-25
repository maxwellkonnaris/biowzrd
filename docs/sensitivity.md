# Preprocessing sensitivity is now in PROBE

[Read the methods, input formats and walkthrough](https://github.com/maxwellkonnaris/PROBE/blob/v0.1.0/docs/sensitivity.md) or [open the soil example](https://github.com/maxwellkonnaris/PROBE/blob/v0.1.0/docs/atacama.ipynb).

Install PROBE in the same Python environment as Biowzrd to keep using `biowzrd sensitivity`, `biowzrd design` and `biowzrd benchmark`. Alternatively, run the corresponding `probe` commands independently.

~~~sh
python -m pip install https://github.com/maxwellkonnaris/PROBE/archive/refs/tags/v0.1.0.zip
probe demo -o example
probe verify example
~~~

Existing standalone HTML reports remain readable. Use the original build to replay older runs because the lock checks the exact code fingerprint. New sensitivity runs are owned by PROBE and can be replayed through either installed command.

## Maintaining shared adapters

PROBE maintains `run_dada2.R`, `aldex_bridge.R` and `aldex.py` under `src/probe_sequencing/`. Change them there first. When updating the pinned release, copy the DADA2 script into `microbiomecounts/` and the two ALDEx3 adapters into `src/biowzrd/`. Install the tagged PROBE build and run `python -m pytest tests/test_probe_bridge.py` to check them. Both packages can run their own adapters independently.
