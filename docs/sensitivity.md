# Preprocessing sensitivity is now in PROBE

[Read the methods, input formats and walkthrough](https://github.com/maxwellkonnaris/PROBE/blob/main/docs/sensitivity.md) or [open the soil example](https://github.com/maxwellkonnaris/PROBE/blob/main/docs/atacama.ipynb).

Install PROBE in the same Python environment as Biowzrd to keep using `biowzrd sensitivity`, `biowzrd design` and `biowzrd benchmark`. Alternatively, run the corresponding `probe` commands independently.

~~~sh
python -m pip install https://github.com/maxwellkonnaris/PROBE/archive/refs/heads/main.zip
probe demo -o example
probe verify example
~~~

Existing standalone HTML reports remain readable. Use the original build to replay older runs because the lock checks the exact code fingerprint. New sensitivity runs are owned by PROBE and can be replayed through either installed command.
