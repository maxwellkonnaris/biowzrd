"""Compatibility entry point for checkouts predating PEP 517 packaging."""
if __name__ == "__main__":
    import sys
    from pathlib import Path
    import subprocess

    if len(sys.argv) > 1:
        raise SystemExit("Install with python -m pip install . (no chmod step required)")
    raise SystemExit(subprocess.call([sys.executable, "-m", "pip", "install", str(Path(__file__).resolve().parent)]))
