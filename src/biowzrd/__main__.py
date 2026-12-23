import os
import sys
from pathlib import Path

from biowzrd.cli import entrypoint

if __name__ == "__main__":
    if getattr(sys, "frozen", False) and sys.platform.startswith("linux"):
        for bundle in (
            "/etc/ssl/certs/ca-certificates.crt",
            "/etc/pki/tls/certs/ca-bundle.crt",
        ):
            if Path(bundle).is_file():
                os.environ.setdefault("SSL_CERT_FILE", bundle)
                break
    entrypoint()
