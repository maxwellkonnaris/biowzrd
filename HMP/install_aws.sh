#!/usr/bin/env bash
set -euo pipefail
if command -v aws >/dev/null; then
  aws --version
  exit 0
fi
echo 'Install AWS CLI for your platform from https://docs.aws.amazon.com/cli/latest/userguide/getting-started-install.html and run this check again.' >&2
exit 1
