#!/usr/bin/env bash
set -euo pipefail

if [[ "${1:-}" != "--execute" || "$#" -lt 2 ]]; then
  echo "Usage: $0 --execute FILE [FILE ...]" >&2
  echo "Creates ZIP copies with Git LFS, commits them and pushes the current branch to origin." >&2
  exit 2
fi
shift
for command in git git-lfs zip; do
  command -v "$command" >/dev/null || { echo "Missing $command" >&2; exit 1; }
done
[[ "$(git rev-parse --show-toplevel)" == "$PWD" ]] || { echo "Run from the repository root" >&2; exit 1; }
branch=$(git symbolic-ref --short HEAD)
git remote get-url origin >/dev/null
git diff --cached --quiet || { echo "Commit staged changes separately first" >&2; exit 1; }
git diff --quiet -- .gitattributes || { echo "Review .gitattributes first" >&2; exit 1; }
for path in "$@"; do
  [[ -f "$path" && ! -L "$path" && "$path" != /* && "/$path/" != */../* && "$path" != .git/* ]] || exit 1
  [[ ! -e "$path.zip" && ! -L "$path.zip" ]] || { echo "$path.zip already exists" >&2; exit 1; }
done
git lfs track "*.zip"
git add -- .gitattributes
for path in "$@"; do
  zip -q "./$path.zip" "./$path"
  git add -- "$path.zip"
done
git diff --cached --stat
read -r -p "Commit message (empty cancels): " message
[[ -n "$message" ]] || exit 1
git commit -m "$message"
git push origin "HEAD:refs/heads/$branch"
