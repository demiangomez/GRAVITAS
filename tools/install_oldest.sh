#!/usr/bin/env bash
# Makes the environment ENV with GRAVITAS and the lowest version of each package that pyproject.toml accepts (x>=1.2 -> x==1.2).
# Use, from the root of the repository: tools/install_oldest.sh ENV
set -eu
uv venv -q --python 3.11 "$1"
uv build --wheel -q -o "$1/wheel"
uv run --no-project --python "$1" python - > "$1/oldest.txt" <<'END'
import tomllib

project = tomllib.load(open("pyproject.toml", "rb"))["project"]
print(*(name.replace(">=", "==") for name in project["dependencies"]), sep="\n")
print(*(name for name in project["optional-dependencies"]["test"] if not name.startswith("mat-io")), sep="\n")
END
uv pip install -q --python "$1" "$(ls "$1"/wheel/*.whl)" -r "$1/oldest.txt"
uv pip list --python "$1"
