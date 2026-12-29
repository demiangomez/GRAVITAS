#!/usr/bin/env bash
# The tests of GitHub: in a folder without the source code, with the package installed in the environment ENV (a folder of this one).
# Use, from the root of the repository: tools/test_installed_package.sh ENV
# The workflow of GitHub and the control before a push run this same file, so that both do the same.
set -eu
rm -rf away && mkdir away && cp -R tests docs tools CITATION.cff README.md CHANGELOG.md pyproject.toml away/ && cd away
uv run --no-project --python "../$1" python -m pytest -q tests -W ignore -o faulthandler_timeout=300 -o faulthandler_exit_on_timeout=true
