#!/usr/bin/env bash
# Tests one commit as GitHub does, before it is pushed: only the files of the commit, the package built and installed
# in a new environment, the tests in a folder without the source code, and a short run of the robot of the windows.
# Use: tools/check_before_push.sh [COMMIT] [PYTHON]     (default: HEAD 3.11, the oldest version that GitHub tests)
# It does not test Linux or Windows; GitHub does.
set -eu
commit="$(git rev-parse --verify "${1:-HEAD}^{commit}")"
folder="$(mktemp -d "${TMPDIR:-/tmp}/gravitas_push.XXXXXX")"
trap 'rm -rf "$folder"' EXIT
stopped() { echo "PUSH CHECK FAIL $1 (commit ${commit:0:7}): nothing was pushed"; exit 1; }
root="$(git rev-parse --show-toplevel)"
unset GIT_DIR GIT_WORK_TREE GIT_INDEX_FILE PYTHONPATH
git clone -q --no-checkout "$root" "$folder/copy"  # with its tags: they give the version
git -C "$folder/copy" checkout -q "$commit"
export QT_QPA_PLATFORM=offscreen
cd "$folder/copy"
{ uv build --wheel -q && uv venv -q --python "${2:-3.11}" clean \
    && uv pip install -q --python clean "$(ls dist/*.whl)[test]"; } || stopped "the package cannot be built or installed"
tests=tools/test_installed_package.sh
[ -f "$tests" ] || stopped "$tests is not in the commit"
bash "$tests" clean > tests.log 2>&1 || { grep -E "^(E  |FAILED|ERROR)|failed|error" tests.log | head -40; stopped "tests"; }
tail -1 tests.log
ROBOT_INSTALLED=1 uv run --no-project --python clean python -u tools/robot_of_the_windows.py robot_output --actions 1000 \
    --seed 1 --slow 4 > robot.log 2>&1 || { tail -20 robot.log; stopped "robot of the windows"; }
echo "PUSH CHECK PASS (commit ${commit:0:7})"
