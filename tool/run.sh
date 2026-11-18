#!/usr/bin/env bash
set -euo pipefail
here=$(cd -- "$(dirname -- "$0")" && pwd)
if [[ ! -x "$here/rillcall" ]]; then
    "$here/build.sh"
fi
exec "$here/rillcall" "$@"
