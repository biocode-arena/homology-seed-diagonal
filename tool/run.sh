#!/bin/sh
set -eu
BASE=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
if [ ! -x "$BASE/search" ]; then
  "$BASE/build.sh"
fi
exec "$BASE/search" "$1" "$2" "$3" "$4"
