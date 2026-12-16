#!/usr/bin/env bash
# The file is written by renaming a temporary one, so that a parallel build (make -j, where this script may run
# twice at the same time) never compiles a half-written src/version.h.
set -e
tmp="src/version.h.$$"
trap 'rm -f "$tmp"' EXIT
cat <(echo "#define VERSION \"") <(git describe --abbrev=4 --dirty --always --tags 2> /dev/null || cat src/version) <(echo \") | tr -d '\n' > "$tmp"
mv -f "$tmp" src/version.h
