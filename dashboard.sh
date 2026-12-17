#!/bin/bash
# Read-only web dashboard for qfit_pipeline runs: the state of every structure,
# failure reasons and logs, R-free, input fixes and assessment results, in a
# browser. It only reads files; it never starts, stops or changes anything.
#
# Usage: ./dashboard.sh [-p PORT] RUN_DIR_OR_FOLDER...
#   RUN_DIR_OR_FOLDER  a run directory, or a folder whose subfolders are runs
#   -p PORT            port to listen on (default: the first free one from 8700)
#
# It listens only on this machine (127.0.0.1) and prints a link with a secret
# token. On a cluster, run it on the login node (it only reads small text
# files) and open the link through the SSH tunnel command it prints.
# Needs python3 (3.7 or later); no other packages.
REPO=$(cd "$(dirname "$0")" && pwd)
command -v python3 >/dev/null 2>&1 || { echo "python3 not found." >&2; exit 1; }
exec python3 "${REPO}/gui/dashboard.py" "$@"
