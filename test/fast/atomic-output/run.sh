#!/usr/bin/env bash
#===============================================================================
#  Fast test: an output replaces the previous file only when it is complete
#  ([ICE-IO] atomic-output).
#===============================================================================
set -euo pipefail
cd "$(dirname "$0")"
exec python3 -B run.py
