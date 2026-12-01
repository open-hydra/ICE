#!/usr/bin/env bash
#===============================================================================
#  Fast test: the acceleration length delta of the 401 and 403 inlet records.
#===============================================================================
set -euo pipefail
cd "$(dirname "$0")"
exec python3 -B run.py
