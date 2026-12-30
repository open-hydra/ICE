#!/usr/bin/env bash
#===============================================================================
#  Fast test: a full disk, what is lost and when the run stops.
#===============================================================================
set -euo pipefail
cd "$(dirname "$0")"
exec python3 -B run.py
