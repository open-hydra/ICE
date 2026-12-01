#!/usr/bin/env bash
#===============================================================================
#  Fast test, end to end: 411 / 413 against the 401 / 403 whose kV is the oracle's speed ratio.
#===============================================================================
set -euo pipefail
cd "$(dirname "$0")"
exec python3 -B run.py
