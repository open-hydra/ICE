#!/usr/bin/env bash
#===============================================================================
#  Fast test: a 3-D periodic sector (200 on both k faces).
#===============================================================================
set -euo pipefail
cd "$(dirname "$0")"
exec python3 -B run.py
