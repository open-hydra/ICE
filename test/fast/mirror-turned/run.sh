#!/usr/bin/env bash
#===============================================================================
#  Fast test: drops driven into a turned symmetry face (300) do not cross it.
#===============================================================================
set -euo pipefail
cd "$(dirname "$0")"
exec python3 -B run.py
