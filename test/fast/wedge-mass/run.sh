#!/usr/bin/env bash
#===============================================================================
#  Fast test: no mass crosses the side faces of an axisymmetric wedge.
#===============================================================================
set -euo pipefail
cd "$(dirname "$0")"
exec python3 -B run.py
