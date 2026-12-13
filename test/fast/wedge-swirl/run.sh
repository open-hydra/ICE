#!/usr/bin/env bash
#===============================================================================
#  Fast test: the swirl on an axisymmetric wedge is integrated.
#===============================================================================
set -euo pipefail
cd "$(dirname "$0")"
exec python3 -B run.py
