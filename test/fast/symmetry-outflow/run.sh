#!/usr/bin/env bash
#===============================================================================
#  Fast test: drops moving onto a symmetry face stay; a dispersed-phase wall lets them go.
#===============================================================================
set -euo pipefail
cd "$(dirname "$0")"
exec python3 -B run.py
