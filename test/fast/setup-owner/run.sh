#!/usr/bin/env bash
#===============================================================================
#  Fast test: a host program's partition through ICE%setup (owner). Needs an
#  MPI build.
#
#  The driver test/unit/setup_owner.f90 (ICE_SETUP_OWNER_BIN) sets up the
#  four-block case Doisneau/IG-split4 on 2 ranks with the map ICE_TEST_OWNER,
#  checks that the map reached both partitions (C1-C4, see the driver) and
#  makes the run. ICE's own partition of the case on 2 ranks is 0 1 0 1; the
#  map 1 0 1 0 moves every block. Legs:
#    map   one thread per rank: the checks pass, and the field is that of
#          ICE's own run on one rank, byte for byte;
#    tg    two threads per rank and ICE_THREAD_GROUPS=2: each rank's two
#          blocks belong to two thread groups, whose cell loops take the blocks
#          of the first partition; the same field;
#    size  the map 1 0 1 (three entries for four blocks): every rank stops,
#          with the message of the refusal;
#    range the map 1 0 1 2 on 2 ranks: every rank stops, with the message.
#===============================================================================
set -euo pipefail

HERE=$(cd "$(dirname "$0")" && pwd)
ROOT=$(cd "$HERE/../../.." && pwd)
source "$HERE/../common.sh"

DRV=${ICE_SETUP_OWNER_BIN:?set by CTest: the driver built from test/unit/setup_owner.f90}
WORK=$HERE/work
ice_fast_prepare "$WORK" Doisneau/IG-split4 "${ICE_FAST_ITER:-200}" ref map tg size range

fail() { echo "[fast] FAIL: $*"; exit 1; }

# owner_run <dir> <threads> <map> [VAR=value...]: the driver on 2 ranks
owner_run() {
  local dir=$1 threads=$2 map=$3; shift 3
  (
    cd "$dir"
    ulimit -s unlimited || true
    export OMP_NUM_THREADS=$threads ICE_TEST_OWNER="$map" "$@"
    mpirun -np 2 "$DRV" > log 2> err
  )
}

# ICE's own partition, one rank, one thread: the reference field
ice_fast_run "$WORK/runref" 1 1

owner_run "$WORK/runmap" 1 "1 0 1 0" || fail "map: the driver stopped (see $WORK/runmap/log)"
owner_run "$WORK/runtg" 2 "1 0 1 0" ICE_THREAD_GROUPS=2 || fail "tg: the driver stopped (see $WORK/runtg/log)"
for leg in map tg; do
  grep -q "\[setup-owner\] MPI ranks = 2" "$WORK/run$leg/log" || fail "$leg: not 2 MPI ranks -- is $DRV the MPI build?"
  grep -q "\[setup-owner\] PASS: C1-C4" "$WORK/run$leg/log" || fail "$leg: the checks of the map (see $WORK/run$leg/log)"
  ice_fast_compare "$WORK/runref" "$WORK/run$leg" "ICE's partition on 1 rank" "the map 1 0 1 0 on 2 ranks ($leg)"
done

if owner_run "$WORK/runsize" 1 "1 0 1"; then fail "size: a map of 3 entries for 4 blocks was accepted"; fi
grep -q "partition_blocks: the owner map has 3 entries for 4 blocks" "$WORK/runsize/log" || \
  fail "size: no refusal message (see $WORK/runsize/log)"
if owner_run "$WORK/runrange" 1 "1 0 1 2"; then fail "range: a map naming rank 2 on 2 ranks was accepted"; fi
grep -q "partition_blocks: the owner map gives block 4 to rank 2, outside 0 to 1" "$WORK/runrange/log" || \
  fail "range: no refusal message (see $WORK/runrange/log)"

echo "[fast] PASS: the map reaches both partitions, gives ICE's field, and a bad map stops every rank"
