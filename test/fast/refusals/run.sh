#!/usr/bin/env bash
#===============================================================================
#  Fast test: a run that cannot proceed must stop with a NON-ZERO status.
#
#  Every case below is a copy of a shipped case with one thing broken, and each
#  must terminate with exit status != 0 and print the texts listed for it. The
#  first rows are refused while the input is read (a value outside its allowed
#  list, binary Tecplot in a build without TecIO, a required model left unset in
#  a coupled run, the heat name Chang, whose
#  formula is JAXA3, a property table that ORION cannot read or that is
#  malformed or contradicts the INI,
#  a Psat column an evaporation model cannot use, Lv, Mv and Cpv columns that do
#  not fit the Psat column or meet a latent heat or a molar mass, a constant that
#  a model needs and that neither input.ini nor the phase file gives, a constant
#  left in [ICE-Physics], a key given together with its alias, a phase file whose
#  materials, models or constants ICE cannot honour, a models file, a
#  mesh with flat cells, a cut-overlap mesh (boundary codes 105, 106 and the
#  cut file) with implicit residual smoothing, a connection face on it that is
#  not whole or outside its owner, every cut file that does not fit its mesh or
#  BC file,
#  a probe variable no solution file names);
#  the last one diverges at run time (a NaN source in one cell) and must be
#  caught after the update. A solver that reports success on
#  any of these would let a harness read a broken run as a pass.
#
#  The accept rows go the other way: the run must succeed and print the texts.
#  They cover the source of each constant (input.ini over the phase file and over
#  a column, with its warning; - left to the others; 0 as a value), the values
#  that must be read and reported, the models accepted in an uncoupled run,
#  the step bound of forward Euler with MUSCL (a warning above it, none below),
#  and the stored cut-overlap pairs, which must be read and solved at first and
#  at second order.
#===============================================================================
set -uo pipefail

HERE=$(cd "$(dirname "$0")" && pwd)
ROOT=$(cd "$HERE/../../.." && pwd)
ICE_BIN=${ICE_BIN:-$ROOT/bin/ICE}
export KMP_STACKSIZE=${KMP_STACKSIZE:-100M}

if [[ ! -x $ICE_BIN ]]; then
  echo "[fast] no ICE binary at $ICE_BIN -- build first"; exit 1
fi

WORK=$HERE/work${ICE_REFUSALS_MPI:+-ranks}
rm -rf "$WORK"; mkdir -p "$WORK"
fail=0

# accept <case> <label> <mutation> <text>[;<text>...]: the run must succeed and print the texts
accept() {
  local case=$1 label=$2 mutation=$3 texts=$4 dir rc ok t
  dir=$WORK/$(echo "$label" | tr -c 'A-Za-z0-9\n' '_')
  rm -rf "$dir"; mkdir -p "$dir"
  cp -rL "$ROOT/test/$case/INPUT" "$dir/"
  cp "$ROOT/test/$case/input.ini" "$dir/"
  ( cd "$dir" && eval "$mutation" ) || { echo "[fast] FAIL: $label (could not apply the mutation)"; fail=1; return; }
  ( cd "$dir" && mkdir -p OUTPUT && ulimit -s unlimited && OMP_NUM_THREADS=${ICE_FAST_THREADS:-1} \
    timeout 600 ${ICE_LAUNCH:-} "$ICE_BIN" > log 2>&1 ); rc=$?
  ok=1
  [[ $rc -eq 0 ]] || ok=0
  IFS=';' read -ra need <<< "$texts"
  for t in "${need[@]}"; do grep -qF -- "$t" "$dir/log" || ok=0; done
  if [[ $ok == 1 ]]; then
    echo "[fast] PASS: $label (exit $rc)"
  else
    echo "[fast] FAIL: $label (exit $rc); expected exit 0 and: $texts"
    tail -5 "$dir/log" | sed 's/^/        /'
    fail=1
  fi
}

# refuse <case> <label> <mutation> <text>[;<text>...]
refuse() {
  local case=$1 label=$2 mutation=$3 texts=$4 dir rc ok t
  dir=$WORK/$(echo "$label" | tr -c 'A-Za-z0-9\n' '_')
  rm -rf "$dir"; mkdir -p "$dir"
  cp -rL "$ROOT/test/$case/INPUT" "$dir/"
  cp "$ROOT/test/$case/input.ini" "$dir/"
  ( cd "$dir" && eval "$mutation" ) || { echo "[fast] FAIL: $label (could not apply the mutation)"; fail=1; return; }
  ( cd "$dir" && mkdir -p OUTPUT && ulimit -s unlimited && OMP_NUM_THREADS=${ICE_FAST_THREADS:-1} \
    timeout 600 ${ICE_LAUNCH:-} "$ICE_BIN" > log 2>&1 ); rc=$?
  ok=1
  [[ $rc -ne 0 ]] || ok=0
  IFS=';' read -ra need <<< "$texts"
  for t in "${need[@]}"; do grep ${MATCH:--qF} -- "$t" "$dir/log" || ok=0; done
  if [[ $ok == 1 ]]; then
    echo "[fast] PASS: $label (exit $rc)"
  else
    echo "[fast] FAIL: $label (exit $rc); expected a non-zero exit and: $texts"
    tail -5 "$dir/log" | sed 's/^/        /'
    fail=1
  fi
}

# refuse_lines: as refuse, each text a whole line of the output
refuse_lines() { MATCH=-qxF refuse "$@"; }

# put <section> <key = value>...: the keys into that section of input.ini, made when there is none
put() {
  python3 - "$@" <<'PY'
import sys
head, keys = '[%s]' % sys.argv[1], sys.argv[2:]
L = open('input.ini').read().split('\n')
if head not in L:
    L += ['', head]
at = L.index(head) + 1
open('input.ini', 'w').write('\n'.join(L[:at] + keys + L[at:]) + '\n')
PY
}
# line <key=value ...>: the constants on the one material line of the phase file
line() { printf 'condensed-dispersed phase\nA 1 %s\n' "$1" > INPUT/phase.txt; }

# ICE_REFUSALS_MPI=<n> (RefusalsMPI, registered with an MPI build only): only the rows that need ranks, ICE started on
# n ranks: a cut-overlap mesh on more than one rank stops at set-up
if [[ -n ${ICE_REFUSALS_MPI:-} ]]; then
  ICE_LAUNCH="mpirun -np $ICE_REFUSALS_MPI"
  refuse_lines Cut/MK-box "cut-overlap: $ICE_REFUSALS_MPI MPI ranks" ":" \
         "[ERROR] ICE: cut-overlap boundaries (105/106) run on one MPI rank, and this run has $ICE_REFUSALS_MPI ranks"
  exit $fail
fi

refuse Doisneau/MK "unknown flux limiter"        "sed -i 's/^flux-limiter .*/flux-limiter = Bogus/' input.ini" \
       "flux-limiter must be one of;superbee"
refuse Refuse/MK   "unknown drag model"          "sed -i 's/^drag .*/drag = Bogus/' input.ini" \
       "drag must be one of;Schiller-Naumann"
refuse Refuse/MK   "drag not set (coupled run)"  "sed -i '/^drag /d' input.ini" \
       "drag is not set;Schiller-Naumann"
refuse Refuse/MK   "heat not set (coupled run)"  "sed -i '/^heat-transfer /d' input.ini" \
       "heat-transfer is not set;Kavanau-Drake"
# An inlet that takes its speed from the gas (401, 403) in a run without one (Doisneau/MK is 0-way)
refuse Doisneau/MK "inlet 401 without a gas"     "sed -i 's/ 402\$/ 401/' INPUT/bc.txt" \
       "takes its speed from the gas"
refuse Doisneau/MK "inlet 403 without a gas"     "sed -i 's/ 402\$/ 403/' INPUT/bc.txt" \
       "takes its speed from the gas"
# Cut-overlap meshes (105, 106 and the cut file): the stored pairs of test/Cut (make_pairs.py) are read, checked and
# solved at first order and with MUSCL (minmod; the band's set-up line), implicit residual smoothing on them refused
# (smoothing switched on by a reading of input.ini during the run: test/fast/ini-error); a connection (101, 201) on a
# retired cell, on one side or on both, or
# on a face the cut file lists, refused (MK-periodic, G periodic, the cell (1, 1, 1) of G added as a retired cell, with
# or without the cell (15, 1, 1) across its periodic face, or as a cut cell whose face 1, the periodic face of record
# 1, is listed partly closed: the first check of the reader that the file meets; CutReaderUnit reads the same on files
# otherwise valid); a 106 record on a cell neither cut nor retired, and a family's copy of the BC file whose 105/106
# records are not family 1's, refused; one record of a chimera mesh recoded 105 or 106 (its payload that of a 102) is
# a file mixing the two overset couplings
accept Cut/MK-box  "cut-overlap mesh: read and solved" ":" \
       " Cut-overlap, INPUT/cut.txt: 172 cut cells, 72 groups, 80 retired cells, 858 pieces, 452 faces listed;Time of operation"
accept Cut/MK-thin "cut-overlap 2-D mesh: read and solved" ":" \
       " Cut-overlap, INPUT/cut.txt: 22 cut cells, 13 groups, 20 retired cells, 50 pieces, 84 faces listed;Time of operation"
accept Cut/MK-side "cut-overlap mesh with 106 faces: read and solved" ":" \
       " Cut-overlap, INPUT/cut.txt: 144 cut cells, 144 groups, 432 retired cells, 576 pieces, 456 faces listed;Time of operation"
accept Cut/MK-periodic "cut-overlap mesh, the cut block periodic: read and solved" ":" \
       " Cut-overlap, INPUT/cut.txt: 172 cut cells, 72 groups, 80 retired cells, 858 pieces, 452 faces listed;Time of operation"
MUSCL="sed -i 's/^space-reconstruction .*/space-reconstruction = MUSCL/' input.ini && sed -i '/^\\[ICE-Numerics\\]/a flux-limiter = minmod' input.ini"
accept Cut/MK-box "cut-overlap mesh: solved with MUSCL" "$MUSCL" \
       " Cut-overlap, second order: 652 band cells in 580 units, 14892 least-squares points, 4514 limiter points, 0 units at first order (no spread of points), 192 owner cells with pieces;Time of operation"
accept Cut/MK-thin "cut-overlap 2-D mesh: solved with MUSCL" "$MUSCL" \
       " Cut-overlap, second order: 71 band cells in 58 units, 458 least-squares points, 290 limiter points, 0 units at first order (no spread of points), 24 owner cells with pieces;Time of operation"
accept Cut/MK-side "cut-overlap mesh with 106 faces: solved with MUSCL" "$MUSCL" \
       " Cut-overlap, second order: 432 band cells in 288 units, 7628 least-squares points, 2736 limiter points, 0 units at first order (no spread of points), 225 owner cells with pieces;Time of operation"
accept Cut/MK-periodic "cut-overlap mesh, the cut block periodic: solved with MUSCL" "$MUSCL" \
       " Cut-overlap, second order: 652 band cells in 580 units, 14892 least-squares points, 4514 limiter points, 0 units at first order (no spread of points), 192 owner cells with pieces;Time of operation"
refuse_lines Cut/MK-box "cut-overlap: implicit residual smoothing" \
       "sed -i 's/^time-accurate .*/time-accurate = false/' input.ini && sed -i '/^\\[ICE-Numerics\\]/a irs = true' input.ini" \
       "[ERROR] ICE: [ICE-Numerics] irs = true on a mesh with cut-overlap boundaries (105/106) is not supported by this version: set irs = false"
# A periodic sector on a mesh with cut-overlap boundaries: MK-box with a third block, a sector of 2 x 2 x 2 cells apart
# from the pair, 200 on its k faces (test/Cut/sector.py)
refuse_lines Cut/MK-box "cut-overlap: a periodic sector on the mesh" "python3 -B $ROOT/test/Cut/sector.py ." \
       "[ERROR] ICE: block 3 is a periodic sector (200 on its k faces), and a periodic sector on a mesh with cut-overlap boundaries (105/106) is not supported by this version: run the sector without the cut, or the cut on a wedge or a planar mesh"
refuse_lines Cut/MK-periodic "cut-overlap: a connection on a retired cell" \
       "awk '/^CELLS/ {\$2 = \$2 + 1; print; print \"1 1 1 1 2 0 0.0 0.0 0.0 0.0\"; next} {print}' INPUT/cut.txt > c && mv c INPUT/cut.txt" \
       "[ERROR] ICE: INPUT/bc.txt record 1 (code 201) joins the retired cell (block 1, cell 1 1 1) to the cell (block 1, cell 15 1 1): the cut region of a cut block may not reach a connection or periodic face of that block in this version"
# two cells that no other connection reaches (G is periodic in i, j and k): records 66 and 210 join them, nothing else
refuse_lines Cut/MK-periodic "cut-overlap: a connection joining two retired cells" \
       "awk '/^CELLS/ {\$2 = \$2 + 2; print; print \"1 1 6 6 2 0 0.0 0.0 0.0 0.0\"; print \"1 15 6 6 2 0 0.0 0.0 0.0 0.0\"; next} {print}' INPUT/cut.txt > c && mv c INPUT/cut.txt" \
       "[ERROR] ICE: INPUT/bc.txt record 66 (code 201) joins the retired cells (block 1, cell 1 6 6) and (block 1, cell 15 6 6): the cut region of a cut block may not reach a connection or periodic face of that block in this version"
refuse_lines Cut/MK-periodic "cut-overlap: a connection face the cut file lists" \
       "awk '/^CELLS/ {\$2 = \$2 + 1; print; print \"1 1 1 1 1 0 5.787E-04 0.0 0.0 0.0\"; next} /^FACES/ {\$2 = \$2 + 1; print; print \"1 1 0 1 1 3.0E-03 0.0 0.0 0.0 0.0 0.0\"; next} {print}' INPUT/cut.txt > c && mv c INPUT/cut.txt" \
       "[ERROR] ICE: INPUT/bc.txt record 1 (code 201): face 1 of the cell (block 1, cell 1 1 1), which INPUT/cut.txt lists (FACES): a connection takes whole faces"
# MK-side's record 6, a symmetry face of an active cell of G, made a 106 with the donors of its first 106 (record 241)
refuse_lines Cut/MK-side "cut-overlap: a 106 record on an active cell" \
       "awk 'NR == FNR {if (FNR >= 242 && FNR <= 258) d = d \$0 \"\\n\"; next} FNR == 6 {print \"       1       1       6       1       1     106\"; printf \"%s\", d; next} {print}' INPUT/bc.txt INPUT/bc.txt > b && mv b INPUT/bc.txt" \
       "[ERROR] ICE: INPUT/bc.txt record 6 (code 106): its cell (block 1, cell 1 6 1) is neither cut nor retired: a face inside the owner is a face of a cut or a retired cell"
# MK-box with two families (test/Cut/families.py), family 2's copy of the BC file with a 300 at family 1's first 105
refuse_lines Cut/MK-box "cut-overlap: a family's copy without family 1's 105" "python3 -B $ROOT/test/Cut/families.py . 2 2:1009:300" \
       "[ERROR] ICE: INPUT/bc.txt record 2281, of family 2's copy, has code 300 where record 2017, of family 1's, has 105: every family's copy holds the cut-overlap records (105/106) of family 1's"
refuse_lines Doisneau/IG-chimera "chimera and cut-overlap records: 105" "sed -i '0,/ 102\$/s// 105/' INPUT/bc.txt" \
       "[ERROR] ICE: INPUT/bc.txt holds both chimera (102) and cut-overlap (105/106) records"
refuse_lines Doisneau/IG-chimera "chimera and cut-overlap records: 106" "sed -i '0,/ 102\$/s// 106/' INPUT/bc.txt" \
       "[ERROR] ICE: INPUT/bc.txt holds both chimera (102) and cut-overlap (105/106) records"
refuse_lines Cut/MK-box "chimera and cut-overlap records: 102" "sed -i '0,/ 105\$/s// 102/' INPUT/bc.txt" \
       "[ERROR] ICE: INPUT/bc.txt holds both chimera (102) and cut-overlap (105/106) records"
refuse_lines Cut/MK-box "cut-overlap: two grid levels" "printf '\n[ICE-Multigrid]\nlevels = 2\n' >> input.ini" \
       "[ERROR] ICE: [ICE-Multigrid] levels = 2 with cut-overlap boundaries (105/106): a cut-overlap mesh runs on one grid level (set levels = 1)"
refuse_lines Cut/MK-box "cut-overlap: the cut file missing" "rm INPUT/cut.txt" \
       "[ERROR] ICE: INPUT/bc.txt holds cut-overlap records (105/106) but INPUT/cut.txt is missing"
refuse_lines Doisneau/MK "cut-overlap: a cut file beside no 105/106 record" "cp $ROOT/test/Cut/MK-box/INPUT/cut.txt INPUT/" \
       "[ERROR] ICE: INPUT/cut.txt is present but INPUT/bc.txt holds no cut-overlap record (105/106)"
refuse_lines Cut/MK-box "cut-overlap: format version 2" "sed -i '1s/ 1\$/ 2/' INPUT/cut.txt" \
       "[ERROR] ICE: INPUT/cut.txt line 1: format version 2, and this version reads CUT 1"
refuse_lines Cut/MK-box "cut-overlap: a cell index past the block" "awk 'NR == 6 {\$2 = 16} {print}' INPUT/cut.txt > c && mv c INPUT/cut.txt" \
       "[ERROR] ICE: INPUT/cut.txt line 6 (CELLS): the cell (block 1, cell 16 4 4) is not a cell of the mesh"
refuse_lines Cut/MK-box "cut-overlap: a face index past the block" "awk 'NR == 331 {\$3 = 16} {print}' INPUT/cut.txt > c && mv c INPUT/cut.txt" \
       "[ERROR] ICE: INPUT/cut.txt line 331 (FACES): the face (block 1, cell 16 4 4, direction 1) is not a face of the mesh"
refuse_lines Cut/MK-box "cut-overlap: a face of no direction of the mesh" "awk 'NR == 331 {\$2 = 4} {print}' INPUT/cut.txt > c && mv c INPUT/cut.txt" \
       "[ERROR] ICE: INPUT/cut.txt line 331 (FACES): the face (block 1, cell 7 4 4, direction 4) is not a face of the mesh"
# The first piece of cut cell (7, 4, 4), of G's cells 1/12 m wide, moved by 1e-8 h^2 = 1e-8/144 m2: ten times the
# tolerance, whatever the size of the piece
refuse_lines Cut/MK-box "cut-overlap: a cut cell that does not close" \
       "awk 'NR == 784 {\$10 = sprintf(\"%.16E\", \$10 - 1e-8/144)} {print}' INPUT/cut.txt > c && mv c INPUT/cut.txt" \
       "[ERROR] ICE: INPUT/cut.txt: cut cell (block 1, cell 7 4 4) does not close: |open faces - pieces| = 1.000E-08 h^2 > 1e-9 h^2"
refuse_lines Cut/MK-box "cut-overlap: an open volume above the cell's" \
       "awk 'NR == 6 {\$7 = \"1.0E-03\"} {print}' INPUT/cut.txt > c && mv c INPUT/cut.txt" \
       "[ERROR] ICE: INPUT/cut.txt: cut cell (block 1, cell 7 4 4): open volume 1.000E-03 above the volume of the cell, 5.787E-04, by 7.280E-01 of it, more than 1e-9"
refuse_lines Cut/MK-box "cut-overlap: a group two cells apart" "awk 'NR == 48 {\$3 = 2} {print}' INPUT/cut.txt > c && mv c INPUT/cut.txt" \
       "[ERROR] ICE: INPUT/cut.txt: group 1 is not two face neighbours with one small cut cell"
refuse_lines Cut/MK-box "cut-overlap: a 105 donor that is retired" \
       "awk 'NR == 1011 {\$2 = 8; \$3 = 5; \$4 = 5} {print}' INPUT/bc.txt > c && mv c INPUT/bc.txt" \
       "[ERROR] ICE: INPUT/bc.txt record 1009 (code 105): donor (block 1, cell 8 5 5) is a retired cell, or a group member that is not its holder"
refuse_lines Cut/MK-side "cut-overlap: a 106 donor in an edge ghost cell" \
       "awk 'NR == 243 {\$2 = 0; \$3 = 0} {print}' INPUT/bc.txt > c && mv c INPUT/bc.txt" \
       "[ERROR] ICE: INPUT/bc.txt record 241 (code 106): donor (block 2, cell 0 0 1) is neither an interior cell of block 2 nor a ghost cell of its first layer across one face, the only ghost cells ICE fills"
refuse_lines Cut/MK-box "cut-overlap: a donor of a retired cell in an edge ghost cell" \
       "awk 'NR == 1644 {\$2 = 0; \$3 = 0} {print}' INPUT/cut.txt > c && mv c INPUT/cut.txt" \
       "[ERROR] ICE: INPUT/cut.txt RETIRED cell (block 1, cell 8 5 5): donor (block 2, cell 0 0 1) is neither an interior cell of block 2 nor a ghost cell of its first layer across one face, the only ghost cells ICE fills"
# Chained pairs: H also the cut block of a pair (1, 2), its cell (1, 1, 1) a cut cell (0.675 of it open, faces whole),
# and the first donor of the retired cell (8, 5, 5) of G moved to H's ghost cell (0, 1, 1) across that cell's face
refuse_lines Cut/MK-box "cut-overlap: a donor ghost cell of a cut cell (chained pairs)" \
       "awk 'NR == 3 {\$2 = 2} NR == 5 {\$2 = \$2 + 1} NR == 1644 {\$2 = 0} {print} NR == 4 {print \"1 2 8.0E-01 0\"} NR == 5 {print \"2 1 1 1 1 0 2.0E-04 0.3033333333333333 0.3233333333333333 0.3433333333333333\"}' INPUT/cut.txt > c && mv c INPUT/cut.txt" \
       "[ERROR] ICE: INPUT/cut.txt line 1646 (RETIRED): the donor (block 2, cell 0 1 1) of the retired cell (block 1, cell 8 5 5) is a ghost cell of the cut or retired cell (block 2, cell 1 1 1): a donor beside the cut region of another pair (chained pairs) is not read in this version"
# The same for a 106 record: MK-side, H also the cut block of a pair (1, 2), its cell (1, 1, 1) a cut cell (0.67 of it
# open, faces whole), beside H's ghost cell (1, 0, 1), a second-layer donor of the 106 record of G's cell (1, 1, 1)
refuse_lines Cut/MK-side "cut-overlap: a 106 donor ghost cell of a cut cell (chained pairs)" \
       "awk 'NR == 3 {\$2 = 2} NR == 5 {\$2 = \$2 + 1} {print} NR == 4 {print \"1 2 8.0E-01 0\"} NR == 5 {print \"2 1 1 1 1 0 2.0E-04 0.0333333333333333 0.0335714285714286 0.0333333333333333\"}' INPUT/cut.txt > c && mv c INPUT/cut.txt" \
       "[ERROR] ICE: INPUT/bc.txt record 241 (code 106): donor (block 2, cell 1 0 1) is a ghost cell of the cut or retired cell (block 2, cell 1 1 1): a donor beside the cut region of another pair (chained pairs) is not read in this version"
# The rest of the file's rules, one row each: every cell listed in a cut block, once, a retired one in no group and
# with its RETIRED lines, a group of two cells, every face listed once and a face of a cut or retired cell, every face
# between a retired cell and an active or cut one listed closed, a piece on a 105 face of its owner cell, the weights of
# the retired cells and of the ghost layers in [0, 1] (above 0 for a 105) and summing to 1. A cut-overlap run on more
# than one MPI rank stops at set-up as well: that row runs only as RefusalsMPI (ICE_REFUSALS_MPI, above)
refuse_lines Cut/MK-box "cut-overlap: a cell in a block that is no cut block" \
       "awk 'NR == 6 {\$1 = 2} {print}' INPUT/cut.txt > c && mv c INPUT/cut.txt" \
       "[ERROR] ICE: INPUT/cut.txt line 6 (CELLS): the cell (block 2, cell 7 4 4) is in block 2, the cut block of no pair of PAIRS"
refuse_lines Cut/MK-box "cut-overlap: a cell listed twice" \
       "awk 'NR == 6 {keep = \$0} NR == 7 {\$0 = keep} {print}' INPUT/cut.txt > c && mv c INPUT/cut.txt" \
       "[ERROR] ICE: INPUT/cut.txt line 7 (CELLS): the cell (block 1, cell 7 4 4) is listed twice"
refuse_lines Cut/MK-box "cut-overlap: a retired cell in a group" \
       "awk 'NR == 62 {\$6 = 999} {print}' INPUT/cut.txt > c && mv c INPUT/cut.txt" \
       "[ERROR] ICE: INPUT/cut.txt line 62 (CELLS): the retired cell (block 1, cell 8 5 5) is in a group"
refuse_lines Cut/MK-box "cut-overlap: a group of one cell" \
       "awk 'NR == 54 {\$6 = 0} {print}' INPUT/cut.txt > c && mv c INPUT/cut.txt" \
       "[ERROR] ICE: INPUT/cut.txt: group 1 is not two face neighbours with one small cut cell"
refuse_lines Cut/MK-box "cut-overlap: a group of three cells" \
       "awk 'NR == 6 {\$6 = 1} {print}' INPUT/cut.txt > c && mv c INPUT/cut.txt" \
       "[ERROR] ICE: INPUT/cut.txt: group 1 is not two face neighbours with one small cut cell"
refuse_lines Cut/MK-box "cut-overlap: a face listed twice" \
       "awk 'NR == 331 {keep = \$0} NR == 332 {\$0 = keep} {print}' INPUT/cut.txt > c && mv c INPUT/cut.txt" \
       "[ERROR] ICE: INPUT/cut.txt line 332 (FACES): the face (block 1, cell 7 4 4, direction 1) is listed twice"
refuse_lines Cut/MK-box "cut-overlap: a face of no cut or retired cell" \
       "awk 'NR == 331 {\$3 = 1; \$4 = 1; \$5 = 1} {print}' INPUT/cut.txt > c && mv c INPUT/cut.txt" \
       "[ERROR] ICE: INPUT/cut.txt line 331 (FACES): the face (block 1, cell 1 1 1, direction 1) is a face of no cut or retired cell"
refuse_lines Cut/MK-box "cut-overlap: a face of a retired cell not listed" \
       "awk 'NR == 373 {next} /^FACES/ {\$2 = \$2 - 1} {print}' INPUT/cut.txt > c && mv c INPUT/cut.txt" \
       "[ERROR] ICE: INPUT/cut.txt: the face (block 1, cell 7 5 5, direction 1) between the retired cell (block 1, cell 8 5 5) and the cell (block 1, cell 7 5 5) is not listed: a face between a retired cell and an active or cut one is listed, closed"
refuse_lines Cut/MK-box "cut-overlap: a face of a retired cell listed open" \
       "awk 'NR == 373 {\$6 = \"1.0E-04\"} {print}' INPUT/cut.txt > c && mv c INPUT/cut.txt" \
       "[ERROR] ICE: INPUT/cut.txt: the face (block 1, cell 7 5 5, direction 1) between the retired cell (block 1, cell 8 5 5) and the cell (block 1, cell 7 5 5) is listed open: a face between a retired cell and an active or cut one is listed, closed"
refuse_lines Cut/MK-box "cut-overlap: a piece on a face that is not a 105 face" \
       "awk 'NR == 784 {\$5 = 2} {print}' INPUT/cut.txt > c && mv c INPUT/cut.txt" \
       "[ERROR] ICE: INPUT/cut.txt line 784 (PIECES): the owner cell (block 2, cell 1 1 1) holds no 105 record on its face 2"
refuse_lines Cut/MK-box "cut-overlap: a retired cell without its RETIRED lines" \
       "awk '/^RETIRED/ {\$2 = \$2 - 1} {print}' INPUT/cut.txt > c && mv c INPUT/cut.txt" \
       "[ERROR] ICE: INPUT/cut.txt: the retired cell (block 1, cell 12 8 8) has no line in RETIRED"
refuse_lines Cut/MK-box "cut-overlap: RETIRED weights that do not sum to 1" \
       "awk 'NR == 1644 {\$5 = sprintf(\"%.16E\", \$5 + 1e-9)} {print}' INPUT/cut.txt > c && mv c INPUT/cut.txt" \
       "[ERROR] ICE: INPUT/cut.txt line 1651 (RETIRED): the weights of the retired cell (block 1, cell 8 5 5) sum to 1 + 1.000E-09, not to 1 within 1e-12"
refuse_lines Cut/MK-box "cut-overlap: a RETIRED weight outside [0, 1]" \
       "awk 'NR == 1644 {\$5 = \"-0.5\"} {print}' INPUT/cut.txt > c && mv c INPUT/cut.txt" \
       "[ERROR] ICE: INPUT/cut.txt line 1644 (RETIRED): a weight of the retired cell (block 1, cell 8 5 5) is -5.000E-01, not in [0, 1]"
refuse_lines Cut/MK-box "cut-overlap: 105 weights that do not sum to 1" \
       "awk 'NR == 1011 {\$5 = sprintf(\"%.16E\", \$5 + 1e-9)} {print}' INPUT/bc.txt > c && mv c INPUT/bc.txt" \
       "[ERROR] ICE: INPUT/bc.txt record 1009 (code 105): the weights of ghost layer 1 sum to 1 + 1.000E-09, not to 1 within 1e-12"
refuse_lines Cut/MK-box "cut-overlap: a 105 weight that is not positive" \
       "awk 'NR == 1011 {\$5 = \"0.0\"} {print}' INPUT/bc.txt > c && mv c INPUT/bc.txt" \
       "[ERROR] ICE: INPUT/bc.txt record 1009 (code 105): the weight of donor (block 1, cell 6 4 4) is 0.000E+00, not positive"
refuse_lines Cut/MK-side "cut-overlap: a 106 weight outside [0, 1]" \
       "awk 'NR == 243 {\$5 = \"1.5\"} {print}' INPUT/bc.txt > c && mv c INPUT/bc.txt" \
       "[ERROR] ICE: INPUT/bc.txt record 241 (code 106): the weight of donor (block 2, cell 1 1 1) is 1.500E+00, not in [0, 1]"
# A probe variable no solution file names: stopped at set-up, the names accepted listed with the pressures per closure
# (an MK family has no P)
refuse Doisneau/MK "probes: an unknown variable" \
       "sed -i 's/^iter-threshold .*/iter-threshold = 20/' input.ini && printf '\n[ICE-Probes]\nprobe1 = pr\n\n[pr]\nvariables = rho_p1 bogus\nindex-position = 1 1 1 1\nditer = 1\n' >> input.ini" \
       'unknown variable "bogus";P_p<n> for an IG family;P11_p<n> P12_p<n> P13_p<n> P22_p<n> P23_p<n> P33_p<n> for an AG family'
refuse Doisneau/MK "probes: P_p1 on an MK family" \
       "sed -i 's/^iter-threshold .*/iter-threshold = 20/' input.ini && printf '\n[ICE-Probes]\nprobe1 = pr\n\n[pr]\nvariables = P_p1\nindex-position = 1 1 1 1\nditer = 1\n' >> input.ini" \
       'unknown variable "P_p1"'
# Binary Tecplot in a build without TecIO (CTest passes the build's USE_TECIO as ICE_USE_TECIO): refused at set-up, not
# at the first write of a solution (here after 20 iterations) or at the read of a ic.szplt. A TecIO build reads and
# writes it (RestartExactTecIO), so these rows run only without one.
if [[ ${ICE_USE_TECIO:-} == OFF ]]; then
  refuse Doisneau/MK "tecplot binary without TecIO: sol-format" \
         "sed -i 's/^sol-format .*/sol-format = tecplot binary/; s/^iter-threshold .*/iter-threshold = 20/' input.ini" \
         "sol-format = tecplot binary;needs a build with TecIO"
  refuse Doisneau/MK "tecplot binary without TecIO: ic-format" \
         "sed -i 's/^ic-format .*/ic-format = tecplot binary/; s/^iter-threshold .*/iter-threshold = 20/' input.ini" \
         "ic-format = tecplot binary;needs a build with TecIO"
else
  echo "[fast] SKIP: tecplot binary without TecIO (ICE_USE_TECIO=${ICE_USE_TECIO:-unset}: a TecIO build, or a run outside CTest)"
fi
# A mesh with flat cells: the nodes of row j = 1 laid onto row j = 0 from i = 5 on, so that the cells of row 1 from
# i = 6 on have no thickness (check_folded_cells leaves out the corners of their collapsed edges)
refuse Doisneau/MK "mesh: flat cells" \
       "python3 -c \"L=open('INPUT/ic.tec').read().split(chr(10)); z=[n for n,l in enumerate(L) if 'ZONE' in l][0]; d=dict(t.split('=') for t in L[z].replace(' ','').split(',') if t[:2] in ('I=','J=','K=')); I,J,K=int(d['I']),int(d['J']),int(d['K']); b=z+1+I*J*K; [L.__setitem__(b+(k*J+1)*I+i, L[b+k*J*I+i]) for k in range(K) for i in range(5,I)]; open('INPUT/ic.tec','w').write(chr(10).join(L))\"" \
       "cell 6 1 1: turned over or flat"
refuse Refuse/MK   "heat Chang points to JAXA3"  "sed -i 's/^heat-transfer .*/heat-transfer = Chang/' input.ini" \
       "Chang is now JAXA3;Mach-corrected law is JAXA4;- JAXA4"
# The property table (Doisneau/MK ships one, cp 1500, density 2000, and sets neither key in the INI)
refuse Doisneau/MK "table: two zones for one material" "sed -n '3,\$p' INPUT/properties.dat > t && cat t >> INPUT/properties.dat && rm t" \
       "one zone expected;expected: VARIABLES"
refuse Doisneau/MK "table: no VARIABLES line" "sed -i '/VARIABLES/d' INPUT/properties.dat" \
       "not a Tecplot table ORION can read;VARIABLES header not found"
refuse Doisneau/MK "table: both enthalpy columns" "sed -i 's/\"Enthalpy\"/\"Enthalpy\", \"Enthalpy_abs\"/' INPUT/properties.dat && awk 'NR<=4{print;next}{print \$0, \$4}' INPUT/properties.dat > t && mv t INPUT/properties.dat" \
       "the enthalpy datum is ambiguous"
refuse Doisneau/MK "table: a short row" "sed -i '104s/ [^ ]*$//' INPUT/properties.dat" \
       "not a Tecplot table ORION can read;unexpected end of file"
refuse Doisneau/MK "table: relative enthalpy with an offset" "awk 'NR<=4{print;next}{\$4=\$4+1e5;print}' INPUT/properties.dat > t && mv t INPUT/properties.dat" \
       "relative \"Enthalpy\" column with an offset"
refuse Doisneau/MK "table: rows in degrees Celsius" "sed -i 's/\"Enthalpy\"/\"Enthalpy_abs\"/' INPUT/properties.dat && awk 'NR<=4{print;next}{\$1=\$1-273;\$4=\$4-409500;print}' INPUT/properties.dat > t && mv t INPUT/properties.dat" \
       "a temperature below 0 K"
refuse Doisneau/MK "table: rows half a kelvin off the nodes" "awk 'NR<=4{print;next}{\$1=\$1+0.5;print}' INPUT/properties.dat > t && mv t INPUT/properties.dat" \
       "rows not on consecutive integer kelvins"
refuse Doisneau/MK "table: INI density against a constant column" "put ICE-Phase 'density = 2700'" \
       "density = 2.70000E+03 differs from the table"
refuse Doisneau/MK "table: INI cp against a varying column" \
       "python3 -c \"L=open('INPUT/properties.dat').read().split(chr(10))[:4]; L+=['%.1f %.10g 2000.0 %.10g' % (T, 1500+0.1*T, 1500*T+0.05*T*T) for T in range(1, 5001)]; open('INPUT/properties.dat','w').write(chr(10).join(L)+chr(10))\" && put ICE-Phase 'specific-heat = 1500'" \
       "specific-heat is set but the table"
refuse Doisneau/MK "table: text after the last row" "echo END >> INPUT/properties.dat" \
       "not a Tecplot table ORION can read"
refuse Doisneau/MK "table: fewer rows announced than held" "sed -i 's/^I=5000,/I=4999,/' INPUT/properties.dat" \
       "not a Tecplot table ORION can read"
refuse Doisneau/MK "table: more rows announced than held" "sed -i 's/^I=5000,/I=5001,/' INPUT/properties.dat" \
       "not a Tecplot table ORION can read;unexpected end of file"
refuse Doisneau/MK "table: a value that is not a number" "sed -i '1000s/ [^ ]*\$/ abc/' INPUT/properties.dat" \
       "not a Tecplot table ORION can read;invalid numeric token"
# ORION reads the numbers of a zone as one stream: a row with a number more, a second line of nodes (J=2), and rows
# without F=POINT (BLOCK packing, Tecplot's default: the columns come out mixed) must not be read as a table
refuse Doisneau/MK "table: a row with a number more" "sed -i '104s/\$/ 7.0/' INPUT/properties.dat" \
       "not a Tecplot table ORION can read"
refuse Doisneau/MK "table: two lines of nodes (J=2)" "sed -i 's/^I=5000, F=POINT/I=5000, J=2, F=POINT/' INPUT/properties.dat" \
       "not a Tecplot table ORION can read;unexpected end of file"
refuse Doisneau/MK "table: rows without F=POINT" "sed -i 's/^I=5000, F=POINT/I=5000/' INPUT/properties.dat" \
       "rows not on consecutive integer kelvins"
accept Doisneau/MK "table: BLOCK packing" \
       "python3 -c \"L=open('INPUT/properties.dat').read().split(chr(10)); R=[l.split() for l in L[4:] if l.strip()]; L=L[:3]+['I=%d, DATAPACKING=BLOCK' % len(R)]+[r[c] for c in range(4) for r in R]; open('INPUT/properties.dat','w').write(chr(10).join(L)+chr(10))\" && sed -i 's/^iter-threshold .*/iter-threshold = 20/' input.ini" \
       "condensed properties: INPUT/properties.dat, 5000 rows"
accept Doisneau/MK "table: INI density equal to the constant column" \
       "put ICE-Phase 'density = 2000' && sed -i 's/^iter-threshold .*/iter-threshold = 20/' input.ini" \
       "material 1: density 2.00000E+03 (constant);density is given by input.ini, [ICE-Phase], and by INPUT/properties.dat, with the same value"
# Refuse/MK and NoExchange/MK are coupled, so their evaporation model is read. psat_table writes
# their material (cp 1000, density 2000, as their INIs set) as a table with a Psat column: 1e6 - T Pa
# ("decreasing"), T Pa ("linear", 0.03 atm at 2792 K) or
# 101.325 T Pa ("1atm", one atmosphere at 1000 K)
psat_table() {
  awk -v mode="$1" 'BEGIN {
    print "TITLE = \"Mass Thermodynamic Properties\""
    print "VARIABLES = \"Temperature\", \"Cp\", \"Density\", \"Enthalpy\", \"Psat\""
    print "ZONE T=\"A\""; print "I=5000, F=POINT"
    for (T = 1; T <= 5000; T++) printf "%.1f 1000.0 2000.0 %.1f %.6e\n", T, 1000*T, \
      (mode == "decreasing" ? 1e6 - T : (mode == "1atm" ? 101.325*T : T))
  }' > INPUT/properties.dat
}
evap_on="put ICE-Physics 'evaporation = CEM'"
le_y="put ICE-Evaporation 'lewis-number = 1'"
tb() { put ICE-Evaporation "boiling-temperature = $1"; }
refuse Refuse/MK   "Psat: decreasing, with evaporation" "psat_table decreasing && $evap_on && $le_y && tb 2792" \
       "Psat column: a pressure that decreases with T"
refuse Refuse/MK   "Psat: far from 1 atm at the boiling temperature" "psat_table linear && $evap_on && $le_y && tb 2792" \
       "Psat column: psat(boiling-temperature) is not within a factor 2 of boiling-pressure"
# Tboil is the alias of boiling-temperature (IGLOO's name): one or the other, even with equal values.
# Without the alias Tboil is an unknown key: the run stops, but not with this text.
refuse Doisneau/MK "boiling temperature: key and alias both given" \
       "put ICE-Evaporation 'boiling-temperature = 373.15' 'Tboil = 373.15'" \
       "give boiling-temperature or its alias Tboil, not both"
# The alias is read, not only accepted: the "1atm" column gives 1.2 atm at 1200 K under either name,
# and without it the run is refused. vapour_rest gives the other vapour keys an
# evaporating material needs: Lv = Ru 1200 / Mv, the Clausius-Clapeyron slope of the column at 1200 K.
vapour_rest="put ICE-Phase 'latent-heat = 5.538e5' && put ICE-Evaporation 'vapour-molar-mass = 18.015' 'vapour-specific-heat = 0' && $le_y"
accept NoExchange/MK "boiling temperature: key read" \
       "psat_table 1atm && $evap_on && $vapour_rest && tb 1200" \
       "psat(boiling-temperature) = 1.20000E+00 atm"
accept NoExchange/MK "boiling temperature: alias Tboil read" \
       "psat_table 1atm && $evap_on && $vapour_rest && put ICE-Evaporation 'Tboil = 1200'" \
       "psat(boiling-temperature) = 1.20000E+00 atm"
# vapour_table <mode>: psat_table's "1atm" rows with the Lv, Mv and Cpv columns of a vapour of 18.015 kg/kmol whose
# Clausius-Clapeyron slope is the Psat column's at any temperature: Lv = Ru T / Mv ("consistent"), the same in kJ/kg
# ("kJ"), the consistent columns beside a Psat column of zeros ("nopsat"), or with the Mv column zero ("nomv"); the
# boiling temperature is set to 1200 K
vapour_table() {
  awk -v mode="$1" 'BEGIN {
    print "TITLE = \"Mass Thermodynamic Properties\""
    print "VARIABLES = \"Temperature\", \"Cp\", \"Density\", \"Enthalpy\", \"Psat\", \"Lv\", \"Mv\", \"Cpv\""
    print "ZONE T=\"A\""; print "I=5000, F=POINT"
    for (T = 1; T <= 5000; T++) printf "%.1f 1000.0 2000.0 %.1f %.6e %.6f %.6f 2000.000000\n", T, 1000*T, \
      (mode == "nopsat" ? 0 : 101.325*T), 8314.46*T/18.015/(mode == "kJ" ? 1000 : 1), (mode == "nomv" ? 0 : 18.015)
  }' > INPUT/properties.dat
}
tb1200="tb 1200"
refuse Refuse/MK   "vapour: Lv in kJ/kg" "vapour_table kJ && $evap_on && $le_y && $tb1200" \
       "not the slope of the Psat column"
refuse Refuse/MK   "vapour: latent-heat beside an Lv column" \
       "vapour_table consistent && $evap_on && $le_y && $tb1200 && put ICE-Phase 'latent-heat = 2.26e6'" \
       "latent-heat = 2.26000E+06 is set and the table gives the Lv column"
refuse Refuse/MK   "vapour: the columns without Psat" "vapour_table nopsat && $evap_on && $le_y && $tb1200" \
       "vapour columns without a Psat column"
refuse Refuse/MK   "vapour: latent-heat = 0" \
       "vapour_table consistent && $evap_on && $le_y && $tb1200 && put ICE-Phase 'latent-heat = 0'" \
       "latent-heat must be > 0;- leaves a value to the phase file or the property table"
refuse Refuse/MK   "vapour: an Lv column without Mv, the constant not given" \
       "vapour_table nomv && $evap_on && $le_y && $tb1200" \
       "an Lv column without an Mv column"
refuse Refuse/MK   "vapour: an Lv column without Mv, the key -" \
       "vapour_table nomv && $evap_on && $le_y && $tb1200 && put ICE-Evaporation 'vapour-molar-mass = -'" \
       "an Lv column without an Mv column"
refuse Refuse/MK   "vapour: latent-heat on the line beside an Lv column" \
       "vapour_table consistent && $evap_on && $le_y && $tb1200 && line latent-heat=2.26e6" \
       "latent-heat is given both on the material line and as the Lv column"
accept NoExchange/MK "vapour: the columns read" "vapour_table consistent && $evap_on && $tb1200 && $le_y" \
       "vapour data from the table;Lv(298.15 K) = 1.37605E+05;Mv = 1.80150E+01"
accept NoExchange/MK "vapour: - beside the columns" \
       "vapour_table consistent && $evap_on && $tb1200 && $le_y && put ICE-Phase 'latent-heat = -' && put ICE-Evaporation 'vapour-molar-mass = -'" \
       "vapour data from the table;Lv(298.15 K) = 1.37605E+05"
accept NoExchange/MK "vapour: vapour-specific-heat over its column" \
       "vapour_table consistent && $evap_on && $tb1200 && $le_y && put ICE-Evaporation 'vapour-specific-heat = 0'" \
       "vapour-specific-heat is given by input.ini, [ICE-Evaporation] 0.00000E+00, and by the Cpv column"
# An evaporating material gives every vapour quantity, by key or column, as IGLOO requires; no table here, so the
# saturation curve comes from the keys. vapour_keys [<key>]: water's five vapour keys, or all but <key>.
vapour_keys() {
  local entry
  for entry in "Phase latent-heat = 2.26e6" "Evaporation vapour-molar-mass = 18.015" \
               "Evaporation vapour-specific-heat = 0" "Evaporation boiling-temperature = 373.15" \
               "Evaporation lewis-number = 1"; do
    [[ $entry == *" ${1:-none} = "* ]] || put "ICE-${entry%% *}" "${entry#* }"
  done
}
for key in latent-heat vapour-molar-mass vapour-specific-heat boiling-temperature lewis-number; do
  refuse NoExchange/MK "vapour: evaporation without $key" "$evap_on && vapour_keys $key" "evaporation = CEM requires $key, which is not given"
done
accept NoExchange/MK "vapour: the five keys given" "$evap_on && vapour_keys" "Time of operation"
# The far-field vapour and the oxidiser are the gas's: the constants that fixed them are refused where they are given
refuse NoExchange/MK "removed: vapour-mass-fraction in input.ini" \
       "$evap_on && vapour_keys && put ICE-Evaporation 'vapour-mass-fraction = 0'" \
       "vapour-mass-fraction: it was removed: the vapour in the gas around the drops is the gas's own"
refuse NoExchange/MK "removed: X-eff in input.ini" "put ICE-Combustion 'X-eff = 1'" \
       "X-eff: it was removed: Beckstead takes the oxidiser of the gas around the drops"
refuse Doisneau/MK "removed: X-eff on the line" "line X-eff=0.5" \
       "X-eff was removed: Beckstead takes the oxidiser of the gas around the drops"
# boiling-pressure: water's 373.15 K given at 2e5 Pa is folded into the one-atmosphere anchor (354.767 K on its
# Clausius-Clapeyron line); a Psat column is checked against it ("1atm" gives 1.2 atm at 1200 K, 0.405 of 3e5 Pa)
bp="put ICE-Evaporation 'boiling-pressure = 2e5'"
accept NoExchange/MK "boiling pressure: the anchor at one atmosphere" "$evap_on && vapour_keys && $bp" \
       "at boiling-pressure  2.00000E+05 Pa: Clausius-Clapeyron through  3.54767E+02 K at one atmosphere"
refuse NoExchange/MK "boiling pressure: the Psat column checked against it" \
       "psat_table 1atm && $evap_on && $vapour_rest && $tb1200 && put ICE-Evaporation 'boiling-pressure = 3e5'" \
       "Psat column: psat(boiling-temperature) is not within a factor 2 of boiling-pressure"
refuse NoExchange/MK "boiling pressure: not positive" "$evap_on && vapour_keys && put ICE-Evaporation 'boiling-pressure = 0'" \
       "boiling-pressure must be > 0"
# Materials come from the phase file: "<name> <groups> [key=value ...]" per line. two_mat declares
# a second material and a second family; the lines are read for every material, coupled or not.
two_mat="printf 'condensed-dispersed phase\nA 1\nB 1\n' > INPUT/phase.txt && printf '\n[ICE-Family2]\nclosure = MK\n' >> input.ini"
refuse Doisneau/MK "materials: more populations than families" \
       "printf 'condensed-dispersed phase\nA 1\nB 1\n' > INPUT/phase.txt" \
       "declares 2 populations over 2 materials, but [ICE-Family*] defines 1 families"
refuse Doisneau/MK "materials: two materials without a table" "$two_mat && rm INPUT/properties.dat" \
       "absent, and 2 materials need it, one zone each"
refuse Doisneau/MK "materials: one table zone for two materials" "$two_mat" \
       "2 zones expected (one per material)"
refuse Doisneau/MK "materials: a vector of the wrong length" \
       "put ICE-Phase 'latent-heat = 1e6 2e6'" \
       "latent-heat carries 2 values for 1 material(s)"
# A material takes one word for all its groups: the words beyond the materials are ignored, too few are refused
accept NoExchange/MK "materials: more words than materials" \
       "vapour_keys && put ICE-Physics 'evaporation = CEM none'" \
       "evaporation carries 2 words for 1 material(s);used: CEM;ignored: none;   Evaporation                    CEM;Time of operation"
refuse Doisneau/MK "materials: fewer words than materials" \
       "printf 'condensed-dispersed phase\nA 1\nB 1\nC 1\n' > INPUT/phase.txt && printf '\n[ICE-Family2]\nclosure = MK\n\n[ICE-Family3]\nclosure = MK\n' >> input.ini && put ICE-Physics 'evaporation = CEM none'" \
       "evaporation carries 2 words for 3 material(s)"
refuse Doisneau/MK "materials: an unknown word beyond the materials" "put ICE-Physics 'evaporation = none LEB'" \
       "evaporation must be one of: d2-law"
refuse Doisneau/MK "models: an unknown evaporation model" "put ICE-Physics 'evaporation = LEB'" \
       "evaporation must be one of: d2-law"
refuse Doisneau/MK "models: an unknown word in a list" "$two_mat && put ICE-Physics 'combustion = none Gallier'" \
       "combustion must be one of: none, direct, Beckstead"
# A model on the material line (an ATLAS that still writes it), and a models file
for word in evaporation=CEM liquid-conduction=P2T boiling=ZGR combustion=direct solidification=on; do
  refuse Doisneau/MK "line: the model $word" "line $word" \
         "$word: the phase file holds constants only; give the model in input.ini, [ICE-Physics] ${word%%=*}"
done
refuse Doisneau/MK "line: the model interface=LK" "line interface=LK" "[ICE-Physics] evaporation-interface"
refuse Doisneau/MK "a models file" "echo 'A combustion direct q-comb=1' > INPUT/models.txt" \
       "INPUT/models.txt is no longer read"
# Constants left in [ICE-Physics], their section before
for entry in "density Phase" "latent-heat Phase" "Tboil Evaporation" "K-burn Combustion" "h-fus Solidification"; do
  refuse Doisneau/MK "[ICE-Physics] ${entry% *}" "put ICE-Physics '${entry% *} = 1'" \
         "[ICE-Physics] ${entry% *}: it goes in [ICE-${entry#* }]"
done
refuse Doisneau/MK "[ICE-Physics] evaporation-coefficient" "put ICE-Physics 'evaporation-coefficient = 1'" \
       "it is now alpha-e, in [ICE-Evaporation]"
# A run without a table gives the density and the cp itself
for key in density specific-heat; do
  refuse NoExchange/MK "no table, no $key" "sed -i '/^$key /d' input.ini" "a material requires $key, which is not given"
done
refuse NoExchange/MK "line: the density" "line density=2000" "density is no constant of the phase file"
# Solidification, its constants on the line; "valid" is the solid-box material's line
valid='T-melt=2327 h-fus=1.07e6 cp-solid=600'
solid_on="put ICE-Physics 'solidification = on'"
accept Doisneau/MK "solidification: read and reported" "$solid_on && line '$valid' && sed -i 's/^iter-threshold .*/iter-threshold = 20/' input.ini" \
       "   Solidification                 T-melt 2327.00 K"
solid_out=$WORK/$(echo "solidification: read and reported" | tr -c 'A-Za-z0-9\n' '_')/OUTPUT/field.tec
# The names are quoted or bare, spaced or not, by the writer in use
if grep -qE 'n_p1"? *"?f_p1"? *"?chi_p1' "$solid_out" 2>/dev/null; then
  echo "[fast] PASS: solidification: f_p1 and chi_p1 follow n_p1 in the output"
else
  echo "[fast] FAIL: solidification: the output does not name f_p1 and chi_p1 after n_p1"; fail=1
fi
refuse Doisneau/MK "solidification: a value that is not on/off" "put ICE-Physics 'solidification = maybe'" \
       "solidification must be one of: on, off"
for key in T-melt h-fus cp-solid; do
  refuse Doisneau/MK "solidification: without $key" \
         "$solid_on && line \"\$(echo '$valid' | tr ' ' '\n' | grep -v ^$key= | tr '\n' ' ')\"" \
         "solidification = on requires $key, which is not given: give it in [ICE-Solidification] of input.ini, on the material line"
done
refuse Doisneau/MK "solidification: T-melt=0 on the line" "$solid_on && line 'T-melt=0 h-fus=1.07e6 cp-solid=600'" \
       "solidification = on requires T-melt, which is not given"
accept Doisneau/MK "solidification: off, its constants on the line" \
       "line '$valid' && sed -i 's/^iter-threshold .*/iter-threshold = 20/' input.ini" "Time of operation"
accept Doisneau/MK "solidification: T-melt of both files, different" \
       "$solid_on && line '$valid' && put ICE-Solidification 'T-melt = 2300' && sed -i 's/^iter-threshold .*/iter-threshold = 20/' input.ini" \
       "T-melt is given by input.ini, [ICE-Solidification] 2.30000E+03, and by INPUT/phase.txt, 2.32700E+03: the value of input.ini is used;T-melt 2300.00 K"
accept Doisneau/MK "solidification: T-melt of both files, equal" \
       "$solid_on && line '$valid' && put ICE-Solidification 'T-melt = 2327' && sed -i 's/^iter-threshold .*/iter-threshold = 20/' input.ini" \
       "[ICE-Solidification] 2.32700E+03, and by INPUT/phase.txt, 2.32700E+03"
accept Doisneau/MK "solidification: - leaves T-melt to the line" \
       "$solid_on && line '$valid' && put ICE-Solidification 'T-melt = -' && sed -i 's/^iter-threshold .*/iter-threshold = 20/' input.ini" \
       "T-melt 2327.00 K"
refuse Doisneau/MK "solidification: nucleation above melting" "$solid_on && line '$valid T-nuc=2400'" \
       "solidification = on requires T-nuc < T-melt"
refuse Doisneau/MK "solidification: with evaporation" "$solid_on && line '$valid' && put ICE-Physics 'evaporation = CEM'" \
       "solidification = on is exclusive with evaporation"
refuse Doisneau/MK "solidification: a varying density" \
       "$solid_on && line '$valid' && python3 -c \"L=open('INPUT/properties.dat').read().split(chr(10))[:4]; L+=['%.1f 1500.0 %.10g %.10g' % (T, 2000+0.1*T, 1500*T) for T in range(1, 5001)]; open('INPUT/properties.dat','w').write(chr(10).join(L)+chr(10))\"" \
       "solidification = on requires a constant-density material"
refuse Doisneau/MK "solidification: an IC of the wrong width" \
       "$solid_on && line '$valid' && python3 -c \"import re; L=open('INPUT/ic.tec').read().rstrip(chr(10)).split(chr(10)); I,J,K=[int(re.search(r'\\b%s\\s*=\\s*(\\d+)' % c, L[1]).group(1)) for c in 'IJK']; n=(I-1)*(J-1)*(K-1); L[0]=L[0].rstrip()+' '+chr(34)+'xp1'+chr(34); L[1]=L[1].replace('[4-9]','[4-10]'); open('INPUT/ic.tec','w').write(chr(10).join(L+L[-n:])+chr(10))\"" \
       "the initial condition holds 7 variables per cell"
# The drop's internal heating (liquid-conduction) and the boiling branch (boiling), and in a coupled run the inputs
# they need. The row 'P2T: read and reported' checks the input and the report only.
p2t="put ICE-Physics 'liquid-conduction = P2T'"
refuse Doisneau/MK "models: an unknown liquid-conduction model" "put ICE-Physics 'liquid-conduction = P3T'" \
       "liquid-conduction must be one of: ITC, P2T"
refuse Doisneau/MK "models: an unknown boiling model" "put ICE-Physics 'boiling = film'" \
       "boiling must be one of: clamp, ZGR"
refuse NoExchange/MK "P2T: without evaporation" "$p2t && line 'k-liq=0.6 mu-liq=1e-3'" \
       "liquid-conduction = P2T requires an evaporating material"
refuse NoExchange/MK "P2T: without k-liq" "$evap_on && vapour_keys && $p2t && line mu-liq=1e-3" \
       "liquid-conduction = P2T requires k-liq, which is not given"
refuse NoExchange/MK "P2T: without mu-liq" "$evap_on && vapour_keys && $p2t && line k-liq=0.6" \
       "liquid-conduction = P2T requires mu-liq, which is not given"
refuse NoExchange/MK "ZGR: without evaporation" "put ICE-Physics 'boiling = ZGR'" \
       "boiling = ZGR requires an evaporating material"
refuse NoExchange/MK "LK: without alpha-e" "$evap_on && vapour_keys && put ICE-Physics 'evaporation-interface = LK'" \
       "evaporation-interface = LK requires alpha-e, which is not given"
accept NoExchange/MK "P2T: read and reported" \
       "$evap_on && vapour_keys && $p2t && line 'k-liq=0.6 mu-liq=1e-3'" \
       "   Liquid                         P2T (k-liq 6.00000E-01 W/(m K), mu-liq 1.00000E-03 Pa s)"
accept NoExchange/MK "ZGR: read and reported" "$evap_on && vapour_keys && put ICE-Physics 'boiling = ZGR'" "   Boiling                        ZGR"
accept Doisneau/MK "models: P2T and ZGR in an uncoupled run" \
       "$p2t && put ICE-Physics 'boiling = ZGR' && sed -i 's/^iter-threshold .*/iter-threshold = 20/' input.ini" \
       "Time of operation"
# The liquid's conductivity and viscosity from the property table: liquid_table <column> writes the material (cp 1000,
# density 2000) with that column constant (0.6 for Conductivity, 1e-3 for Viscosity) and no Psat column
liquid_table() {
  awk -v col="$1" 'BEGIN {
    print "TITLE = \"Mass Thermodynamic Properties\""
    print "VARIABLES = \"Temperature\", \"Cp\", \"Density\", \"Enthalpy\", \"" col "\""
    print "ZONE T=\"A\""; print "I=5000, F=POINT"
    for (T = 1; T <= 5000; T++) printf "%.1f 1000.0 2000.0 %.1f %s\n", T, 1000*T, (col == "Viscosity" ? "1.0e-3" : "0.6")
  }' > INPUT/properties.dat
}
refuse NoExchange/MK "P2T: k-liq on the line beside a Conductivity column" \
       "liquid_table Conductivity && $evap_on && vapour_keys && $p2t && line 'k-liq=0.6 mu-liq=1e-3'" \
       "k-liq is given both on the material line and as the Conductivity column"
accept NoExchange/MK "P2T: k-liq of input.ini over the column and the line" \
       "liquid_table Conductivity && $evap_on && vapour_keys && $p2t && put ICE-Phase 'k-liq = 0.5' && line 'k-liq=0.7 mu-liq=1e-3'" \
       "k-liq is given by input.ini, [ICE-Phase] 5.00000E-01, and by INPUT/phase.txt, 7.00000E-01;k-liq is given by input.ini, [ICE-Phase] 5.00000E-01, and by the Conductivity column;P2T (k-liq 5.00000E-01 W/(m K)"
accept NoExchange/MK "P2T: the conductivity from the column" \
       "liquid_table Conductivity && $evap_on && vapour_keys && $p2t && line mu-liq=1e-3" \
       "   Liquid                         P2T (k-liq from the Conductivity column, mu-liq 1.00000E-03 Pa s)"
refuse NoExchange/MK "P2T: mu-liq on the line beside a Viscosity column" \
       "liquid_table Viscosity && $evap_on && vapour_keys && $p2t && line 'k-liq=0.6 mu-liq=1e-3'" \
       "mu-liq is given both on the material line and as the Viscosity column"
accept NoExchange/MK "P2T: the viscosity from the column" \
       "liquid_table Viscosity && $evap_on && vapour_keys && $p2t && line k-liq=0.6" \
       "   Liquid                         P2T (k-liq 6.00000E-01 W/(m K), mu-liq from the Viscosity column)"
accept NoExchange/MK "P2T: a Conductivity column on an ITC material" "liquid_table Conductivity && $evap_on && vapour_keys" \
       "Conductivity column not used: this material does not run liquid-conduction=P2T"
refuse Doisneau/MK "line: an unknown constant" "line colour=blue" \
       'unknown constant "colour"; the constants are emissivity, latent-heat'
refuse Doisneau/MK "line: a word without =" "line colour" '"colour" is not a key=value pair'
refuse Doisneau/MK "line: not a number" "line alpha-e=abc" "alpha-e=abc is not a finite real number"
refuse Doisneau/MK "line: not finite" "line alpha-e=NaN" "alpha-e=NaN is not a finite real number"
refuse Doisneau/MK "line: a repeat count" "line alpha-e=2*3" "alpha-e=2*3 is not a finite real number"
refuse Doisneau/MK "line: out of range" "line beta-part=1.5" "beta-part must be in [0, 1]"
refuse Doisneau/MK "line: given twice" "line 'T-melt=1 T-melt=2'" "T-melt is given twice"
refuse Doisneau/MK "constants: not a number" "put ICE-Solidification 'T-melt = warm'" \
       "warm is not a finite real number, nor -"
refuse Doisneau/MK "constants: a decimal comma" "put ICE-Solidification 'T-melt = 273,15'" \
       "273,15 is not a finite real number, nor -"
refuse Doisneau/MK "constants: an empty value" "put ICE-Solidification 'T-melt ='" "T-melt =: the value is empty"
refuse Doisneau/MK "models: LK interface on the d-squared law" \
       "put ICE-Physics 'evaporation = d2-law' 'evaporation-interface = LK'" \
       "evaporation-interface = LK needs a gas-side evaporation model"
# Radiation: NoExchange/MK is coupled with the gas 100 K above the particles, so any radiative exchange
# moves its output. An emissivity left out is 0; one above 1 is cut to 1.0 with one warning per material.
cut='emissivity above 1 cut to 1.0'
no_emis="sed -i '/^emissivity /d' input.ini"
accept NoExchange/MK "emissivity: left out" "sed -i '/^emissivity /d' input.ini" "Time of operation"
accept NoExchange/MK "emissivity: 0" ":" "Time of operation"
accept NoExchange/MK "emissivity: 1" "sed -i 's/^emissivity .*/emissivity = 1.0/' input.ini" "Time of operation"
accept NoExchange/MK "emissivity: 1.5" "sed -i 's/^emissivity .*/emissivity = 1.5/' input.ini" \
       "material 1 (A): $cut (given 1.50000E+00)"
rundir() { echo "$WORK/$(echo "$1" | tr -c 'A-Za-z0-9\n' '_')"; }
# outputs <same|differ> <label> <label>: the OUTPUT directories of two accepted rows, byte for byte
outputs() {
  local a b got
  a=$(rundir "$2")/OUTPUT; b=$(rundir "$3")/OUTPUT
  if [[ ! -s $a/field.tec || ! -s $b/field.tec ]]; then
    echo "[fast] FAIL: $2 / $3: no field.tec to compare"; fail=1; return
  fi
  if diff -rq "$a" "$b" > /dev/null; then got=same; else got=differ; fi
  if [[ $got == "$1" ]]; then
    echo "[fast] PASS: $2 / $3: the outputs $1"
  else
    echo "[fast] FAIL: $2 / $3: the outputs $got, expected $1"; fail=1
  fi
}
# logged <label> <text> <count>: the row's log holds <text> <count> times
logged() {
  local n
  n=$(grep -cF -- "$2" "$(rundir "$1")/log")
  if [[ $n -eq $3 ]]; then
    echo "[fast] PASS: $1: \"$2\" printed $n time(s)"
  else
    echo "[fast] FAIL: $1: \"$2\" printed $n time(s), expected $3"; fail=1
  fi
}
# warned <label> <count>: the row's log holds the cut warning <count> times
warned() { logged "$1" "$cut" "$2"; }
outputs same   "emissivity: left out" "emissivity: 0"
outputs differ "emissivity: 0"        "emissivity: 1"
outputs same   "emissivity: 1.5"      "emissivity: 1"
warned "emissivity: 1.5" 1
warned "emissivity: 1"   0
# Forward Euler with MUSCL above the limiter's step bound (0.5 van Leer, 2 - sqrt(2) van Albada, 4/7 Osher, 2/3 minmod;
# strict >): a warning at set-up, the run goes on; with irs = true an info line instead; at or below the bound and at
# first order no line. Doisneau/MK has no dt-max: the default 1e-4 binds (effective CFL ~0.14), so these rows test the
# text, not a divergence.
E="sed -i -e 's/^time-scheme .*/time-scheme = euler/' -e 's/^iter-threshold .*/iter-threshold = 20/' input.ini"
W='[WARNING] [ICE-Numerics] forward Euler with MUSCL'
EI='[INFO] [ICE-Numerics] forward Euler with MUSCL'
accept Doisneau/MK "euler + MUSCL: vanleer at 0.8" "$E" "$W (flux-limiter = vanleer);cfl = 8.000E-01 > 5.000E-01"
accept Doisneau/MK "euler + MUSCL: vanleer at 1/2" "$E && sed -i 's/^cfl .*/cfl = 0.5/' input.ini" "Time of operation"
accept Doisneau/MK "euler + MUSCL: vanalbada at 0.6" \
       "$E && sed -i -e 's/^flux-limiter .*/flux-limiter = vanalbada/' -e 's/^cfl .*/cfl = 0.6/' input.ini" \
       "$W (flux-limiter = vanalbada);cfl = 6.000E-01 > 5.858E-01"
accept Doisneau/MK "euler + MUSCL: osher at 0.6" \
       "$E && sed -i -e 's/^flux-limiter .*/flux-limiter = osher/' -e 's/^cfl .*/cfl = 0.6/' input.ini" \
       "$W (flux-limiter = osher);cfl = 6.000E-01 > 5.714E-01"
accept Doisneau/MK "euler + MUSCL: minmod at 0.6" \
       "$E && sed -i -e 's/^flux-limiter .*/flux-limiter = minmod/' -e 's/^cfl .*/cfl = 0.6/' input.ini" \
       "Time of operation"
accept Doisneau/MK "euler, first order, cfl 0.8" \
       "$E && sed -i 's/^space-reconstruction .*/space-reconstruction = first-order/' input.ini" "Time of operation"
accept Doisneau/MK "euler, first order, cfl 1.2" \
       "$E && sed -i -e 's/^space-reconstruction .*/space-reconstruction = first-order/' -e 's/^cfl .*/cfl = 1.2/' input.ini" \
       "Time of operation"
accept Doisneau/MK "euler + MUSCL + irs" "$E && sed -i '/^\[ICE-Numerics\]/a irs = true' input.ini" \
       "$EI (flux-limiter = vanleer);cfl = 8.000E-01 > 5.000E-01"
logged "euler + MUSCL: vanleer at 0.8"   "$W"  1
logged "euler + MUSCL: vanleer at 1/2"   "$W"  0
logged "euler + MUSCL: vanalbada at 0.6" "$W"  1
logged "euler + MUSCL: osher at 0.6"     "$W"  1
logged "euler + MUSCL: minmod at 0.6"    "$W"  0
logged "euler, first order, cfl 0.8"     "$W"  0
logged "euler, first order, cfl 1.2"     "$W"  0
logged "euler + MUSCL + irs"             "$EI" 1
logged "euler + MUSCL + irs"             "$W"  0
# emis_table <none|zerorow|value>: NoExchange/MK's material (cp 1000, density 2000, as its INI sets) as a table, with
# an Emissivity column of that constant value, or of 0.5 with a zero row at 1 K, or without the column
emis_table() {
  awk -v mode="$1" 'BEGIN {
    print "TITLE = \"Mass Thermodynamic Properties\""
    if (mode == "none") print "VARIABLES = \"Temperature\", \"Cp\", \"Density\", \"Enthalpy\""
    else print "VARIABLES = \"Temperature\", \"Cp\", \"Density\", \"Enthalpy\", \"Emissivity\""
    print "ZONE T=\"A\""; print "I=5000, F=POINT"
    for (T = 1; T <= 5000; T++) {
      if (mode == "none") printf "%.1f 1000.0 2000.0 %.1f\n", T, 1000*T
      else printf "%.1f 1000.0 2000.0 %.1f %s\n", T, 1000*T, (mode == "zerorow" ? (T == 1 ? "0.0" : "0.5") : mode)
    }
  }' > INPUT/properties.dat
}
accept NoExchange/MK "emissivity: 1 over a column of 0.8" \
       "emis_table 0.8 && sed -i 's/^emissivity .*/emissivity = 1.0/' input.ini" \
       "emissivity is given by input.ini, [ICE-Phase] 1.00000E+00, and by the Emissivity column"
accept NoExchange/MK "emissivity: 0 over a column of 0.8" "emis_table 0.8" \
       "emissivity is given by input.ini, [ICE-Phase] 0.00000E+00, and by the Emissivity column"
accept NoExchange/MK "emissivity: 0 beside a table without the column" "emis_table none" "Time of operation"
refuse NoExchange/MK "emissivity: a column zero on one row" "emis_table zerorow && $no_emis" \
       "Emissivity column: zero on some rows and not on others"
# The column is read: a column of 1 radiates as the key 1 beside the same table without it
accept NoExchange/MK "emissivity: a column of 1" "emis_table 1.0 && $no_emis" "emissivity from the table"
accept NoExchange/MK "emissivity: 1 beside a table without the column" \
       "emis_table none && sed -i 's/^emissivity .*/emissivity = 1.0/' input.ini" "Time of operation"
outputs same "emissivity: a column of 1" "emissivity: 1 beside a table without the column"
outputs same "emissivity: 1 over a column of 0.8" "emissivity: 1 beside a table without the column"
outputs same "emissivity: 0 over a column of 0.8" "emissivity: 0 beside a table without the column"
logged "solidification: T-melt of both files, equal" "the value of input.ini is used" 1
logged "solidification: - leaves T-melt to the line" "the value of input.ini is used" 0
refuse NoExchange/MK "emissivity: negative" "sed -i 's/^emissivity .*/emissivity = -0.5/' input.ini" \
       "emissivity must be >= 0"
# A step far above the stable one (cfl 1.5, dt-max 1e-3; the default dt-max 1e-4 would bind) leaves negative densities:
# floored by the conversion, the first one written, the count at the shell cadence and at the end; the run goes on
accept Doisneau/MK "negative density after the update: warned, run goes on" \
       "sed -i 's/^cfl .*/cfl = 1.5/; s/^iter-threshold .*/iter-threshold = 20/' input.ini && sed -i '/^\[ICE-Numerics\]/a dt-max = 1e-3' input.ini" \
       "negative density after the update, floored;negative densities floored after an update so far;negative densities floored after an update over the run"
logged "negative density after the update: warned, run goes on" "cut-overlap mesh" 0
refuse Refuse/MK   "divergence caught after the update" ":" \
       "invalid state after the update"

exit $fail
