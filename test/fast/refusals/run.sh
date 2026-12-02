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
#  not fit the Psat column or meet a vapour key set non-zero, a latent heat or
#  molar mass of 0 with no column to replace it, an evaporating material without
#  one of its six vapour quantities, a key given together with its
#  alias, a phase file whose materials or model tokens ICE cannot honour, a
#  mesh with flat cells, a cut-overlap mesh (boundary codes 105, 106 and the
#  cut file) with space-reconstruction = MUSCL, which this version solves at
#  first order only, or with implicit residual smoothing, a connection face on
#  it that is not whole or outside its owner, every cut file that does not fit
#  its mesh or BC file,
#  a probe variable no solution file names);
#  the last one diverges at run time (a NaN source in one cell) and must be
#  caught after the update. A solver that reports success on
#  any of these would let a harness read a broken run as a pass. There are
#  a hundred and nine refuse rows as written (the loop over the six vapour keys counted
#  once). Thirty-five accept rows go the
#  other way: an INI value equal to the table's must be accepted, the boiling
#  temperature must be read under either of its names, the vapour columns must be
#  read with the vapour keys left out or set to 0, the six vapour keys must be
#  accepted without a table, a solidifying material must be
#  read, reported and written with its frozen and nucleated fractions, and an
#  emissivity left out must act as 0 and one above 1 as 1, with a warning; an
#  Emissivity column must be read, a column of 1 radiating as the key 1; the drop's
#  internal heating and the boiling branch must be read and reported, from the
#  tokens, the [ICE-Physics] defaults or the table's Conductivity and Viscosity
#  columns, and accepted in an uncoupled run; forward Euler with MUSCL above its
#  limiter's step bound must run on with a warning (an info line with irs = true)
#  that gives cfl and the bound, at or below the bound and at first order (cfl
#  above 1 included) without one; the stored cut-overlap pairs must be read and
#  solved at first order.
#===============================================================================
set -uo pipefail

HERE=$(cd "$(dirname "$0")" && pwd)
ROOT=$(cd "$HERE/../../.." && pwd)
ICE_BIN=${ICE_BIN:-$ROOT/bin/ICE}
export KMP_STACKSIZE=${KMP_STACKSIZE:-100M}

if [[ ! -x $ICE_BIN ]]; then
  echo "[fast] no ICE binary at $ICE_BIN -- build first"; exit 1
fi

WORK=$HERE/work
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
    timeout 600 "$ICE_BIN" > log 2>&1 ); rc=$?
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
    timeout 600 "$ICE_BIN" > log 2>&1 ); rc=$?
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

refuse Doisneau/MK "unknown flux limiter"        "sed -i 's/^flux-limiter .*/flux-limiter = Bogus/' input.ini" \
       "flux-limiter must be one of;superbee"
refuse Refuse/MK   "unknown drag model"          "sed -i 's/^drag .*/drag = Bogus/' input.ini" \
       "drag must be one of;Schiller-Naumann"
refuse Refuse/MK   "drag not set (coupled run)"  "sed -i '/^drag /d' input.ini" \
       "drag is not set;Schiller-Naumann"
refuse Refuse/MK   "heat not set (coupled run)"  "sed -i '/^heat-transfer /d' input.ini" \
       "heat-transfer is not set;Kavanau-Drake"
# An inlet that takes its speed from the gas (401, 403) in a run without one (Doisneau/MK is 0-way)
refuse Doisneau/MK "inlet 401 without a gas"     "sed -i 's/ 402\$/ 401/' INPUT/part-bc.txt" \
       "takes its speed from the gas"
refuse Doisneau/MK "inlet 403 without a gas"     "sed -i 's/ 402\$/ 403/' INPUT/part-bc.txt" \
       "takes its speed from the gas"
# Cut-overlap meshes (105, 106 and the cut file): the stored pairs of test/Cut (make_pairs.py) are read, checked and
# solved at first order, MUSCL and implicit residual smoothing on them refused (smoothing switched on by a reading of
# input.ini during the run: test/fast/ini-error); a connection (101, 201) on a retired cell, on one side or on both, or
# on a face the cut file lists, refused (MK-periodic, G periodic, the cell (1, 1, 1) of G added as a retired cell, with
# or without the cell (15, 1, 1) across its periodic face, or as a cut cell whose face 1, the periodic face of record
# 1, is listed partly closed: the first check of the reader that the file meets; CutReaderUnit reads the same on files
# otherwise valid); a 106 record on a cell neither cut nor retired, and a family's copy of the BC file whose 105/106
# records are not family 1's, refused; one record of a chimera mesh recoded 105 or 106 (its payload that of a 102) is
# a file mixing the two overset couplings
accept Cut/MK-box  "cut-overlap mesh: read and solved" ":" \
       " Cut-overlap, INPUT/part-cut.txt: 172 cut cells, 72 groups, 80 retired cells, 858 pieces, 452 faces listed;Time of operation"
accept Cut/MK-thin "cut-overlap 2-D mesh: read and solved" ":" \
       " Cut-overlap, INPUT/part-cut.txt: 22 cut cells, 13 groups, 20 retired cells, 50 pieces, 84 faces listed;Time of operation"
accept Cut/MK-side "cut-overlap mesh with 106 faces: read and solved" ":" \
       " Cut-overlap, INPUT/part-cut.txt: 144 cut cells, 144 groups, 432 retired cells, 576 pieces, 456 faces listed;Time of operation"
accept Cut/MK-periodic "cut-overlap mesh, the cut block periodic: read and solved" ":" \
       " Cut-overlap, INPUT/part-cut.txt: 172 cut cells, 72 groups, 80 retired cells, 858 pieces, 452 faces listed;Time of operation"
refuse_lines Cut/MK-box "cut-overlap: MUSCL" "sed -i 's/^space-reconstruction .*/space-reconstruction = MUSCL/' input.ini" \
       "[ERROR] ICE: space-reconstruction = MUSCL on a mesh with cut-overlap boundaries (105/106) is not supported by this version: use first-order"
refuse_lines Cut/MK-box "cut-overlap: implicit residual smoothing" \
       "sed -i 's/^time-accurate .*/time-accurate = false/' input.ini && sed -i '/^\\[ICE-Numerics\\]/a irs = true' input.ini" \
       "[ERROR] ICE: [ICE-Numerics] irs = true on a mesh with cut-overlap boundaries (105/106) is not supported by this version: set irs = false"
refuse_lines Cut/MK-periodic "cut-overlap: a connection on a retired cell" \
       "awk '/^CELLS/ {\$2 = \$2 + 1; print; print \"1 1 1 1 2 0 0.0 0.0 0.0 0.0\"; next} {print}' INPUT/part-cut.txt > c && mv c INPUT/part-cut.txt" \
       "[ERROR] ICE: INPUT/part-bc.txt record 1 (code 201) joins the retired cell (block 1, cell 1 1 1) to the cell (block 1, cell 15 1 1): the cut region of a cut block may not reach a connection or periodic face of that block in this version"
# two cells that no other connection reaches (G is periodic in i, j and k): records 66 and 210 join them, nothing else
refuse_lines Cut/MK-periodic "cut-overlap: a connection joining two retired cells" \
       "awk '/^CELLS/ {\$2 = \$2 + 2; print; print \"1 1 6 6 2 0 0.0 0.0 0.0 0.0\"; print \"1 15 6 6 2 0 0.0 0.0 0.0 0.0\"; next} {print}' INPUT/part-cut.txt > c && mv c INPUT/part-cut.txt" \
       "[ERROR] ICE: INPUT/part-bc.txt record 66 (code 201) joins the retired cells (block 1, cell 1 6 6) and (block 1, cell 15 6 6): the cut region of a cut block may not reach a connection or periodic face of that block in this version"
refuse_lines Cut/MK-periodic "cut-overlap: a connection face the cut file lists" \
       "awk '/^CELLS/ {\$2 = \$2 + 1; print; print \"1 1 1 1 1 0 5.787E-04 0.0 0.0 0.0\"; next} /^FACES/ {\$2 = \$2 + 1; print; print \"1 1 0 1 1 3.0E-03 0.0 0.0 0.0 0.0 0.0\"; next} {print}' INPUT/part-cut.txt > c && mv c INPUT/part-cut.txt" \
       "[ERROR] ICE: INPUT/part-bc.txt record 1 (code 201): face 1 of the cell (block 1, cell 1 1 1), which INPUT/part-cut.txt lists (FACES): a connection takes whole faces"
# MK-side's record 6, a symmetry face of an active cell of G, made a 106 with the donors of its first 106 (record 241)
refuse_lines Cut/MK-side "cut-overlap: a 106 record on an active cell" \
       "awk 'NR == FNR {if (FNR >= 242 && FNR <= 258) d = d \$0 \"\\n\"; next} FNR == 6 {print \"       1       1       6       1       1     106\"; printf \"%s\", d; next} {print}' INPUT/part-bc.txt INPUT/part-bc.txt > b && mv b INPUT/part-bc.txt" \
       "[ERROR] ICE: INPUT/part-bc.txt record 6 (code 106): its cell (block 1, cell 1 6 1) is neither cut nor retired: a face inside the owner is a face of a cut or a retired cell"
# MK-box with two families (test/Cut/families.py), family 2's copy of the BC file with a 300 at family 1's first 105
refuse_lines Cut/MK-box "cut-overlap: a family's copy without family 1's 105" "python3 -B $ROOT/test/Cut/families.py . 2 2:1009:300" \
       "[ERROR] ICE: INPUT/part-bc.txt record 2281, of family 2's copy, has code 300 where record 2017, of family 1's, has 105: every family's copy holds the cut-overlap records (105/106) of family 1's"
refuse_lines Doisneau/IG-chimera "chimera and cut-overlap records: 105" "sed -i '0,/ 102\$/s// 105/' INPUT/part-bc.txt" \
       "[ERROR] ICE: INPUT/part-bc.txt holds both chimera (102) and cut-overlap (105/106) records"
refuse_lines Doisneau/IG-chimera "chimera and cut-overlap records: 106" "sed -i '0,/ 102\$/s// 106/' INPUT/part-bc.txt" \
       "[ERROR] ICE: INPUT/part-bc.txt holds both chimera (102) and cut-overlap (105/106) records"
refuse_lines Cut/MK-box "chimera and cut-overlap records: 102" "sed -i '0,/ 105\$/s// 102/' INPUT/part-bc.txt" \
       "[ERROR] ICE: INPUT/part-bc.txt holds both chimera (102) and cut-overlap (105/106) records"
refuse_lines Cut/MK-box "cut-overlap: two grid levels" "printf '\n[ICE-Multigrid]\nlevels = 2\n' >> input.ini" \
       "[ERROR] ICE: [ICE-Multigrid] levels = 2 with cut-overlap boundaries (105/106): a cut-overlap mesh runs on one grid level (set levels = 1)"
refuse_lines Cut/MK-box "cut-overlap: the cut file missing" "rm INPUT/part-cut.txt" \
       "[ERROR] ICE: INPUT/part-bc.txt holds cut-overlap records (105/106) but INPUT/part-cut.txt is missing"
refuse_lines Doisneau/MK "cut-overlap: a cut file beside no 105/106 record" "cp $ROOT/test/Cut/MK-box/INPUT/part-cut.txt INPUT/" \
       "[ERROR] ICE: INPUT/part-cut.txt is present but INPUT/part-bc.txt holds no cut-overlap record (105/106)"
refuse_lines Cut/MK-box "cut-overlap: format version 2" "sed -i '1s/ 1\$/ 2/' INPUT/part-cut.txt" \
       "[ERROR] ICE: INPUT/part-cut.txt line 1: format version 2, and this version reads CUT 1"
refuse_lines Cut/MK-box "cut-overlap: a cell index past the block" "awk 'NR == 6 {\$2 = 16} {print}' INPUT/part-cut.txt > c && mv c INPUT/part-cut.txt" \
       "[ERROR] ICE: INPUT/part-cut.txt line 6 (CELLS): the cell (block 1, cell 16 4 4) is not a cell of the mesh"
# The first piece of cut cell (7, 4, 4), of G's cells 1/12 m wide, moved by 1e-8 h^2 = 1e-8/144 m2: ten times the
# tolerance, whatever the size of the piece
refuse_lines Cut/MK-box "cut-overlap: a cut cell that does not close" \
       "awk 'NR == 784 {\$10 = sprintf(\"%.16E\", \$10 - 1e-8/144)} {print}' INPUT/part-cut.txt > c && mv c INPUT/part-cut.txt" \
       "[ERROR] ICE: INPUT/part-cut.txt: cut cell (block 1, cell 7 4 4) does not close: |open faces - pieces| = 1.000E-08 h^2 > 1e-9 h^2"
refuse_lines Cut/MK-box "cut-overlap: an open volume above the cell's" \
       "awk 'NR == 6 {\$7 = \"1.0E-03\"} {print}' INPUT/part-cut.txt > c && mv c INPUT/part-cut.txt" \
       "[ERROR] ICE: INPUT/part-cut.txt: cut cell (block 1, cell 7 4 4): open volume 1.000E-03 above the volume of the cell, 5.787E-04, by 7.280E-01 of it, more than 1e-9"
refuse_lines Cut/MK-box "cut-overlap: a group two cells apart" "awk 'NR == 48 {\$3 = 2} {print}' INPUT/part-cut.txt > c && mv c INPUT/part-cut.txt" \
       "[ERROR] ICE: INPUT/part-cut.txt: group 1 is not two face neighbours with one small cut cell"
refuse_lines Cut/MK-box "cut-overlap: a 105 donor that is retired" \
       "awk 'NR == 1011 {\$2 = 8; \$3 = 5; \$4 = 5} {print}' INPUT/part-bc.txt > c && mv c INPUT/part-bc.txt" \
       "[ERROR] ICE: INPUT/part-bc.txt record 1009 (code 105): donor (block 1, cell 8 5 5) is a retired cell, or a group member that is not its holder"
refuse_lines Cut/MK-side "cut-overlap: a 106 donor in an edge ghost cell" \
       "awk 'NR == 243 {\$2 = 0; \$3 = 0} {print}' INPUT/part-bc.txt > c && mv c INPUT/part-bc.txt" \
       "[ERROR] ICE: INPUT/part-bc.txt record 241 (code 106): donor (block 2, cell 0 0 1) is neither an interior cell of block 2 nor a ghost cell of its first layer across one face, the only ghost cells ICE fills"
refuse_lines Cut/MK-box "cut-overlap: a donor of a retired cell in an edge ghost cell" \
       "awk 'NR == 1644 {\$2 = 0; \$3 = 0} {print}' INPUT/part-cut.txt > c && mv c INPUT/part-cut.txt" \
       "[ERROR] ICE: INPUT/part-cut.txt RETIRED cell (block 1, cell 8 5 5): donor (block 2, cell 0 0 1) is neither an interior cell of block 2 nor a ghost cell of its first layer across one face, the only ghost cells ICE fills"
# Chained pairs: H also the cut block of a pair (1, 2), its cell (1, 1, 1) a cut cell (0.675 of it open, faces whole),
# and the first donor of the retired cell (8, 5, 5) of G moved to H's ghost cell (0, 1, 1) across that cell's face
refuse_lines Cut/MK-box "cut-overlap: a donor ghost cell of a cut cell (chained pairs)" \
       "awk 'NR == 3 {\$2 = 2} NR == 5 {\$2 = \$2 + 1} NR == 1644 {\$2 = 0} {print} NR == 4 {print \"1 2 8.0E-01 0\"} NR == 5 {print \"2 1 1 1 1 0 2.0E-04 0.3033333333333333 0.3233333333333333 0.3433333333333333\"}' INPUT/part-cut.txt > c && mv c INPUT/part-cut.txt" \
       "[ERROR] ICE: INPUT/part-cut.txt line 1646 (RETIRED): the donor (block 2, cell 0 1 1) of the retired cell (block 1, cell 8 5 5) is a ghost cell of the cut or retired cell (block 2, cell 1 1 1): a donor beside the cut region of another pair (chained pairs) is not read in this version"
# The same for a 106 record: MK-side, H also the cut block of a pair (1, 2), its cell (1, 1, 1) a cut cell (0.67 of it
# open, faces whole), beside H's ghost cell (1, 0, 1), a second-layer donor of the 106 record of G's cell (1, 1, 1)
refuse_lines Cut/MK-side "cut-overlap: a 106 donor ghost cell of a cut cell (chained pairs)" \
       "awk 'NR == 3 {\$2 = 2} NR == 5 {\$2 = \$2 + 1} {print} NR == 4 {print \"1 2 8.0E-01 0\"} NR == 5 {print \"2 1 1 1 1 0 2.0E-04 0.0333333333333333 0.0335714285714286 0.0333333333333333\"}' INPUT/part-cut.txt > c && mv c INPUT/part-cut.txt" \
       "[ERROR] ICE: INPUT/part-bc.txt record 241 (code 106): donor (block 2, cell 1 0 1) is a ghost cell of the cut or retired cell (block 2, cell 1 1 1): a donor beside the cut region of another pair (chained pairs) is not read in this version"
# The rest of the file's rules, one row each: every cell listed in a cut block, once, a retired one in no group and
# with its RETIRED lines, a group of two cells, every face listed once and a face of a cut or retired cell, every face
# between a retired cell and an active or cut one listed closed, a piece on a 105 face of its owner cell, the weights of
# the retired cells and of the ghost layers in [0, 1] (above 0 for a 105) and summing to 1. A cut-overlap run on more
# than one MPI rank stops at set-up as well: that refusal has no row here, as this runner starts ICE on one rank
refuse_lines Cut/MK-box "cut-overlap: a cell in a block that is no cut block" \
       "awk 'NR == 6 {\$1 = 2} {print}' INPUT/part-cut.txt > c && mv c INPUT/part-cut.txt" \
       "[ERROR] ICE: INPUT/part-cut.txt line 6 (CELLS): the cell (block 2, cell 7 4 4) is in block 2, the cut block of no pair of PAIRS"
refuse_lines Cut/MK-box "cut-overlap: a cell listed twice" \
       "awk 'NR == 6 {keep = \$0} NR == 7 {\$0 = keep} {print}' INPUT/part-cut.txt > c && mv c INPUT/part-cut.txt" \
       "[ERROR] ICE: INPUT/part-cut.txt line 7 (CELLS): the cell (block 1, cell 7 4 4) is listed twice"
refuse_lines Cut/MK-box "cut-overlap: a retired cell in a group" \
       "awk 'NR == 62 {\$6 = 999} {print}' INPUT/part-cut.txt > c && mv c INPUT/part-cut.txt" \
       "[ERROR] ICE: INPUT/part-cut.txt line 62 (CELLS): the retired cell (block 1, cell 8 5 5) is in a group"
refuse_lines Cut/MK-box "cut-overlap: a group of one cell" \
       "awk 'NR == 54 {\$6 = 0} {print}' INPUT/part-cut.txt > c && mv c INPUT/part-cut.txt" \
       "[ERROR] ICE: INPUT/part-cut.txt: group 1 is not two face neighbours with one small cut cell"
refuse_lines Cut/MK-box "cut-overlap: a group of three cells" \
       "awk 'NR == 6 {\$6 = 1} {print}' INPUT/part-cut.txt > c && mv c INPUT/part-cut.txt" \
       "[ERROR] ICE: INPUT/part-cut.txt: group 1 is not two face neighbours with one small cut cell"
refuse_lines Cut/MK-box "cut-overlap: a face listed twice" \
       "awk 'NR == 331 {keep = \$0} NR == 332 {\$0 = keep} {print}' INPUT/part-cut.txt > c && mv c INPUT/part-cut.txt" \
       "[ERROR] ICE: INPUT/part-cut.txt line 332 (FACES): the face (block 1, cell 7 4 4, direction 1) is listed twice"
refuse_lines Cut/MK-box "cut-overlap: a face of no cut or retired cell" \
       "awk 'NR == 331 {\$3 = 1; \$4 = 1; \$5 = 1} {print}' INPUT/part-cut.txt > c && mv c INPUT/part-cut.txt" \
       "[ERROR] ICE: INPUT/part-cut.txt line 331 (FACES): the face (block 1, cell 1 1 1, direction 1) is a face of no cut or retired cell"
refuse_lines Cut/MK-box "cut-overlap: a face of a retired cell not listed" \
       "awk 'NR == 373 {next} /^FACES/ {\$2 = \$2 - 1} {print}' INPUT/part-cut.txt > c && mv c INPUT/part-cut.txt" \
       "[ERROR] ICE: INPUT/part-cut.txt: the face (block 1, cell 7 5 5, direction 1) between the retired cell (block 1, cell 8 5 5) and the cell (block 1, cell 7 5 5) is not listed: a face between a retired cell and an active or cut one is listed, closed"
refuse_lines Cut/MK-box "cut-overlap: a face of a retired cell listed open" \
       "awk 'NR == 373 {\$6 = \"1.0E-04\"} {print}' INPUT/part-cut.txt > c && mv c INPUT/part-cut.txt" \
       "[ERROR] ICE: INPUT/part-cut.txt: the face (block 1, cell 7 5 5, direction 1) between the retired cell (block 1, cell 8 5 5) and the cell (block 1, cell 7 5 5) is listed open: a face between a retired cell and an active or cut one is listed, closed"
refuse_lines Cut/MK-box "cut-overlap: a piece on a face that is not a 105 face" \
       "awk 'NR == 784 {\$5 = 2} {print}' INPUT/part-cut.txt > c && mv c INPUT/part-cut.txt" \
       "[ERROR] ICE: INPUT/part-cut.txt line 784 (PIECES): the owner cell (block 2, cell 1 1 1) holds no 105 record on its face 2"
refuse_lines Cut/MK-box "cut-overlap: a retired cell without its RETIRED lines" \
       "awk '/^RETIRED/ {\$2 = \$2 - 1} {print}' INPUT/part-cut.txt > c && mv c INPUT/part-cut.txt" \
       "[ERROR] ICE: INPUT/part-cut.txt: the retired cell (block 1, cell 12 8 8) has no line in RETIRED"
refuse_lines Cut/MK-box "cut-overlap: RETIRED weights that do not sum to 1" \
       "awk 'NR == 1644 {\$5 = sprintf(\"%.16E\", \$5 + 1e-9)} {print}' INPUT/part-cut.txt > c && mv c INPUT/part-cut.txt" \
       "[ERROR] ICE: INPUT/part-cut.txt line 1651 (RETIRED): the weights of the retired cell (block 1, cell 8 5 5) sum to 1 + 1.000E-09, not to 1 within 1e-12"
refuse_lines Cut/MK-box "cut-overlap: a RETIRED weight outside [0, 1]" \
       "awk 'NR == 1644 {\$5 = \"-0.5\"} {print}' INPUT/part-cut.txt > c && mv c INPUT/part-cut.txt" \
       "[ERROR] ICE: INPUT/part-cut.txt line 1644 (RETIRED): a weight of the retired cell (block 1, cell 8 5 5) is -5.000E-01, not in [0, 1]"
refuse_lines Cut/MK-box "cut-overlap: 105 weights that do not sum to 1" \
       "awk 'NR == 1011 {\$5 = sprintf(\"%.16E\", \$5 + 1e-9)} {print}' INPUT/part-bc.txt > c && mv c INPUT/part-bc.txt" \
       "[ERROR] ICE: INPUT/part-bc.txt record 1009 (code 105): the weights of ghost layer 1 sum to 1 + 1.000E-09, not to 1 within 1e-12"
refuse_lines Cut/MK-box "cut-overlap: a 105 weight that is not positive" \
       "awk 'NR == 1011 {\$5 = \"0.0\"} {print}' INPUT/part-bc.txt > c && mv c INPUT/part-bc.txt" \
       "[ERROR] ICE: INPUT/part-bc.txt record 1009 (code 105): the weight of donor (block 1, cell 6 4 4) is 0.000E+00, not positive"
refuse_lines Cut/MK-side "cut-overlap: a 106 weight outside [0, 1]" \
       "awk 'NR == 243 {\$5 = \"1.5\"} {print}' INPUT/part-bc.txt > c && mv c INPUT/part-bc.txt" \
       "[ERROR] ICE: INPUT/part-bc.txt record 241 (code 106): the weight of donor (block 2, cell 1 1 1) is 1.500E+00, not in [0, 1]"
# A probe variable no solution file names: stopped at set-up, the names accepted listed with the pressures per closure
# (an MK family has no P)
refuse Doisneau/MK "probes: an unknown variable" \
       "sed -i 's/^iter-threshold .*/iter-threshold = 20/' input.ini && printf '\n[ICE-Probes]\nprobe1 = pr\n\n[pr]\nvariables = rho_p1 bogus\nindex-position = 1 1 1 1\nditer = 1\n' >> input.ini" \
       'unknown variable "bogus";P_p<n> for an IG family;P11_p<n> P12_p<n> P13_p<n> P22_p<n> P23_p<n> P33_p<n> for an AG family'
refuse Doisneau/MK "probes: P_p1 on an MK family" \
       "sed -i 's/^iter-threshold .*/iter-threshold = 20/' input.ini && printf '\n[ICE-Probes]\nprobe1 = pr\n\n[pr]\nvariables = P_p1\nindex-position = 1 1 1 1\nditer = 1\n' >> input.ini" \
       'unknown variable "P_p1"'
# Binary Tecplot in a build without TecIO (CTest passes the build's USE_TECIO as ICE_USE_TECIO): refused at set-up, not
# at the first write of a solution (here after 20 iterations) or at the read of a part-ic.szplt. A TecIO build reads and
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
       "python3 -c \"L=open('INPUT/part-ic.tec').read().split(chr(10)); z=[n for n,l in enumerate(L) if 'ZONE' in l][0]; d=dict(t.split('=') for t in L[z].replace(' ','').split(',') if t[:2] in ('I=','J=','K=')); I,J,K=int(d['I']),int(d['J']),int(d['K']); b=z+1+I*J*K; [L.__setitem__(b+(k*J+1)*I+i, L[b+k*J*I+i]) for k in range(K) for i in range(5,I)]; open('INPUT/part-ic.tec','w').write(chr(10).join(L))\"" \
       "cell 6 1 1: turned over or flat"
refuse Refuse/MK   "heat Chang points to JAXA3"  "sed -i 's/^heat-transfer .*/heat-transfer = Chang/' input.ini" \
       "Chang is now JAXA3;Mach-corrected law is JAXA4;- JAXA4"
# The property table (Doisneau/MK ships one, cp 1500, density 2000, and sets neither key in the INI)
refuse Doisneau/MK "table: two zones for one material" "sed -n '3,\$p' INPUT/part-properties.dat > t && cat t >> INPUT/part-properties.dat && rm t" \
       "one zone expected;expected: VARIABLES"
refuse Doisneau/MK "table: no VARIABLES line" "sed -i '/VARIABLES/d' INPUT/part-properties.dat" \
       "not a Tecplot table ORION can read;VARIABLES header not found"
refuse Doisneau/MK "table: both enthalpy columns" "sed -i 's/\"Enthalpy\"/\"Enthalpy\", \"Enthalpy_abs\"/' INPUT/part-properties.dat && awk 'NR<=4{print;next}{print \$0, \$4}' INPUT/part-properties.dat > t && mv t INPUT/part-properties.dat" \
       "the enthalpy datum is ambiguous"
refuse Doisneau/MK "table: a short row" "sed -i '104s/ [^ ]*$//' INPUT/part-properties.dat" \
       "not a Tecplot table ORION can read;unexpected end of file"
refuse Doisneau/MK "table: relative enthalpy with an offset" "awk 'NR<=4{print;next}{\$4=\$4+1e5;print}' INPUT/part-properties.dat > t && mv t INPUT/part-properties.dat" \
       "relative \"Enthalpy\" column with an offset"
refuse Doisneau/MK "table: rows in degrees Celsius" "sed -i 's/\"Enthalpy\"/\"Enthalpy_abs\"/' INPUT/part-properties.dat && awk 'NR<=4{print;next}{\$1=\$1-273;\$4=\$4-409500;print}' INPUT/part-properties.dat > t && mv t INPUT/part-properties.dat" \
       "a temperature below 0 K"
refuse Doisneau/MK "table: rows half a kelvin off the nodes" "awk 'NR<=4{print;next}{\$1=\$1+0.5;print}' INPUT/part-properties.dat > t && mv t INPUT/part-properties.dat" \
       "rows not on consecutive integer kelvins"
refuse Doisneau/MK "table: INI density against a constant column" "sed -i '/^heat-transfer/a density = 2700' input.ini" \
       "density = 2.70000E+03 differs from the table"
refuse Doisneau/MK "table: INI cp against a varying column" \
       "python3 -c \"L=open('INPUT/part-properties.dat').read().split(chr(10))[:4]; L+=['%.1f %.10g 2000.0 %.10g' % (T, 1500+0.1*T, 1500*T+0.05*T*T) for T in range(1, 5001)]; open('INPUT/part-properties.dat','w').write(chr(10).join(L)+chr(10))\" && sed -i '/^heat-transfer/a specific-heat = 1500' input.ini" \
       "specific-heat is set but the table"
refuse Doisneau/MK "table: text after the last row" "echo END >> INPUT/part-properties.dat" \
       "not a Tecplot table ORION can read"
refuse Doisneau/MK "table: fewer rows announced than held" "sed -i 's/^I=5000,/I=4999,/' INPUT/part-properties.dat" \
       "not a Tecplot table ORION can read"
refuse Doisneau/MK "table: more rows announced than held" "sed -i 's/^I=5000,/I=5001,/' INPUT/part-properties.dat" \
       "not a Tecplot table ORION can read;unexpected end of file"
refuse Doisneau/MK "table: a value that is not a number" "sed -i '1000s/ [^ ]*\$/ abc/' INPUT/part-properties.dat" \
       "not a Tecplot table ORION can read;invalid numeric token"
# ORION reads the numbers of a zone as one stream: a row with a number more, a second line of nodes (J=2), and rows
# without F=POINT (BLOCK packing, Tecplot's default: the columns come out mixed) must not be read as a table
refuse Doisneau/MK "table: a row with a number more" "sed -i '104s/\$/ 7.0/' INPUT/part-properties.dat" \
       "not a Tecplot table ORION can read"
refuse Doisneau/MK "table: two lines of nodes (J=2)" "sed -i 's/^I=5000, F=POINT/I=5000, J=2, F=POINT/' INPUT/part-properties.dat" \
       "not a Tecplot table ORION can read;unexpected end of file"
refuse Doisneau/MK "table: rows without F=POINT" "sed -i 's/^I=5000, F=POINT/I=5000/' INPUT/part-properties.dat" \
       "rows not on consecutive integer kelvins"
accept Doisneau/MK "table: BLOCK packing" \
       "python3 -c \"L=open('INPUT/part-properties.dat').read().split(chr(10)); R=[l.split() for l in L[4:] if l.strip()]; L=L[:3]+['I=%d, DATAPACKING=BLOCK' % len(R)]+[r[c] for c in range(4) for r in R]; open('INPUT/part-properties.dat','w').write(chr(10).join(L)+chr(10))\" && sed -i 's/^iter-threshold .*/iter-threshold = 20/' input.ini" \
       "condensed properties: INPUT/part-properties.dat, 5000 rows"
accept Doisneau/MK "table: INI density equal to the constant column" \
       "sed -i '/^heat-transfer/a density = 2000' input.ini && sed -i 's/^iter-threshold .*/iter-threshold = 20/' input.ini" \
       "material 1: density 2.00000E+03 (constant)"
# Refuse/MK and NoExchange/MK are coupled, so their evaporation model is read. psat_table writes
# their material (cp 1000, density 2000, as their INIs set) as a table with a Psat column: 1e6 - T Pa
# ("decreasing"), T Pa ("linear", 0.03 atm at the default boiling temperature, 2792 K) or
# 101.325 T Pa ("1atm", one atmosphere at 1000 K)
psat_table() {
  awk -v mode="$1" 'BEGIN {
    print "TITLE = \"Mass Thermodynamic Properties\""
    print "VARIABLES = \"Temperature\", \"Cp\", \"Density\", \"Enthalpy\", \"Psat\""
    print "ZONE T=\"A\""; print "I=5000, F=POINT"
    for (T = 1; T <= 5000; T++) printf "%.1f 1000.0 2000.0 %.1f %.6e\n", T, 1000*T, \
      (mode == "decreasing" ? 1e6 - T : (mode == "1atm" ? 101.325*T : T))
  }' > INPUT/part-properties.dat
}
evap_on="sed -i '/^heat-transfer/a evaporation = CEM' input.ini"
refuse Refuse/MK   "Psat: decreasing, with evaporation" "psat_table decreasing && $evap_on" \
       "Psat column: a pressure that decreases with T"
refuse Refuse/MK   "Psat: far from 1 atm at the boiling temperature" "psat_table linear && $evap_on" \
       "Psat column: psat(boiling-temperature) is not within a factor 2 of boiling-pressure"
# Tboil is the alias of boiling-temperature (IGLOO's name): one or the other, even with equal values.
# Without the alias Tboil is an unknown key: the run stops, but not with this text.
refuse Doisneau/MK "boiling temperature: key and alias both given" \
       "sed -i '/^heat-transfer/a boiling-temperature = 373.15\nTboil = 373.15' input.ini" \
       "give boiling-temperature or its alias Tboil, not both"
# The alias is read, not only accepted: the "1atm" column gives 1.2 atm at 1200 K under either name,
# and at the default 2792 K (2.792 atm) the run would be refused. vapour_rest gives the other vapour keys an
# evaporating material needs: Lv = Ru 1200 / Mv, the Clausius-Clapeyron slope of the column at 1200 K.
vapour_rest="sed -i '/^heat-transfer/a latent-heat = 5.538e5\nvapour-molar-mass = 18.015\nvapour-specific-heat = 0\nlewis-number = 1\nvapour-mass-fraction = 0' input.ini"
accept NoExchange/MK "boiling temperature: key read" \
       "psat_table 1atm && $evap_on && $vapour_rest && sed -i '/^heat-transfer/a boiling-temperature = 1200' input.ini" \
       "psat(boiling-temperature) = 1.20000E+00 atm"
accept NoExchange/MK "boiling temperature: alias Tboil read" \
       "psat_table 1atm && $evap_on && $vapour_rest && sed -i '/^heat-transfer/a Tboil = 1200' input.ini" \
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
  }' > INPUT/part-properties.dat
}
tb1200="sed -i '/^heat-transfer/a boiling-temperature = 1200' input.ini"
refuse Refuse/MK   "vapour: Lv in kJ/kg" "vapour_table kJ && $evap_on && $tb1200" \
       "not the slope of the Psat column"
refuse Refuse/MK   "vapour: latent-heat beside an Lv column" \
       "vapour_table consistent && $evap_on && $tb1200 && sed -i '/^heat-transfer/a latent-heat = 2.26e6' input.ini" \
       "latent-heat = 2.26000E+06 is set and the table gives the Lv column"
refuse Refuse/MK   "vapour: the columns without Psat" "vapour_table nopsat && $evap_on && $tb1200" \
       "vapour columns without a Psat column"
refuse Refuse/MK   "vapour: latent-heat = 0 without an Lv column" \
       "psat_table 1atm && $evap_on && $tb1200 && sed -i '/^heat-transfer/a latent-heat = 0' input.ini" \
       "latent-heat = 0 needs an Lv column in the property table"
refuse Refuse/MK   "vapour: an Lv column without Mv, the key unset" "vapour_table nomv && $evap_on && $tb1200" \
       "an Lv column without an Mv column"
refuse Refuse/MK   "vapour: an Lv column without Mv, the key 0" \
       "vapour_table nomv && $evap_on && $tb1200 && sed -i '/^heat-transfer/a vapour-molar-mass = 0' input.ini" \
       "an Lv column without an Mv column"
le_y="sed -i '/^heat-transfer/a lewis-number = 1\nvapour-mass-fraction = 0' input.ini"
accept NoExchange/MK "vapour: the columns read" "vapour_table consistent && $evap_on && $tb1200 && $le_y" \
       "vapour data from the table;Lv(298.15 K) = 1.37605E+05;Mv = 1.80150E+01"
accept NoExchange/MK "vapour: 0 beside the columns" \
       "vapour_table consistent && $evap_on && $tb1200 && $le_y && sed -i '/^heat-transfer/a latent-heat = 0\nvapour-molar-mass = 0' input.ini" \
       "vapour data from the table;Lv(298.15 K) = 1.37605E+05"
# An evaporating material gives every vapour quantity, by key or column, as IGLOO requires; no table here, so the
# saturation curve comes from the keys. vapour_keys [<key>]: water's six vapour keys, or all but <key>.
vapour_keys() {
  local line
  for line in "latent-heat = 2.26e6" "vapour-molar-mass = 18.015" "vapour-specific-heat = 0" \
              "boiling-temperature = 373.15" "lewis-number = 1" "vapour-mass-fraction = 0"; do
    [[ ${line%% =*} == "${1:-}" ]] || sed -i "/^heat-transfer/a $line" input.ini
  done
}
for key in latent-heat vapour-molar-mass vapour-specific-heat boiling-temperature lewis-number vapour-mass-fraction; do
  refuse NoExchange/MK "vapour: evaporation without $key" "$evap_on && vapour_keys $key" "evaporation requires $key"
done
accept NoExchange/MK "vapour: the six keys given" "$evap_on && vapour_keys" "Time of operation"
# boiling-pressure: water's 373.15 K given at 2e5 Pa is folded into the one-atmosphere anchor (354.767 K on its
# Clausius-Clapeyron line); a Psat column is checked against it ("1atm" gives 1.2 atm at 1200 K, 0.405 of 3e5 Pa)
bp="sed -i '/^heat-transfer/a boiling-pressure = 2e5' input.ini"
accept NoExchange/MK "boiling pressure: the anchor at one atmosphere" "$evap_on && vapour_keys && $bp" \
       "at boiling-pressure  2.00000E+05 Pa: Clausius-Clapeyron through  3.54767E+02 K at one atmosphere"
refuse NoExchange/MK "boiling pressure: the Psat column checked against it" \
       "psat_table 1atm && $evap_on && $vapour_rest && $tb1200 && sed -i '/^heat-transfer/a boiling-pressure = 3e5' input.ini" \
       "Psat column: psat(boiling-temperature) is not within a factor 2 of boiling-pressure"
refuse NoExchange/MK "boiling pressure: not positive" "$evap_on && vapour_keys && sed -i '/^heat-transfer/a boiling-pressure = 0' input.ini" \
       "boiling-pressure must be > 0"
# Materials come from the phase file: "<name> <groups> [key=value ...]" per line. two_mat declares
# a second material and a second family; the tokens are read for every material, coupled or not.
two_mat="printf 'condensed-dispersed phase\nA 1\nB 1\n' > INPUT/part-phase.txt && printf '\n[ICE-Family2]\nclosure = MK\n' >> input.ini"
tokens() { printf 'condensed-dispersed phase\nA 1 %s\n' "$1" > INPUT/part-phase.txt; }
refuse Doisneau/MK "materials: more populations than families" \
       "printf 'condensed-dispersed phase\nA 1\nB 1\n' > INPUT/part-phase.txt" \
       "declares 2 populations over 2 materials, but [ICE-Family*] defines 1 families"
refuse Doisneau/MK "materials: two materials without a table" "$two_mat && rm INPUT/part-properties.dat" \
       "absent, and 2 materials need it, one zone each"
refuse Doisneau/MK "materials: one table zone for two materials" "$two_mat" \
       "2 zones expected (one per material)"
refuse Doisneau/MK "materials: a vector of the wrong length" \
       "sed -i '/^heat-transfer/a latent-heat = 1e6 2e6' input.ini" \
       "latent-heat carries 2 values for 1 material(s)"
refuse Doisneau/MK "tokens: an unknown evaporation model" "tokens evaporation=LEB" \
       "Wrong evaporation model input ---> LEB;Choose one of the following"
refuse Doisneau/MK "tokens: an unknown combustion model" "tokens combustion=Gallier" \
       "Wrong combustion input ---> Gallier;- none;- direct;- Beckstead"
# Solidification, from the tokens as IGLOO reads them; "valid" is the solid-box material's line
valid='solidification=on h-fus=1.07e6 cp-solid=600'
accept Doisneau/MK "solidification: read and reported" "tokens '$valid' && sed -i 's/^iter-threshold .*/iter-threshold = 20/' input.ini" \
       " - Solid   --> material 1 (A)"
solid_out=$WORK/$(echo "solidification: read and reported" | tr -c 'A-Za-z0-9\n' '_')/OUTPUT/part-field.tec
# The names are quoted or bare, spaced or not, by the writer in use
if grep -qE 'n_p1"? *"?f_p1"? *"?chi_p1' "$solid_out" 2>/dev/null; then
  echo "[fast] PASS: solidification: f_p1 and chi_p1 follow n_p1 in the output"
else
  echo "[fast] FAIL: solidification: the output does not name f_p1 and chi_p1 after n_p1"; fail=1
fi
refuse Doisneau/MK "solidification: a value that is not on/off" "tokens solidification=maybe" \
       "Wrong solidification input ---> maybe;- on;- off"
refuse Doisneau/MK "solidification: heat of fusion missing" "tokens 'solidification=on cp-solid=600'" \
       "solidification=on requires h-fus > 0"
refuse Doisneau/MK "solidification: solid heat capacity missing" "tokens 'solidification=on h-fus=1.07e6'" \
       "solidification=on requires cp-solid > 0"
refuse Doisneau/MK "solidification: nucleation above melting" "tokens '$valid T-nuc=2400'" \
       "solidification=on requires T-nuc < T-melt"
refuse Doisneau/MK "solidification: with evaporation" "tokens '$valid evaporation=CEM'" \
       "solidification=on is exclusive with evaporation"
refuse Doisneau/MK "solidification: a varying density" \
       "tokens '$valid' && python3 -c \"L=open('INPUT/part-properties.dat').read().split(chr(10))[:4]; L+=['%.1f 1500.0 %.10g %.10g' % (T, 2000+0.1*T, 1500*T) for T in range(1, 5001)]; open('INPUT/part-properties.dat','w').write(chr(10).join(L)+chr(10))\"" \
       "solidification=on requires a constant-density material"
refuse Doisneau/MK "solidification: an IC of the wrong width" \
       "tokens '$valid' && python3 -c \"import re; L=open('INPUT/part-ic.tec').read().rstrip(chr(10)).split(chr(10)); I,J,K=[int(re.search(r'\\b%s\\s*=\\s*(\\d+)' % c, L[1]).group(1)) for c in 'IJK']; n=(I-1)*(J-1)*(K-1); L[0]=L[0].rstrip()+' '+chr(34)+'xp1'+chr(34); L[1]=L[1].replace('[4-9]','[4-10]'); open('INPUT/part-ic.tec','w').write(chr(10).join(L+L[-n:])+chr(10))\"" \
       "the initial condition holds 7 variables per cell"
# The drop's internal heating (liquid-conduction) and the boiling branch (boiling), as IGLOO reads them: the words, the
# [ICE-Physics] defaults, and in a coupled run the inputs they need. Rows 'read and reported' and 'the defaults' set
# vapour-mass-fraction = 1, so no mass transfers and they check the input and the report only.
refuse Doisneau/MK "tokens: an unknown liquid-conduction model" "tokens liquid-conduction=P3T" \
       "Wrong liquid-conduction model input ---> P3T;Choose one of: ITC, P2T"
refuse Doisneau/MK "tokens: an unknown boiling model" "tokens boiling=film" \
       "Wrong boiling model input ---> film;Choose one of: clamp, ZGR"
refuse Doisneau/MK "liquid-conduction: an unknown default" "sed -i '/^heat-transfer/a liquid-conduction = P3T' input.ini" \
       "liquid-conduction must be one of: ITC, P2T"
refuse Doisneau/MK "boiling: an unknown default" "sed -i '/^heat-transfer/a boiling = film' input.ini" \
       "boiling must be one of: clamp, ZGR"
refuse NoExchange/MK "P2T: without evaporation" "tokens 'liquid-conduction=P2T k-liq=0.6 mu-liq=1e-3'" \
       "liquid-conduction=P2T requires an evaporating material"
refuse NoExchange/MK "P2T: without k-liq" "$evap_on && vapour_keys && tokens 'liquid-conduction=P2T mu-liq=1e-3'" \
       "liquid-conduction=P2T requires k-liq > 0"
refuse NoExchange/MK "P2T: without mu-liq" "$evap_on && vapour_keys && tokens 'liquid-conduction=P2T k-liq=0.6'" \
       "liquid-conduction=P2T requires mu-liq > 0"
refuse NoExchange/MK "ZGR: without evaporation" "tokens boiling=ZGR" \
       "boiling=ZGR requires an evaporating material"
y_one="sed -i 's/^vapour-mass-fraction.*/vapour-mass-fraction = 1/' input.ini"
accept NoExchange/MK "P2T: read and reported" \
       "$evap_on && vapour_keys && $y_one && tokens 'liquid-conduction=P2T k-liq=0.6 mu-liq=1e-3'" \
       " - Liquid  --> P2T (k-liq 6.00000E-01 W/(m K), mu-liq 1.00000E-03 Pa s)"
accept NoExchange/MK "ZGR: read and reported" "$evap_on && vapour_keys && tokens boiling=ZGR" " - Boiling --> ZGR"
accept NoExchange/MK "P2T and ZGR: the [ICE-Physics] defaults" \
       "$evap_on && vapour_keys && $y_one && sed -i '/^heat-transfer/a liquid-conduction = P2T\nboiling = ZGR' input.ini && tokens 'k-liq=0.6 mu-liq=1e-3'" \
       " - Liquid  --> P2T (k-liq 6.00000E-01 W/(m K), mu-liq 1.00000E-03 Pa s); - Boiling --> ZGR"
accept Doisneau/MK "tokens: P2T and ZGR in an uncoupled run" \
       "tokens 'liquid-conduction=P2T boiling=ZGR' && sed -i 's/^iter-threshold .*/iter-threshold = 20/' input.ini" \
       "Time of operation"
# The liquid's conductivity and viscosity from the property table: liquid_table <column> writes the material (cp 1000,
# density 2000) with that column constant (0.6 for Conductivity, 1e-3 for Viscosity) and no Psat column
liquid_table() {
  awk -v col="$1" 'BEGIN {
    print "TITLE = \"Mass Thermodynamic Properties\""
    print "VARIABLES = \"Temperature\", \"Cp\", \"Density\", \"Enthalpy\", \"" col "\""
    print "ZONE T=\"A\""; print "I=5000, F=POINT"
    for (T = 1; T <= 5000; T++) printf "%.1f 1000.0 2000.0 %.1f %s\n", T, 1000*T, (col == "Viscosity" ? "1.0e-3" : "0.6")
  }' > INPUT/part-properties.dat
}
refuse NoExchange/MK "P2T: k-liq beside a Conductivity column" \
       "liquid_table Conductivity && $evap_on && vapour_keys && tokens 'liquid-conduction=P2T k-liq=0.6 mu-liq=1e-3'" \
       "k-liq given both on the material line and as a Conductivity column"
accept NoExchange/MK "P2T: the conductivity from the column" \
       "liquid_table Conductivity && $evap_on && vapour_keys && $y_one && tokens 'liquid-conduction=P2T mu-liq=1e-3'" \
       " - Liquid  --> P2T (k-liq from the Conductivity column, mu-liq 1.00000E-03 Pa s)"
refuse NoExchange/MK "P2T: mu-liq beside a Viscosity column" \
       "liquid_table Viscosity && $evap_on && vapour_keys && tokens 'liquid-conduction=P2T k-liq=0.6 mu-liq=1e-3'" \
       "mu-liq given both on the material line and as a Viscosity column"
accept NoExchange/MK "P2T: the viscosity from the column" \
       "liquid_table Viscosity && $evap_on && vapour_keys && $y_one && tokens 'liquid-conduction=P2T k-liq=0.6'" \
       " - Liquid  --> P2T (k-liq 6.00000E-01 W/(m K), mu-liq from the Viscosity column)"
accept NoExchange/MK "P2T: a Conductivity column on an ITC material" "liquid_table Conductivity && $evap_on && vapour_keys" \
       "Conductivity column not used: this material does not run liquid-conduction=P2T"
refuse Doisneau/MK "tokens: an unknown key" "tokens colour=blue" \
       'unknown key "colour"; the keys are'
refuse Doisneau/MK "tokens: a real key that is not a number" "tokens alpha-e=abc" \
       "alpha-e=abc is not a real number"
refuse Doisneau/MK "tokens: LK interface on the d-squared law" "tokens 'evaporation=d2-law interface=LK'" \
       "interface = LK needs a gas-side evaporation model"
# Radiation: NoExchange/MK is coupled with the gas 100 K above the particles, so any radiative exchange
# moves its output. An emissivity left out is 0; one above 1 is cut to 1.0 with one warning per material.
cut='emissivity above 1 cut to 1.0'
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
  if [[ ! -s $a/part-field.tec || ! -s $b/part-field.tec ]]; then
    echo "[fast] FAIL: $2 / $3: no part-field.tec to compare"; fail=1; return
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
  }' > INPUT/part-properties.dat
}
refuse NoExchange/MK "emissivity: the key beside the column" \
       "emis_table 0.8 && sed -i 's/^emissivity .*/emissivity = 0.8/' input.ini" \
       "emissivity = 8.00000E-01 is set and the table gives the Emissivity column"
refuse NoExchange/MK "emissivity: a column zero on one row" "emis_table zerorow" \
       "Emissivity column: zero on some rows and not on others"
# The column is read: a column of 1 radiates as the key 1 beside the same table without it
accept NoExchange/MK "emissivity: a column of 1" "emis_table 1.0" "emissivity from the table"
accept NoExchange/MK "emissivity: 1 beside a table without the column" \
       "emis_table none && sed -i 's/^emissivity .*/emissivity = 1.0/' input.ini" "Time of operation"
outputs same "emissivity: a column of 1" "emissivity: 1 beside a table without the column"
refuse NoExchange/MK "emissivity: negative" "sed -i 's/^emissivity .*/emissivity = -0.5/' input.ini" \
       "emissivity must be >= 0"
# A step far above the stable one (cfl 1.5, dt-max 1e-3; the default dt-max 1e-4 would bind) leaves negative densities:
# floored by the conversion, the first one written, the count at the shell cadence and at the end; the run goes on
accept Doisneau/MK "negative density after the update: warned, run goes on" \
       "sed -i 's/^cfl .*/cfl = 1.5/; s/^iter-threshold .*/iter-threshold = 20/' input.ini && sed -i '/^\[ICE-Numerics\]/a dt-max = 1e-3' input.ini" \
       "negative density after the update, floored;negative densities floored after an update so far;negative densities floored after an update over the run"
refuse Refuse/MK   "divergence caught after the update" ":" \
       "invalid state after the update"

exit $fail
