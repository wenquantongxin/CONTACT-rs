#!/usr/bin/env bash
# Run the SIMPACK 2021x example model RE_083 (Manchester contact benchmark case 2-2, the IAVSD 2011
# paper's test case 2) without Result Element 83 and export all measurement channels as text.
#
# Usage: tools/simpack/run_re083.sh RE_083.zip WORKDIR
#
# Steps (the archive is user-supplied; nothing in it is executed):
#   1. unzip RE_083.zip into WORKDIR/src (a new, empty directory) and copy the model to WORKDIR/model;
#   2. remove the two Result Elements of type 83 ($RS_CONTACT_Right, $RS_CONTACT_Left): they need the
#      licence key kalkercontact_slv; the remaining model needs only wheelrail_slv and solver;
#   3. simpack-slv --integration (time integration 0-220 s and the model's measurements every 10th
#      output step from 9 s to 219 s, i.e. 22 quasi-static points) writes the .sbr file;
#   4. simpack-post -s export_sbr.qs (headless, QT_QPA_PLATFORM=offscreen) writes every scalar channel of
#      the .sbr file to channels.tsv;
#   5. sbr_tables.py turns channels.tsv into wheelset.csv, pairs.csv, patches.csv and
#      contact_inputs.csv (see its docstring).
# The MATLAB Result Export (slv.output.mat.enabled) needs its own licence and is not used.
set -euo pipefail
ZIP=$(realpath "$1")
WORK=$(realpath -m "$2")
HERE=$(dirname "$(realpath "$0")")
SPCK=${SIMPACK_HOME:?set SIMPACK_HOME to the SIMPACK 2021x installation}/run/bin/linux64
mkdir -p "$WORK/src" "$WORK/out"
unzip -q -o "$ZIP" -d "$WORK/src"
rm -rf "$WORK/model" && cp -r "$WORK/src/RE_083" "$WORK/model"
MODEL="$WORK/model/main_model/RE_083_SIMPACK_demo_01_MContactBench.spck"
grep -v 'RS_CONTACT_' "$MODEL" > "$MODEL.tmp" && mv "$MODEL.tmp" "$MODEL"
(cd "$WORK/model/main_model" && "$SPCK/simpack-slv" --integration -o "$WORK/out" "$(basename "$MODEL")") \
  > "$WORK/out/slv.log" 2>&1
QT_QPA_PLATFORM=offscreen "$SPCK/simpack-post" -s "$HERE/export_sbr.qs" "$WORK/out/channels.tsv" \
  "$WORK/out/RE_083_SIMPACK_demo_01_MContactBench.sbr" > "$WORK/out/post.log" 2>&1
python3 -I -B "$HERE/sbr_tables.py" "$WORK/out/channels.tsv" "$WORK/tables"
echo "tables written to $WORK/tables"
