#!/usr/bin/env bash
# Build the Fortran reference drivers against a local CONTACT build.
#
# The drivers `use` CONTACT modules from the existing build's .mod files and
# link to the shipped shared library, so the reference is the compiled binary
# itself (the compiled binary is the compatibility target). Nothing is written inside either repository.
#
# Environment:
#   CONTACT_DIR   Fortran CONTACT checkout (required)
#   ONEAPI_ENV    conda env with ifx and the Intel runtime (required)
#   DRIVER_OUT    output directory [$CONTACT_WORK/fortran_drivers]
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)"
CONTACT_DIR="${CONTACT_DIR:?set CONTACT_DIR to the Fortran CONTACT checkout}"
ONEAPI_ENV="${ONEAPI_ENV:?set ONEAPI_ENV to the conda env with ifx}"
DRIVER_OUT="${DRIVER_OUT:-${CONTACT_WORK:?set CONTACT_WORK or DRIVER_OUT}/fortran_drivers}"
mkdir -p "$DRIVER_OUT"
export PATH="$ONEAPI_ENV/bin:$PATH"
cd "$DRIVER_OUT"   # ifx writes no .mod for a program, but keep any by-products out of the repos
for src in "$here"/drv_*.f90; do
  exe="$DRIVER_OUT/$(basename "${src%.f90}")"
  ifx -I "$CONTACT_DIR/src/obj/linux64_clib" "$src" -o "$exe" \
      -L "$CONTACT_DIR/bin" -l:contact_addon_linux64.so \
      -Wl,-rpath,"$CONTACT_DIR/bin" -Wl,-rpath,"$ONEAPI_ENV/lib"
  echo "built $exe"
done
