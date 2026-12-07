#!/bin/bash
# Tier 5 -- field save/load round trip on a graded grid, and version-4 rejection.
#
# Proves two things:
#
#  1. A graded radial grid survives a save/load cycle exactly.  load_fields rebuilds
#     the grid by calling buildRadialGrid on the saved r_transition/nr_interval
#     definition, not by differencing the saved rGrid array.  That matters: rebuilding
#     from rGrid would not be bit-identical, which would make restarts irreproducible.
#     rGrid is written for external plotting only.
#
#  2. Version-4 files are rejected with a message that says why.  They predate the
#     radial grid definition, so there is no way to know what mesh they describe.
. "$(dirname "$0")/settings.sh"

fail=0
enterWork tier5 || exit 1
cp "$RFGUN/mg6mm-3.geo" "$RFGUN/spline4.wf" . || exit 1
cp "$SPIFFE_TESTS/inputs/t5save.spiffe" "$SPIFFE_TESTS/inputs/t5reload.spiffe" . || exit 1

runSpiffe "$SPIFFE" t5save.spiffe   save.log   || exit 1
runSpiffe "$SPIFFE" t5reload.spiffe reload.log || exit 1

# The saved grid definition must come back unchanged.
if sddsdiff mg6mm-3.fsave reload.fsave -compareCommon=array -exact > arrays.diff 2>&1; then
  echo "  OK    rTransition/nrInterval/rGrid arrays round-trip exactly"
else
  echo "  DIFF  radial grid definition arrays changed across save/load"
  head -8 arrays.diff | sed 's/^/        /'
  fail=1
fi

# Compare page 1 against page 1: load_fields takes the first page at or after the time
# threshold, so page 1 is what was reloaded.
sddsconvert mg6mm-3.fsave p1.orig   -fromPage=1 -toPage=1 || exit 1
sddsconvert reload.fsave  p1.reload -fromPage=1 -toPage=1 || exit 1
# The time parameter differs by design -- the reload run restarts the clock at 0.
sddsCmp "field data (columns, exact)" p1.orig p1.reload -compareCommon=column -exact

# Version-4 rejection.  Needs a version-4 file, which only the pre-change binary can
# write; the preserved reference output contains one.
v4=$SPIFFE_REF/rfGun/mg6mm-3.fsave
if [ -f "$v4" ] && [ "$(sdds2stream -parameter=version "$v4" 2>/dev/null | head -1)" = "4" ]; then
  cp "$v4" v4.fsave
  cp "$SPIFFE_TESTS/inputs/t5loadv4.spiffe" .
  if "$SPIFFE" t5loadv4.spiffe $THREADS > v4.log 2>&1; then
    echo "  FAIL  a version-4 field file was accepted"
    fail=1
  elif grep -q "version 5" v4.log; then
    echo "  OK    version-4 file rejected, message names the version requirement"
  else
    echo "  FAIL  version-4 file was rejected, but not with a message about the version:"
    tail -5 v4.log | sed 's/^/        /'
    fail=1
  fi
else
  echo "  SKIP  version-4 rejection (no version-4 file available at $v4)"
fi

reportTier TIER5
