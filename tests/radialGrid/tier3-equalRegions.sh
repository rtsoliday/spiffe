#!/bin/bash
# Tier 3 -- two radial regions of EQUAL spacing, exercising the general code path.
#
# This is the most informative tier.  Two equal-width regions describe exactly the same
# mesh as a uniform grid, but they bypass every uniformRadialGrid fast path: the region
# search in indexToR/rToIndex, the real subtractions in cellDr/nodeDr, the ir-dependent
# Poisson diagonal, and the bisection in the rasterizer.  Any bug in the general path
# that is not a physics question shows up here, with no physics change to hide behind.
#
# dr is chosen to be exactly 2^-12 so that the two grid constructions agree in binary:
# rGrid[ir] = R0_k + (ir - start_k)*dr is exactly ir*dr only when dr is a power of two.
# With the stock dr = 0.042/164, 17 of 166 grid lines would differ by one ulp.
#   nr-1 = 172 cells, rmax = 172*2^-12 = 0.0419921875, transition at 86*2^-12.
#
# ACCEPTANCE CRITERION.  The boundary rasterization must be bit-identical -- that is
# what proves grid construction and rToNearestIndex agree exactly.  The field solve
# cannot be, and expecting it to be was an error in the original plan: calculate_areas,
# relVol_c/relVol_o and the Poisson coefficients evaluate algebraically identical
# expressions in a different floating-point order on the general path.  Agreement to
# round-off is the real criterion, and the tolerances below are tight enough that a
# genuine mistake could not slip through.
. "$(dirname "$0")/settings.sh"

fail=0
enterWork tier3 || exit 1
mkdir -p uniform twoRegion

( cd uniform   && makeDcDeck dc.spiffe \
    "$DC_GEOM_HEAD nr = 173, rmax = 0.0419921875," ) || exit 1
( cd twoRegion && makeDcDeck dc.spiffe \
    "$DC_GEOM_HEAD r_transition[0] = 0.02099609375, r_transition[1] = 0.0419921875, nr_interval[0] = 86, nr_interval[1] = 86," ) || exit 1

( cd uniform   && runSpiffe "$SPIFFE" dc.spiffe dc.log ) || exit 1
( cd twoRegion && runSpiffe "$SPIFFE" dc.spiffe dc.log ) || exit 1

# Grid construction and the rasterizer: exact.
for f in dc.bnd dc.dbnd dc.pts; do
  if cmp -s uniform/$f twoRegion/$f; then
    echo "  OK    $f (exact)"
  else
    echo "  DIFF  $f -- grid construction or rToNearestIndex differs on the general path"
    fail=1
  fi
done

# Field solve: round-off.
for f in dc.sc1 dc.sc2 dc.snap; do
  sddsCmp "$f (rel 1e-8)" uniform/$f twoRegion/$f -relativeTolerance=1e-8
done

# dc.fld holds floats, and rInterval is deliberately 0 on a graded grid, so compare
# the columns only.
sddsCmp "dc.fld (columns, rel 1e-6)" uniform/dc.fld twoRegion/dc.fld \
        -compareCommon=column -relativeTolerance=1e-6

if $LOGCMP uniform/dc.log twoRegion/dc.log 1e-5 1e-20; then
  echo "  OK    dc.log (numeric, rel 1e-5)"
else
  echo "  DIFF  dc.log"
  fail=1
fi

reportTier TIER3
