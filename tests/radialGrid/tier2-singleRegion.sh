#!/bin/bash
# Tier 2 -- one explicit radial region must reduce exactly to the uniform grid.
#
# Proves: the explicit-region namelist path derives nr and rmax correctly, and the
# derived grid is not merely equivalent to the uniform one but bit-identical to it.
#
# Both runs use the binary under test, so this tier needs no baseline.  Chained with
# tier 1 (new uniform == old uniform) it gives new explicit == old uniform.
. "$(dirname "$0")/settings.sh"

fail=0
enterWork tier2 || exit 1

mkdir -p uniform explicit

( cd uniform  && makeDcDeck dc.spiffe "$DC_GEOM_ORIG" ) || exit 1
( cd explicit && makeDcDeck dc.spiffe \
    "$DC_GEOM_HEAD r_transition[0] = 0.042, nr_interval[0] = 164," ) || exit 1

( cd uniform  && runSpiffe "$SPIFFE" dc.spiffe dc.log ) || exit 1
( cd explicit && runSpiffe "$SPIFFE" dc.spiffe dc.log ) || exit 1

# nr and rmax are derived, not given; confirm the derivation before comparing output.
grep -E "^radial grid defined by " explicit/dc.log | sed 's/^/  /'
if ! grep -qE "^radial grid defined by 1 region: derived nr = 165, rmax = 4\.2" explicit/dc.log; then
  echo "  ERROR nr/rmax were not derived as 165 / 0.042"
  fail=1
fi

cmpFiles uniform explicit dc.bnd dc.dbnd dc.pts dc.sc1 dc.sc2 dc.snap dc.fld

reportTier TIER2
