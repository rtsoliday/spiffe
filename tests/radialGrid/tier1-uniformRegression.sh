#!/bin/bash
# Tier 1 -- uniform fallback, bit-identical to the pre-change code.
#
# Proves: a deck that gives nr and rmax the old way produces byte-for-byte the same
# answer as it did before the variable-radial-grid work.  This is the anchor for the
# whole suite; the later tiers chain off it.
#
# The dcGun example is used because it exercises nearly every subsystem the change
# touches: cathode emission with distribution_correction_interval=1, space charge,
# poisson_correction, screens, snapshots, field output and check_divergence.
. "$(dirname "$0")/settings.sh"
requireBaseline

fail=0
enterWork tier1 || exit 1
cp "$SPIFFE_REF/dcGun/dc.geo" "$SPIFFE_REF/dcGun/dc.spiffe" . || exit 1
runSpiffe "$SPIFFE" dc.spiffe dc.log || exit 1

normalizeLog "$SPIFFE_REF/dcGun/dc.log" > ref.lognorm
# The baseline predates the cathode option for overriding this default.
normalizeLog dc.log | grep -vE '^ *richardson_constant = 6\.000000000000000e\+05,$' > test.lognorm
if cmp -s ref.lognorm test.lognorm; then
  echo "  OK    dc.log (normalized)"
else
  echo "  DIFF  dc.log"
  diff ref.lognorm test.lognorm | head -20 | sed 's/^/        /'
  fail=1
fi

cmpFiles "$SPIFFE_REF/dcGun" . dc.bnd dc.dbnd dc.pts dc.sc1 dc.sc2 dc.snap dc.fld

reportTier TIER1
