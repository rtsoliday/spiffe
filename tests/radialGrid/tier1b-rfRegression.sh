#!/bin/bash
# Tier 1b -- uniform fallback on the RF gun case, bit-identical to the pre-change code.
#
# Complements tier 1 by covering the subsystems the dcGun deck does not touch:
# antenna excitation with a waveform, field sampling in both time-sequence and
# snapshot form, and field saving.
#
# mg6mm-3.fsave is the one file that cannot be compared byte for byte: the save format
# deliberately changed from version 4 to 5 (the dr parameter was replaced by
# nRadialRegions, and the rTransition/nrInterval/rGrid arrays were added).  Comparing
# the columns alone still proves the field data is unchanged.
. "$(dirname "$0")/settings.sh"
requireBaseline

fail=0
enterWork tier1b || exit 1
cp "$SPIFFE_REF/rfGun/mg6mm-3.geo" "$SPIFFE_REF/rfGun/mg6mm-3.spiffe" \
   "$SPIFFE_REF/rfGun/spline4.wf" . || exit 1
runSpiffe "$SPIFFE" mg6mm-3.spiffe run.log || exit 1

normalizeLog "$SPIFFE_REF/rfGun/run.log" > ref.lognorm
normalizeLog run.log > test.lognorm
if cmp -s ref.lognorm test.lognorm; then
  echo "  OK    run.log (normalized)"
else
  echo "  DIFF  run.log"
  diff ref.lognorm test.lognorm | head -20 | sed 's/^/        /'
  fail=1
fi

cmpFiles "$SPIFFE_REF/rfGun" . mg6mm-3.bnd mg6mm-3.pts mg6mm-3.zEz mg6mm-3a.samp mg6mm-3c.samp
sddsCmp "mg6mm-3.fsave (columns)" "$SPIFFE_REF/rfGun/mg6mm-3.fsave" mg6mm-3.fsave \
        -compareCommon=column -exact

reportTier TIER1b
