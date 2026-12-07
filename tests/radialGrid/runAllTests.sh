#!/bin/bash
# Driver for the variable-radial-grid test suite.
#
#   ./runAllTests.sh              run every tier
#   ./runAllTests.sh 1 2 3        run only the named tiers
#   ./runAllTests.sh quick        tiers 1, 1b, 2 and 3 -- the bit-identity checks
#
# Exit status is 0 only if every tier that ran passed.  A tier that skips for want of
# the baseline binary does not count as a failure.
cd "$(dirname "$0")" || exit 1
. ./settings.sh

ALL="1 1b 2 3 3b 4 5"
case "${1:-}" in
  "")      tiers=$ALL ;;
  quick)   tiers="1 1b 2 3" ;;
  *)       tiers="$*" ;;
esac

script() {
  case $1 in
    1)  echo tier1-uniformRegression.sh ;;
    1b) echo tier1b-rfRegression.sh ;;
    2)  echo tier2-singleRegion.sh ;;
    3)  echo tier3-equalRegions.sh ;;
    3b) echo tier3b-gradedPhysics.sh ;;
    4)  echo tier4-convergence.sh ;;
    5)  echo tier5-saveLoad.sh ;;
    *)  echo "" ;;
  esac
}

if [ ! -x "$SPIFFE" ]; then
  echo "no binary to test at $SPIFFE"
  echo "build it with:  cd $SPIFFE_TOP && make"
  exit 1
fi
echo "binary:    $SPIFFE"
"$SPIFFE" 2>&1 | grep '^Link date:' | sed 's/^/           /'
echo "baseline:  $SPIFFE_BASELINE $([ -x "$SPIFFE_BASELINE" ] || echo '(absent -- tiers 1 and 1b will skip)')"
echo "scratch:   $SPIFFE_WORK"
echo

failed=""; skipped=""; passed=""
for t in $tiers; do
  s=$(script "$t")
  if [ -z "$s" ]; then echo "unknown tier: $t"; exit 1; fi
  echo "=== Tier $t ==="
  ./"$s"
  case $? in
    0)  passed="$passed $t" ;;
    77) skipped="$skipped $t" ;;
    *)  failed="$failed $t" ;;
  esac
  echo
done

echo "========================================"
[ -n "$passed" ]  && echo "PASSED: $passed"
[ -n "$skipped" ] && echo "SKIPPED:$skipped"
[ -n "$failed" ]  && echo "FAILED: $failed"
[ -z "$failed" ]
