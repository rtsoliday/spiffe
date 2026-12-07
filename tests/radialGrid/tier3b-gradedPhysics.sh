#!/bin/bash
# Tier 3b -- three unequal regions, physics validation.
#
# Unlike tiers 1-3 the answer here legitimately differs from the uniform run, so there
# is nothing to compare bit for bit.  What must hold is that the discretization stays
# self-consistent.
#
# The decisive check is the error charge reported by check_divergence.  That is the
# residual of the discrete Gauss law, and it is only small when the finite-volume
# Poisson coefficients are the exact adjoint of the area-based current deposition.  If
# those two were mismatched -- by far the most likely way to get this work subtly
# wrong -- the residual blows up immediately.  Everything else here is printed for
# inspection rather than asserted, because the correct value is a physics question
# rather than a fixed number.
#
# The grid is the worked example from the manual: 100um out to 3mm, 200um to 12mm,
# 500um to 42mm.  136 grid lines against the 421 a uniform grid would need to resolve
# the beam region equally well.
. "$(dirname "$0")/settings.sh"

: ${TOLERANCE_FACTOR:=3}

fail=0
enterWork tier3b || exit 1
mkdir -p uniform graded

( cd uniform && makeDcDeck dc.spiffe "$DC_GEOM_ORIG" ) || exit 1
( cd graded  && makeDcDeck dc.spiffe \
    "$DC_GEOM_HEAD r_transition[0] = 0.003, r_transition[1] = 0.012, r_transition[2] = 0.042, nr_interval[0] = 30, nr_interval[1] = 45, nr_interval[2] = 60," ) || exit 1

( cd uniform && runSpiffe "$SPIFFE" dc.spiffe dc.log ) || exit 1
( cd graded  && runSpiffe "$SPIFFE" dc.spiffe dc.log ) || exit 1

maxAbs() { # largest magnitude of the named quantity in a log
  grep -oE "$2:  *[-0-9.e+]+" "$1" | awk '{print ($NF<0)?-$NF:$NF}' | sort -g | tail -1
}

qU=$(maxAbs uniform/dc.log "error charge")
qG=$(maxAbs graded/dc.log  "error charge")
echo "  max |error charge|:  uniform $qU   graded $qG"
if awk -v u="$qU" -v g="$qG" -v f="$TOLERANCE_FACTOR" \
       'BEGIN{exit !(u>0 && g>0 && g < f*u)}'; then
  echo "  OK    discrete Gauss-law residual is the same order as the uniform grid"
else
  echo "  FAIL  Gauss-law residual grew -- Poisson coefficients and deposition disagree"
  fail=1
fi

# The grading warning must fire at both transitions: 2x at 3mm, 2.5x at 12mm.
n=$(grep -c "radial cell size changes by a factor" graded/dc.log)
if [ "$n" -eq 2 ]; then
  echo "  OK    both cell-size-ratio warnings issued"
else
  echo "  FAIL  expected 2 cell-size-ratio warnings, got $n"
  fail=1
fi

echo "  --- for inspection (no fixed correct value) ---"
echo "  grid:"
grep -E "^radial grid|^  region " graded/dc.log | sed 's/^/    /'
# Peak rather than final: terminate_on_total_loss means the beam charge is back to
# zero by the last status report.
printf "  peak beam charge:    uniform %s   graded %s\n" \
  "$(maxAbs uniform/dc.log '"real" charge')" \
  "$(maxAbs graded/dc.log  '"real" charge')"
printf "  final field energy:  uniform %s   graded %s\n" \
  "$(grep -oE 'Field energy : *[-0-9.e+]+' uniform/dc.log | tail -1 | awk '{print $NF}')" \
  "$(grep -oE 'Field energy : *[-0-9.e+]+' graded/dc.log  | tail -1 | awk '{print $NF}')"
printf "  Poisson iteration-limit warnings:  uniform %s   graded %s\n" \
  "$(grep -c 'maximum number of iterations exceeded' uniform/dc.log)" \
  "$(grep -c 'maximum number of iterations exceeded' graded/dc.log)"
echo "  Check by eye that mean pr varies smoothly through r=0.003 and r=0.012:"
echo "    sddsprocess $PWD/graded/dc.snap -filter=parameter,Time,2e-10,3e-10 |\\"
echo "      sddsprocess -define=col,rBin,'r 0.0005 / int' -pipe |\\"
echo "      sddsbreak -pipe -change=rBin | sddsprocess -pipe -process=pr,ave,prAve \\"
echo "        -process=r,ave,rAve | sddscollapse -pipe=in -out=prVsR.sdds"
echo "    sddsplot -col=rAve,prAve prVsR.sdds -graph=sym,connect"

reportTier TIER3B
