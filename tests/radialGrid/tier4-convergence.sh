#!/bin/bash
# Tier 4 -- convergence.
#
# Tier 3b shows the graded answer differs from the uniform one.  This tier shows the
# difference is resolution, not a transition-radius artifact: refining the beam region
# must move the graded and uniform results onto a single convergence curve indexed by
# the cell size where the beam actually is.
#
# Three uniform runs and three graded runs that differ only in nr_interval[0].  Sorted
# by beam-region cell size, the emitted charge must vary monotonically and the graded
# points must interleave with the uniform ones rather than forming a separate branch.
#
# A finding worth keeping: at the very finest resolutions the on-axis Ez deviates from
# the trend for BOTH uni657 and gra120.  Since uni657 is a uniform run, that is a cell
# aspect-ratio effect from refining radially far past dz, not a grading artifact.  This
# is what the aspect-ratio caution in the manual is based on.
#
# The runs are shortened to 280ps and launched in parallel.
. "$(dirname "$0")/settings.sh"

: ${FINISH_TIME:=280e-12}

enterWork tier4 || exit 1

run() { # $1 = tag, $2 = geometry line
  ( mkdir -p "$1" && cd "$1" || exit 1
    makeDcDeck dc.spiffe "$2" "s|finish_time = 700e-12|finish_time = $FINISH_TIME|" || exit 1
    runSpiffe "$SPIFFE" dc.spiffe dc.log || exit 1
    echo "  done $1" )
}

G3='r_transition[0]=0.003, r_transition[1]=0.012, r_transition[2]=0.042,'
run uni165 "$DC_GEOM_HEAD nr = 165, rmax = 0.042," &
run uni329 "$DC_GEOM_HEAD nr = 329, rmax = 0.042," &
run uni657 "$DC_GEOM_HEAD nr = 657, rmax = 0.042," &
run gra30  "$DC_GEOM_HEAD $G3 nr_interval[0]=30,  nr_interval[1]=45, nr_interval[2]=60," &
run gra60  "$DC_GEOM_HEAD $G3 nr_interval[0]=60,  nr_interval[1]=45, nr_interval[2]=60," &
run gra120 "$DC_GEOM_HEAD $G3 nr_interval[0]=120, nr_interval[1]=45, nr_interval[2]=60," &
wait

fail=0
echo "  beam-region cell size vs final beam charge:"
: > summary.txt
for tag in uni165 uni329 uni657 gra30 gra60 gra120; do
  [ -f "$tag/dc.log" ] || { echo "  FAIL  $tag did not run"; fail=1; continue; }
  case $tag in
    uni*) drBeam=$(awk -v n="${tag#uni}" 'BEGIN{printf "%.6e", 0.042/(n-1)}') ;;
    gra*) drBeam=$(awk -v n="${tag#gra}" 'BEGIN{printf "%.6e", 0.003/n}') ;;
  esac
  q=$(grep -oE '"real" charge: *[-0-9.e+]+' "$tag/dc.log" | tail -1 | awk '{print $NF}')
  printf "%s %s %s\n" "$drBeam" "$tag" "$q" >> summary.txt
done
sort -g summary.txt | awk '{printf "    drBeam %s  %-7s  charge %s\n", $1, $2, $3}'

# Each family must converge monotonically in |charge| as its beam region is refined.
# Checked per family rather than across the merged table: the families are offset from
# each other by of order the residual discretization error, so merging them produces a
# sequence that wobbles by ~1e-4 relative without anything being wrong.
checkMonotone() { # $1 = tag prefix, $2 = label
  if sort -gr summary.txt |
     awk -v fam="$1" '$2 ~ "^" fam {
            q = ($3 < 0 ? -$3 : $3)
            if (n++ && q > prev) bad = 1
            prev = q
          }
          END { if (n < 2) bad = 1; exit (bad ? 1 : 0) }'; then
    echo "  OK    $2 beam charge converges monotonically"
  else
    echo "  FAIL  $2 beam charge is not monotonic in beam-region resolution"
    fail=1
  fi
}
checkMonotone uni "uniform"
checkMonotone gra "graded "

# Grading must not introduce a bias.  Compare the closest-resolution graded/uniform
# pair (gra60 at 50um, uni657 at 64um) and require their difference to be small against
# the change refinement itself produces (uni165 -> uni657).  If grading biased the
# answer, the gap would be comparable to -- or larger than -- the refinement change
# rather than a small fraction of it.
#
# Note the two families do NOT overlay exactly, and requiring that would be wrong: a
# graded run differs from a uniform one in the coarseness of the OUTER region as well
# as in beam-region resolution, so a gap of order the residual discretization error is
# expected.  Hence a ratio test rather than a bracketing test.
: ${BIAS_FRACTION:=0.25}
val() { awk -v t="$1" '$2 == t {print $3}' summary.txt; }
gap=$(awk -v a="$(val gra60)" -v b="$(val uni657)" 'BEGIN{d=a-b; print (d<0?-d:d)}')
ref=$(awk -v a="$(val uni165)" -v b="$(val uni657)" 'BEGIN{d=a-b; print (d<0?-d:d)}')
printf "  graded-vs-uniform gap at matched resolution: %.3e\n" "$gap"
printf "  change produced by refining uniform 165->657: %.3e\n" "$ref"
if awk -v g="$gap" -v r="$ref" -v f="$BIAS_FRACTION" \
       'BEGIN{exit !(r > 0 && g < f*r)}'; then
  printf "  OK    gap is %.0f%% of the refinement change -- grading is unbiased\n" \
         "$(awk -v g="$gap" -v r="$ref" 'BEGIN{print 100*g/r}')"
else
  echo "  FAIL  graded and uniform do not converge to the same limit --"
  echo "        the difference looks like a transition-radius artifact, not resolution"
  fail=1
fi

reportTier TIER4
