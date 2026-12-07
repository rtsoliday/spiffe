# Shared settings and helpers for the variable-radial-grid test suite.
# Sourced by every tier script; not meant to be executed directly.
#
# Override any of these in the environment, e.g.
#   SPIFFE_WORK=/scratch/me ./runAllTests.sh

SPIFFE_TESTS=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
SPIFFE_TOP=$(cd "$SPIFFE_TESTS/../.." && pwd)

# Binary under test.
: ${SPIFFE:=$SPIFFE_TOP/src/O.Linux-x86_64/spiffe}

# Pre-change binary and its reference output, used only by tiers 1 and 1b.
# These are optional: once the change is committed they are of historical interest
# only, and the tiers that need them skip cleanly when they are absent.
: ${SPIFFE_BASELINE:=/local/borland/spiffeTests/baseline/spiffe}
: ${SPIFFE_REF:=/local/borland/spiffeTests/baseline}

# Scratch area.  Each tier gets its own subdirectory, wiped on entry.
: ${SPIFFE_WORK:=/tmp/spiffeTests}

EXAMPLES=$SPIFFE_TOP/examples
DCGUN=$EXAMPLES/dcGun
RFGUN=$EXAMPLES/apsTCRFGun/excite

# Every run is single-threaded.  space_charge.c sums per-thread JPartial buffers, so
# the floating-point summation order varies with thread count and no bitwise
# comparison would be meaningful.
THREADS=-threads=1

LOGCMP="python3 $SPIFFE_TESTS/logcmp.py"

# The geometry line of the stock dcGun deck.  Tiers replace it wholesale to select a
# radial grid; keeping the literal in one place means a change to the example breaks
# the tests loudly rather than silently.
DC_GEOM_ORIG='    nz = 165, nr = 165, zmin = 0.0, zmax = 0.072, rmax=0.042,'
DC_GEOM_HEAD='    nz = 165, zmin = 0.0, zmax = 0.072,'

# makeDcDeck <output> <geometry-line> [extra sed expression ...]
# Copies the dcGun deck, swapping in the given geometry line.
#
# Checking that the ORIGINAL line is gone would be wrong: several tiers run a uniform
# reference case whose replacement is the original line itself.  So check instead that
# the pattern was present in the source -- that is the real "the example changed"
# condition -- and that the replacement landed in the output.
makeDcDeck() {
  local out=$1 geom=$2; shift 2
  local args=(-e "s|^${DC_GEOM_ORIG}\$|${geom}|")
  local e
  for e in "$@"; do args+=(-e "$e"); done
  if ! grep -qF "$DC_GEOM_ORIG" "$DCGUN/dc.spiffe"; then
    echo "  ERROR the dcGun example no longer contains the expected geometry line;"
    echo "        update DC_GEOM_ORIG in settings.sh"
    return 1
  fi
  cp "$DCGUN/dc.geo" . || return 1
  sed "${args[@]}" "$DCGUN/dc.spiffe" > "$out" || return 1
  if ! grep -qF "$geom" "$out"; then
    echo "  ERROR geometry substitution did not take effect"
    return 1
  fi
}

# runSpiffe <binary> <deck> <logfile>
runSpiffe() {
  local bin=$1 deck=$2 log=$3
  if ! "$bin" "$deck" $THREADS > "$log" 2>&1; then
    echo "  ERROR run failed: $bin $deck"
    tail -20 "$log" | sed 's/^/        /'
    return 1
  fi
}

# enterWork <name>  -- fresh scratch directory, cd into it
enterWork() {
  local d=$SPIFFE_WORK/$1
  rm -rf "$d" && mkdir -p "$d" && cd "$d"
}

# Strip lines that cannot be expected to match across binaries or across grid
# specifications: the build banner, and the echo of namelist items that either did not
# exist in the baseline or legitimately differ between an equivalent uniform and
# graded specification.
normalizeLog() {
  grep -vE '^Link date:|^ *(r_transition|nr_interval)\[0\] =|^ +0\.000000000000000e\+00,' "$1"
}

# cmpFiles <refdir> <testdir> <file> ...   byte comparison, sets $fail
cmpFiles() {
  local ref=$1 test=$2; shift 2
  local f
  for f in "$@"; do
    if cmp -s "$ref/$f" "$test/$f"; then
      echo "  OK    $f"
    else
      echo "  DIFF  $f"
      fail=1
    fi
  done
}

# sddsCmp <label> <a> <b> <extra sddsdiff args...>
sddsCmp() {
  local label=$1 a=$2 b=$3; shift 3
  if sddsdiff "$a" "$b" "$@" > "sddsdiff.$label.out" 2>&1; then
    echo "  OK    $label"
  else
    echo "  DIFF  $label"
    head -8 "sddsdiff.$label.out" | sed 's/^/        /'
    fail=1
  fi
}

# Require the baseline; tiers that call this skip (exit 77) when it is unavailable.
requireBaseline() {
  if [ ! -x "$SPIFFE_BASELINE" ] || [ ! -d "$SPIFFE_REF" ]; then
    echo "  SKIP  baseline binary or reference output not available"
    echo "        ($SPIFFE_BASELINE / $SPIFFE_REF)"
    exit 77
  fi
}

reportTier() {
  local name=$1
  if [ "$fail" -eq 0 ]; then echo "$name PASS"; else echo "$name FAIL"; fi
  exit "$fail"
}
