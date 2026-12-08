# Variable radial grid -- test suite

Tests for the piecewise-uniform radial grid added to `define_geometry` in version
4.11.0 (`r_transition` / `nr_interval`).  See `documentation/define_geometry.tex`.

## Running

    cd tests/radialGrid
    ./runAllTests.sh          # everything
    ./runAllTests.sh quick    # tiers 1, 1b, 2, 3 -- the bit-identity checks
    ./runAllTests.sh 3b 4     # selected tiers

Every run is single-threaded.  `space_charge.c` sums per-thread `JPartial` buffers, so
the floating-point summation order depends on the thread count and no bitwise
comparison would mean anything otherwise.  Do not remove `-threads=1`.

Scratch output goes to `/tmp/spiffeTests/<tier>/`; override with `SPIFFE_WORK`.
Other knobs, all in `settings.sh` and all overridable from the environment: `SPIFFE`
(binary under test), `SPIFFE_BASELINE`, `SPIFFE_REF`.

Tiers 1 through 3b each run the 8192-step dcGun case once or twice, so the full suite
takes a while; tier 4 runs six shortened cases in parallel.

## The idea

The conversion from a uniform to a piecewise-uniform radial grid touched 21 files and
rewrote the discretization of every radial derivative, area and deposition weight.
Reviewing that by eye is not convincing.  What makes it convincing is that **spiffe is
byte-reproducible**, so a correct conversion can be required to produce *literally the
same bits* in the cases where it should.

That is why the helpers in `spiffe.h` carry a `uniformRadialGrid` fast path returning
the original expression verbatim rather than an algebraically equivalent one -- e.g.
`nodeDr` computed as `(ir+0.5)*dr - (ir-0.5)*dr` can differ from `dr` by one ulp.  The
fast paths are a correctness mechanism, not an optimization, and tiers 1-3 are what
test them.

The tiers form a chain, each isolating one question:

| Tier | Question | Criterion |
|---|---|---|
| 1   | Does old input still give the old answer? | bit-identical to pre-change binary |
| 1b  | ...including antenna, sampling, saving? | bit-identical (field-save columns only) |
| 2   | Does the explicit-region path derive `nr`/`rmax` right? | bit-identical to uniform |
| 3   | Does the *general* code path compute the same thing? | grid exact, fields to round-off |
| 3b  | Is a genuinely graded grid self-consistent? | Gauss-law residual stays small |
| 4   | Is the graded answer converging, not biased? | monotone per family; gap << refinement change |
| 5   | Do graded grids survive save/load? | round-trip exact; v4 rejected |

Tiers 2 and 3 compare the binary under test against *itself* in two configurations, so
they need no baseline and stay useful indefinitely.  Chained with tier 1 they still
give "explicit regions == pre-change code".

## Tier notes

**Tier 1 / 1b** need the pre-change binary and its reference output, preserved at
`/local/borland/spiffeTests/baseline/` (binary built from SVN r36293, plus `dcGun/`
and `rfGun/` reference output).  If that directory is gone these tiers skip with exit
77 rather than fail.  Once the change is committed, the natural replacement baseline
is a build of the preceding release.

`mg6mm-3.fsave` in tier 1b is compared by column rather than byte, because the save
format deliberately changed from version 4 to 5.

**Tier 3** is the most informative tier.  Two equal-width regions describe exactly the
same mesh as a uniform grid but bypass every `uniformRadialGrid` fast path -- the
region search, the real subtractions in `cellDr`/`nodeDr`, the `ir`-dependent Poisson
diagonal, the bisection in the rasterizer.  A general-path bug shows up with no physics
change to hide behind.

Two things about it are easy to get wrong:

- `dr` must be a power of two (here `2^-12`, giving `nr = 173`, `rmax = 0.0419921875`).
  `rGrid[ir] = R0_k + (ir - start_k)*dr` equals `ir*dr` exactly only then.  With the
  stock `dr = 0.042/164`, 17 of 166 grid lines differ by one ulp and the test fails for
  a reason that has nothing to do with the code.
- **The field solve cannot be bit-identical, and the original plan was wrong to expect
  it.** `calculate_areas`, `relVol_c`/`relVol_o` and the Poisson coefficients evaluate
  algebraically identical expressions in a different floating-point order on the
  general path.  The boundary rasterization *is* exact, and that is what proves grid
  construction and `rToNearestIndex` agree; the fields are held to round-off (1e-8
  relative).  Evidence this is only round-off: `dc.bnd`/`.dbnd`/`.pts` bit-identical,
  extremal `Ez` agreeing to 15 digits, error charge to 12.

**Tier 3b** asserts one thing and prints the rest.  The assertion is on the error
charge from `check_divergence`: it is the residual of the discrete Gauss law, and it
stays small only if the finite-volume Poisson coefficients are the exact adjoint of
the area-based current deposition.  Mismatching those two is by far the most likely way
to get this work subtly wrong, and the residual blows up immediately if you do.
Reference values from the validated run: max `|error charge|` 2.95e-11 on the graded
grid (nr=136) against 2.99e-11 uniform (nr=165).

The other quantities have no fixed correct value, so they are printed for inspection:
beam charge, field energy, Poisson iteration-limit warnings.  The script also prints an
`sddsplot` recipe for mean `pr` against `r`; a kink at a transition radius would mean
interpolation and deposition disagree there.

**Tier 4** explains the tier 3b difference rather than just tolerating it: refining the
beam region moves the graded answer toward the same limit the uniform runs approach, so
the difference is resolution and not a transition-radius bias.  Validated values (final
beam charge, 280ps):

    drBeam 2.561e-4  uni165   -5.666774e-9
    drBeam 1.280e-4  uni329   -5.658620e-9
    drBeam 1.000e-4  gra30    -5.659224e-9
    drBeam 6.402e-5  uni657   -5.656506e-9
    drBeam 5.000e-5  gra60    -5.655902e-9
    drBeam 2.500e-5  gra120   -5.655259e-9

Two things the script asserts, and one it does not.  It requires each family to be
monotonic in `|charge|` separately, and requires the graded-vs-uniform gap at matched
resolution (`gra60` vs `uni657`, 6.0e-13) to be a small fraction of the change
refinement produces (`uni165` to `uni657`, 1.03e-11) -- currently 6%.

It does *not* require the two families to overlay or interleave.  That would be wrong:
a graded run differs from a uniform one in the coarseness of the outer region as well
as in beam-region resolution, so a gap of order the residual discretization error is
expected, and the merged table does wobble by ~1e-4 relative.  An earlier version of
this test asserted interleaving and was unsound.

A finding worth keeping: on-axis `Ez` deviates from the trend at both `uni657` and
`gra120`.  `uni657` is a *uniform* run, so that is a cell aspect-ratio effect from
refining radially far past `dz` -- not a grading artifact.  The aspect-ratio caution in
`define_geometry.tex` comes from this.

**Tier 5** checks that `load_fields` rebuilds the grid by calling `buildRadialGrid` on
the saved `r_transition`/`nr_interval`, not by differencing the saved `rGrid`.  The
distinction matters: differencing would not be bit-identical, so restarts would not
reproduce.  `rGrid` is written for external plotting only.

Compare page 1 against page 1 -- `load_fields` takes the *first* page at or after the
time threshold, not the last.  Getting this wrong produces a confusing mismatch.

## Coverage gap

No example in the tree exercises TE fields, `define_solenoid`, `define_resistor`,
`define_emitter` or secondary emission.  Those conversions rest on code review alone.
A deck covering them would be the most valuable thing to add here.

## Layout

    settings.sh      paths, and the helpers every tier shares
    runAllTests.sh   driver
    logcmp.py        numeric log comparison: text must match after replacing numbers
                     with '#', numbers must agree to a relative tolerance.  Skips the
                     build banner and the grid-definition echo and summary.
    tier*.sh         one script per tier
    inputs/          decks for tier 5, which are too far from the stock examples to
                     produce by sed.  Other tiers derive their deck from
                     examples/dcGun/dc.spiffe via makeDcDeck in settings.sh.
