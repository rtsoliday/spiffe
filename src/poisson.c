/*************************************************************************\
 * Copyright (c) 2002 The University of Chicago, as Operator of Argonne
 * National Laboratory.
 * Copyright (c) 2002 The Regents of the University of California, as
 * Operator of Los Alamos National Laboratory.
 * This file is distributed subject to a Software License Agreement found
 * in the file LICENSE that is included with this distribution. 
\*************************************************************************/

/* routine: solve_poisson_cyl()
 * purpose: solve poisson's equation in cylindrical coordinates by
 *          simultaneous over-relaxation
 * Michael Borland, 1992, 1994, 1995
 */
#include "spiffe.h"

long solve_poisson_cyl(
                       FIELDS *EM_problem,
                       double **Psi,
                       double **driving_term, /* -rho/epsilon_o for error charge */
                       double accuracy,
                       long iteration_limit)
{
  long iz, ir, n;
  long left_bc, right_bc, nz, nr;
  double dz, dr;
  short **flags;
  double residual, omega, r_jacobi;
  double abs_total_driving_term, abs_total_residual = 0;
  double a, b, c, d, e, e0, c0;

  flags = EM_problem->metal_flags;
  left_bc = EM_problem->left_bc;
  right_bc = EM_problem->right_bc;
  nz = EM_problem->nz;
  nr = EM_problem->nr;
  dz = EM_problem->dz;
  /* For a uniform grid this is the cell size; otherwise it is only a representative
   * size.  It is used for the r_jacobi convergence heuristic, which needs no more
   * than that, and for c0/e0, which are referenced only on the uniform-grid path.
   */
  dr = EM_problem->drRep;

  if (accuracy <= 0)
    bomb("accuracy is <= 0 in solve_poisson_cyl", NULL);
  if (iteration_limit <= 1)
    bomb("iteration_limit is <= 1 in solve_poisson_cyl", NULL);

  abs_total_driving_term = 0.0;
  if (driving_term)
    for (iz = 0; iz < nz; iz++)
      for (ir = 0; ir < nr - 1; ir++)
        abs_total_driving_term += fabs(driving_term[iz][ir]);
  /*
    if (abs_total_driving_term==0)
    return(0);
  */

  r_jacobi = (cos(PI / nz) + sqr(dz / dr) * cos(PI / nr)) / (1 + sqr(dz / dr));

  omega = 1.0;
  a = b = 1 / sqr(dz);
  c0 = 1 / sqr(dr);
  e0 = -2 * (1 / sqr(dz) + 1 / sqr(dr));
  for (n = 0; n < iteration_limit; n++)
    {
      abs_total_residual = 0;
      /* these BC implementations should be improved by use of
       * extra cells to the left and right
       */
      for (ir = 0; ir < nr - 1; ir++)
        {
          /* c, d, and e multiply Psi at ir+1, ir-1, and ir.  The on-axis values are
           * folded in here rather than in the residual expressions below, so that the
           * r=0 cell, which has no inner face, needs no special case there.
           */
          if (EM_problem->uniformRadialGrid)
            {
              /* closed forms for a uniform grid; kept so that results are
               * bit-identical to those of the original uniform-grid implementation
               */
              if (ir != 0)
                {
                  c = c0 * (1 + 1. / (2 * ir));
                  d = c0 * (1 - 1. / (2 * ir));
                  e = e0;
                }
              else
                {
                  c = 4 * c0;
                  d = 0;
                  e = e0 - 2 * c0;
                }
            }
          else
            {
              /* finite-volume form: flux through each face of the dual cell centered
               * on grid line ir, divided by the dual-cell volume dz*area_c[ir].  This
               * keeps the operator the exact adjoint of the charge deposition.
               */
              c = PIx2 * indexToR(EM_problem, ir + 0.5) /
                (EM_problem->area_c[ir] * (EM_problem->rGrid[ir + 1] - EM_problem->rGrid[ir]));
              if (ir != 0)
                d = PIx2 * indexToR(EM_problem, ir - 0.5) /
                  (EM_problem->area_c[ir] * (EM_problem->rGrid[ir] - EM_problem->rGrid[ir - 1]));
              else
                d = 0; /* no inner face at r=0 */
              e = -(a + b + c + d);
            }
          if (left_bc == DIRICHLET)
            {
              iz = 0;
              if ((ir + iz) % 2 == n % 2 && !(flags[iz][ir] & FL_IS_METAL))
                {
                  if (ir == 0)
                    /* no Psi[iz][-1]: the d term is absent on the axis */
                    residual = a * (Psi[iz + 1][ir] + Psi[iz + 1][ir]) + c * Psi[iz][ir + 1] + e * Psi[iz][ir] - (driving_term ? driving_term[iz][ir] : 0);
                  else
                    residual = a * (Psi[iz + 1][ir] + Psi[iz + 1][ir]) + c * Psi[iz][ir + 1] + d * Psi[iz][ir - 1] + e * Psi[iz][ir] - (driving_term ? driving_term[iz][ir] : 0);
                  Psi[iz][ir] -= omega * residual / e;
                  abs_total_residual += fabs(residual);
                }
            }
          for (iz = 1; iz < nz - 1; iz++)
            {
              if ((ir + iz) % 2 == n % 2 && !(flags[iz][ir] & FL_IS_METAL))
                {
                  if (ir == 0)
                    /* no Psi[iz][-1]: the d term is absent on the axis */
                    residual = a * (Psi[iz + 1][ir] + Psi[iz - 1][ir]) + c * Psi[iz][ir + 1] + e * Psi[iz][ir] - (driving_term ? driving_term[iz][ir] : 0);
                  else
                    residual = a * (Psi[iz + 1][ir] + Psi[iz - 1][ir]) + c * Psi[iz][ir + 1] + d * Psi[iz][ir - 1] + e * Psi[iz][ir] - (driving_term ? driving_term[iz][ir] : 0);
                  Psi[iz][ir] -= omega * residual / e;
                  abs_total_residual += fabs(residual);
                }
            }
          if (right_bc == DIRICHLET)
            {
              iz = nz - 1;
              if ((ir + iz) % 2 == n % 2 && !(flags[iz][ir] & FL_IS_METAL))
                {
                  if (ir == 0)
                    /* no Psi[iz][-1]: the d term is absent on the axis */
                    residual = a * (Psi[iz - 1][ir] + Psi[iz - 1][ir]) + c * Psi[iz][ir + 1] + e * Psi[iz][ir] - (driving_term ? driving_term[iz][ir] : 0);
                  else
                    residual = a * (Psi[iz - 1][ir] + Psi[iz - 1][ir]) + c * Psi[iz][ir + 1] + d * Psi[iz][ir - 1] + e * Psi[iz][ir] - (driving_term ? driving_term[iz][ir] : 0);
                  Psi[iz][ir] -= omega * residual / e;
                  abs_total_residual += fabs(residual);
                }
            }
        }
      if (n == 0)
        omega = 1.0 / (1 - sqr(r_jacobi) / 2);
      else
        omega = 1.0 / (1 - sqr(r_jacobi) * omega / 4);
      if (n > 0 && (abs_total_residual < accuracy * abs_total_driving_term || abs_total_residual == 0))
        return (n);
    }
  printf("warning: maximum number of iterations exceeded in solve_poisson_cyl--residual was %e\n", abs_total_residual);
  return (-1);
}
