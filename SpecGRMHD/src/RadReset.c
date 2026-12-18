/* Radiation-energy safeguard, once per time step.

   EErad follows irad*a^-4 (radiation era, T ~ 1/a). If it leaves 1% of that value it is reset.
   This used to be done inside the right-hand side, where at the intermediate RK stages EErad has
   already decayed while aa_out_avg is still the start-of-step value: the reset fired spuriously
   (from step 16 at 32^3), disturbed the error estimate and stopped the step size from growing.
   Here, at PRESTEP after MHD_Analysis_LatestBackground, EErad and aa_out_avg both belong to the
   end of the previous step. */

#include "cctk.h"
#include "cctk_Parameters.h"
#include "cctk_Arguments.h"
#include <math.h>

#define Density 6.6742867e-11

void SpecGRMHD_RadiationReset(CCTK_ARGUMENTS)
{
  DECLARE_CCTK_ARGUMENTS;
  DECLARE_CCTK_PARAMETERS;
  CCTK_REAL aa_avg = 0.0;
  int handle = CCTK_ReductionHandle("average");
  CCTK_Reduce(cctkGH, -1, handle, 1, CCTK_VARIABLE_REAL, (void *)&aa_avg, 1,
              CCTK_VarIndex("MHD_Analysis::aa_out_avg"));
  if (!(aa_avg > 0.0)) return; /* no analysis yet */
  const CCTK_REAL E0 = irad * Density * pow(aa_avg, -4.0);
  const int n = cctk_lsh[0] * cctk_lsh[1] * cctk_lsh[2];
  int reset = 0;
  /* MoL starts the step by copying the previous time level into the current one, so both are set */
  for (int tl = 0; tl < 2; tl++) {
    CCTK_REAL *E = (CCTK_REAL *)CCTK_VarDataPtr(cctkGH, tl, "SpecGRMHD::EErad");
    if (!E) continue;
    for (int i = 0; i < n; i++)
      if (!(E[i] >= 0.99 * E0 && E[i] <= 1.01 * E0)) { E[i] = E0; if (tl == 1) reset++; }
  }
  if (reset)
    CCTK_VWarn(1, __LINE__, __FILE__, CCTK_THORNSTRING,
               "radiation energy outside 1%% of irad*a^-4 at %d points: reset (iteration %d)",
               reset, cctk_iteration);
}
