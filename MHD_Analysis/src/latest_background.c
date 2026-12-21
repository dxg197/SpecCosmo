/* MHD_Analysis: make the background scalars current before the evolution reads them.

   The scale_factor group (scale factor, TrK_avg, lapse average, Hubble rate, age, ...) has two
   time levels, and the driver rotates time levels at the start of each step (Cactus/Carpet do
   the same). After the rotation the current level holds the values of the analysis before last
   and the previous level the latest ones, so the evolution (Evolution-BSSN.c, Evolution-Dark.c,
   transition.c) used values one step older than intended, and zeros in the first step (which
   the guards there turned into K_avg = +1, i.e. no expansion source for the lapse). analysis3
   still sees the latest values in both levels and overwrites the current one. */
#include "cctk.h"
#include "cctk_Arguments.h"

void MHD_Analysis_LatestBackground(CCTK_ARGUMENTS);

void MHD_Analysis_LatestBackground(CCTK_ARGUMENTS)
{
  DECLARE_CCTK_ARGUMENTS;
  *aa_out_avg = *aa_out_avg_p;
  *aa_ratio_avg = *aa_ratio_avg_p;
  *univ_age = *univ_age_p;
  *HH_out_avg = *HH_out_avg_p;
  *TrK_avg = *TrK_avg_p;
  *alp_avg = *alp_avg_p;
  *HH_true = *HH_true_p;
  *rho_norm = *rho_norm_p;
  *rho_dark_norm = *rho_dark_norm_p;
}
