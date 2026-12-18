#include "cctk.h"
#include "cctk_Parameters.h"
#include "cctk_Arguments.h"
#include "cctk_Functions.h"
#include <stdio.h>
#include <math.h>
#include <stdlib.h> 
#include "sc_parfor.h"

SC_HD CCTK_REAL determinant(CCTK_REAL a[4][4], CCTK_REAL k);
SC_HD void cofactor(CCTK_REAL num[4][4], CCTK_REAL inverse[4][4], CCTK_REAL f);
SC_HD void transpose(CCTK_REAL num[4][4], CCTK_REAL fac[4][4], CCTK_REAL inverse[4][4], CCTK_REAL r);
 
static SC_HD CCTK_REAL determinant_laplace(CCTK_REAL a[4][4], CCTK_REAL k);
static SC_HD void cofactor_laplace(CCTK_REAL num[4][4], CCTK_REAL inverse[4][4], CCTK_REAL f);

/* Closed-form determinant for k <= 4 (the 4x4 metric is inverted at every grid point, so the
   recursive Laplace expansion below dominated the run time); other sizes use the original code. */
SC_HD CCTK_REAL determinant(CCTK_REAL a[4][4], CCTK_REAL k)
{
  if (k == 1) return a[0][0];
  if (k == 2) return a[0][0]*a[1][1] - a[0][1]*a[1][0];
  if (k == 3)
    return a[0][0]*(a[1][1]*a[2][2] - a[1][2]*a[2][1])
         - a[0][1]*(a[1][0]*a[2][2] - a[1][2]*a[2][0])
         + a[0][2]*(a[1][0]*a[2][1] - a[1][1]*a[2][0]);
  if (k == 4) {
    const CCTK_REAL s0 = a[0][0]*a[1][1] - a[1][0]*a[0][1], s1 = a[0][0]*a[1][2] - a[1][0]*a[0][2];
    const CCTK_REAL s2 = a[0][0]*a[1][3] - a[1][0]*a[0][3], s3 = a[0][1]*a[1][2] - a[1][1]*a[0][2];
    const CCTK_REAL s4 = a[0][1]*a[1][3] - a[1][1]*a[0][3], s5 = a[0][2]*a[1][3] - a[1][2]*a[0][3];
    const CCTK_REAL c5 = a[2][2]*a[3][3] - a[3][2]*a[2][3], c4 = a[2][1]*a[3][3] - a[3][1]*a[2][3];
    const CCTK_REAL c3 = a[2][1]*a[3][2] - a[3][1]*a[2][2], c2 = a[2][0]*a[3][3] - a[3][0]*a[2][3];
    const CCTK_REAL c1 = a[2][0]*a[3][2] - a[3][0]*a[2][2], c0 = a[2][0]*a[3][1] - a[3][0]*a[2][1];
    return s0*c5 - s1*c4 + s2*c3 + s3*c2 - s4*c1 + s5*c0;
  }
  return determinant_laplace(a, k);
}

/* Original recursive Laplace expansion (used for k > 4) */
static SC_HD CCTK_REAL determinant_laplace(CCTK_REAL a[4][4], CCTK_REAL k)
{
  CCTK_REAL s = 1, det = 0, b[4][4];
  int i, j, m, n, c;
  if (k == 1)
    {
     return (a[0][0]);
    }
  else
    {
     det = 0;
     for (c = 0; c < k; c++)
       {
        m = 0;
        n = 0;
        for (i = 0;i < k; i++)
          {
            for (j = 0 ;j < k; j++)
              {
                b[i][j] = 0;
                if (i != 0 && j != c)
                 {
                   b[m][n] = a[i][j];
                   if (n < (k - 2))
                    n++;
                   else
                    {
                     n = 0;
                     m++;
                     }
                   }
               }
             }
          det = det + s * (a[0][c] * determinant_laplace(b, k - 1));
          s = -1 * s;
          }
    }
 
    return (det);
}
 
/* Inverse of num (f x f). For f == 4 a closed-form adjugate built from 2x2 minors replaces the
   16 recursive 3x3 cofactors plus a recursive 4x4 determinant; same result to round-off. */
SC_HD void cofactor(CCTK_REAL num[4][4], CCTK_REAL inverse[4][4], CCTK_REAL f)
{
  if (f != 4) { cofactor_laplace(num, inverse, f); return; }
  CCTK_REAL (*a)[4] = num;
  const CCTK_REAL s0 = a[0][0]*a[1][1] - a[1][0]*a[0][1], s1 = a[0][0]*a[1][2] - a[1][0]*a[0][2];
  const CCTK_REAL s2 = a[0][0]*a[1][3] - a[1][0]*a[0][3], s3 = a[0][1]*a[1][2] - a[1][1]*a[0][2];
  const CCTK_REAL s4 = a[0][1]*a[1][3] - a[1][1]*a[0][3], s5 = a[0][2]*a[1][3] - a[1][2]*a[0][3];
  const CCTK_REAL c5 = a[2][2]*a[3][3] - a[3][2]*a[2][3], c4 = a[2][1]*a[3][3] - a[3][1]*a[2][3];
  const CCTK_REAL c3 = a[2][1]*a[3][2] - a[3][1]*a[2][2], c2 = a[2][0]*a[3][3] - a[3][0]*a[2][3];
  const CCTK_REAL c1 = a[2][0]*a[3][2] - a[3][0]*a[2][2], c0 = a[2][0]*a[3][1] - a[3][0]*a[2][1];
  const CCTK_REAL d = s0*c5 - s1*c4 + s2*c3 + s3*c2 - s4*c1 + s5*c0;
  CCTK_REAL adj[4][4];
  adj[0][0] =  a[1][1]*c5 - a[1][2]*c4 + a[1][3]*c3;
  adj[0][1] = -a[0][1]*c5 + a[0][2]*c4 - a[0][3]*c3;
  adj[0][2] =  a[3][1]*s5 - a[3][2]*s4 + a[3][3]*s3;
  adj[0][3] = -a[2][1]*s5 + a[2][2]*s4 - a[2][3]*s3;
  adj[1][0] = -a[1][0]*c5 + a[1][2]*c2 - a[1][3]*c1;
  adj[1][1] =  a[0][0]*c5 - a[0][2]*c2 + a[0][3]*c1;
  adj[1][2] = -a[3][0]*s5 + a[3][2]*s2 - a[3][3]*s1;
  adj[1][3] =  a[2][0]*s5 - a[2][2]*s2 + a[2][3]*s1;
  adj[2][0] =  a[1][0]*c4 - a[1][1]*c2 + a[1][3]*c0;
  adj[2][1] = -a[0][0]*c4 + a[0][1]*c2 - a[0][3]*c0;
  adj[2][2] =  a[3][0]*s4 - a[3][1]*s2 + a[3][3]*s0;
  adj[2][3] = -a[2][0]*s4 + a[2][1]*s2 - a[2][3]*s0;
  adj[3][0] = -a[1][0]*c3 + a[1][1]*c1 - a[1][2]*c0;
  adj[3][1] =  a[0][0]*c3 - a[0][1]*c1 + a[0][2]*c0;
  adj[3][2] = -a[3][0]*s3 + a[3][1]*s1 - a[3][2]*s0;
  adj[3][3] =  a[2][0]*s3 - a[2][1]*s1 + a[2][2]*s0;
  for (int i = 0; i < 4; i++)
    for (int j = 0; j < 4; j++)
      inverse[i][j] = adj[i][j] / d;
}

/* Original cofactor/transpose route (used for f != 4) */
static SC_HD void cofactor_laplace(CCTK_REAL num[4][4], CCTK_REAL inverse[4][4], CCTK_REAL f)
{
 CCTK_REAL b[4][4], fac[4][4];
 int p, q, m, n, i, j;
 for (q = 0;q < f; q++)
 {
   for (p = 0;p < f; p++)
    {
     m = 0;
     n = 0;
     for (i = 0;i < f; i++)
     {
       for (j = 0;j < f; j++)
        {
          if (i != q && j != p)
          {
            b[m][n] = num[i][j];
            if (n < (f - 2))
             n++;
            else
             {
               n = 0;
               m++;
               }
            }
        }
      }
      fac[q][p] = pow(-1, q + p) * determinant(b, f - 1);
    }
  }
  transpose(num, fac, inverse, f);
}
/*Finding transpose of matrix*/ 
SC_HD void transpose(CCTK_REAL num[4][4], CCTK_REAL fac[4][4], CCTK_REAL inverse[4][4], CCTK_REAL r)
{
  int i, j;
  CCTK_REAL b[4][4], d;
 
  for (i = 0;i < r; i++)
    {
     for (j = 0;j < r; j++)
       {
         b[i][j] = fac[j][i];
        }
    }
  d = determinant(num,r);
  for (i = 0;i < r; i++)
    {
     for (j = 0;j < r; j++)
       {
        inverse[i][j] = b[i][j] / d;
        }
    }
}