/* Routing for computing the Lippmann-Schwinger equation in different 
   regularization schemes.
 */

#include "lippmann-schwinger.h"

#include <math.h>
#include <gsl/gsl_linalg.h>

/* Number of Gauss points (< 500). */
/*
#define NMAX	100 	
*/

static const double Pi = 3.141592653589793;

static const double M = 2.0*469.459;	/* Nucleon Mass in MeV */

/* The Lippmann-Schwinger Equation with sharp cut-off.
 */
int
ls_sc_uncoupled (double *R, double k, double C0, double L0, int L,
		 double (*V)(double p1, double p2))
{
  int i, j, l, s;

  static double p[NMAX];
  static double w[NMAX-1];

  double F_val;

  gsl_matrix *F_mat = gsl_matrix_alloc (NMAX, NMAX);
  gsl_vector *V_vec = gsl_vector_alloc (NMAX);
  gsl_vector *R_vec = gsl_vector_alloc (NMAX);
     
  gsl_permutation * perm = gsl_permutation_alloc (NMAX);
  
  double fac = M / 2.0 / Pi / Pi;
  double V_val, G_sum;

  double
    V_ls (double p1, double p2)
    {
      double V_val;
      double pol;

      pol = C0 * pow(p1, L) * pow (p2, L);

      V_val = pol + V(p1, p2);

      return V_val;
    }

  gauss (NMAX-1, 0, 0.0, L0, p, w);      /* Call gauss integration */

  /* We compute the R-matrix at the last point (= k). */
  p[NMAX-1] = k;

  for (i=0; i < NMAX; i++)
    {
      /* j = 0,1,...,NMAX - 2 */
      for (j=0; j < (NMAX-1); j++)
	{
	  V_val = V_ls (p[i],p[j]);

	  F_val = - fac * V_val * w[j] * p[j]*p[j] / (k*k - p[j]*p[j]);

	  gsl_matrix_set (F_mat, i, j, F_val);
	}

      /* j = NMAX-1 */
      G_sum = 0.0;

      V_val = V_ls (p[i], k);

      for (l=0; l < (NMAX-1); l++)
	{
	  G_sum += w[l] / (k*k - p[l]*p[l]);
	}

      /* Original code from 2007: 

	 F_val = fac * V_val * k*k * G_sum;

	 This is however incorrect for a sharp cutoff (it is only
	 true if integration extends to infinity).

	 The correct version can be found below (bug found by GPT
	 Astra on 30/12/2026):
      */

      F_val = fac * V_val * 
	(k*k*G_sum - 0.5*k*log((L0+k)/(L0-k)));
       
      gsl_matrix_set (F_mat, i, j, F_val);

      /* Last, we need to add the delta_{ij} factors. */
      F_val = 1.0 + gsl_matrix_get (F_mat, i, i);

      gsl_matrix_set (F_mat, i, i, F_val);
    }

  /* Set the vector containing the evaluations of the potential.
   */
  for (l=0; l < NMAX; l++)
    {
      V_val = V_ls (p[l],p[NMAX-1]);

      gsl_vector_set (V_vec, l, V_val);
    }

  /* Solve the linear system F R = V.
   */       
  gsl_linalg_LU_decomp (F_mat, perm, &s);
     
  gsl_linalg_LU_solve (F_mat, perm, V_vec, R_vec);

  *R = gsl_vector_get (R_vec, NMAX-1);

  gsl_matrix_free (F_mat);

  gsl_vector_free (V_vec);
  gsl_vector_free (R_vec);

  gsl_permutation_free (perm);

  return 0;
}

/* The Lippmann-Schwinger Equation with gaussian cut-off.
 */
int
ls_gc_uncoupled (double *R, double k, double C0, double L0, int L,
		 double (*V)(double p1, double p2))
{
  int i, j, l, s;

  static double p[NMAX];
  static double w[NMAX-1];

  double F_val;

  gsl_matrix *F_mat = gsl_matrix_alloc (NMAX, NMAX);
  gsl_vector *V_vec = gsl_vector_alloc (NMAX);
  gsl_vector *R_vec = gsl_vector_alloc (NMAX);
     
  gsl_permutation * perm = gsl_permutation_alloc (NMAX);
  
  double fac = M / 2.0 / Pi / Pi;
  double V_val, G_sum;

  int n = 3;

  double
    V_ls (double p1, double p2)
    {
      double V_val;

      double fac1, fac2;

      double pol = C0 * pow(p1, L) * pow (p2, L);

      fac1 = exp(-pow(p1/L0, 2*n));
      fac2 = exp(-pow(p2/L0, 2*n));

      V_val = fac1 * (pol + V(p1, p2)) * fac2;

      return V_val;
    }

  gauss (NMAX-1, 2, 0.0, L0/sqrt(sqrt(2.0)), p, w);/* Call gauss integration */

  /* We compute the R-matrix at the last point (= k). */
  p[NMAX-1] = k;

  for (i=0; i < NMAX; i++)
    {
      /* j = 0,1,...,NMAX - 2 */
      for (j=0; j < (NMAX-1); j++)
	{
	  V_val = V_ls (p[i],p[j]);

	  F_val = - fac * V_val * w[j] * p[j]*p[j] / (k*k - p[j]*p[j]);

	  gsl_matrix_set (F_mat, i, j, F_val);
	}

      /* j = NMAX-1 */
      G_sum = 0.0;

      V_val = V_ls (p[i], k);

      for (l=0; l < (NMAX-1); l++)
	{
	  G_sum += w[l] / (k*k - p[l]*p[l]);
	}

      F_val = fac * V_val * k*k * G_sum;

      gsl_matrix_set (F_mat, i, j, F_val);

      /* Last, we need to add the delta_{ij} factors. */
      F_val = 1.0 + gsl_matrix_get (F_mat, i, i);

      gsl_matrix_set (F_mat, i, i, F_val);
    }

  /* Set the vector containing the evaluations of the potential.
   */
  for (l=0; l < NMAX; l++)
    {
      V_val = V_ls (p[l],p[NMAX-1]);

      gsl_vector_set (V_vec, l, V_val);
    }

  /* Solve the linear system F R = V.
   */       
  gsl_linalg_LU_decomp (F_mat, perm, &s);
     
  gsl_linalg_LU_solve (F_mat, perm, V_vec, R_vec);

  *R = gsl_vector_get (R_vec, NMAX-1);

  gsl_matrix_free (F_mat);

  gsl_vector_free (V_vec);
  gsl_vector_free (R_vec);

  return 0;
}

/* The Lippmann-Schwinger Equation with gaussian cut-off.
 */
int
ls_gc_uncoupled_2c (double *R, double k, double C0, double C2,
		    double L0, int L, double (*V)(double p1, double p2))
{
  int i, j, l, s;

  static double p[NMAX];
  static double w[NMAX-1];

  double F_val;

  gsl_matrix *F_mat = gsl_matrix_alloc (NMAX, NMAX);
  gsl_vector *V_vec = gsl_vector_alloc (NMAX);
  gsl_vector *R_vec = gsl_vector_alloc (NMAX);
     
  gsl_permutation * perm = gsl_permutation_alloc (NMAX);
  
  double fac = M / 2.0 / Pi / Pi;
  double V_val, G_sum;

  int n = 3;

  double
    V_ls (double p1, double p2)
    {
      double V_val;

      double fac1, fac2;

      double pol = (C0 + C2 * (p1*p1 + p2*p2)) * pow(p1, L) * pow (p2, L);

      fac1 = exp(-pow(p1/L0, 2*n));
      fac2 = exp(-pow(p2/L0, 2*n));

      V_val = fac1 * (pol + V(p1, p2)) * fac2;

      return V_val;
    }

  gauss (NMAX-1, 2, 0.0, L0/sqrt(sqrt(2.0)), p, w);/* Call gauss integration */

  /* We compute the R-matrix at the last point (= k). */
  p[NMAX-1] = k;

  for (i=0; i < NMAX; i++)
    {
      /* j = 0,1,...,NMAX - 2 */
      for (j=0; j < (NMAX-1); j++)
	{
	  V_val = V_ls (p[i],p[j]);

	  F_val = - fac * V_val * w[j] * p[j]*p[j] / (k*k - p[j]*p[j]);

	  gsl_matrix_set (F_mat, i, j, F_val);
	}

      /* j = NMAX-1 */
      G_sum = 0.0;

      V_val = V_ls (p[i], k);

      for (l=0; l < (NMAX-1); l++)
	{
	  G_sum += w[l] / (k*k - p[l]*p[l]);
	}

      F_val = fac * V_val * k*k * G_sum;

      gsl_matrix_set (F_mat, i, j, F_val);

      /* Last, we need to add the delta_{ij} factors. */
      F_val = 1.0 + gsl_matrix_get (F_mat, i, i);

      gsl_matrix_set (F_mat, i, i, F_val);
    }

  /* Set the vector containing the evaluations of the potential.
   */
  for (l=0; l < NMAX; l++)
    {
      V_val = V_ls (p[l],p[NMAX-1]);

      gsl_vector_set (V_vec, l, V_val);
    }

  /* Solve the linear system F R = V.
   */       
  gsl_linalg_LU_decomp (F_mat, perm, &s);
     
  gsl_linalg_LU_solve (F_mat, perm, V_vec, R_vec);

  *R = gsl_vector_get (R_vec, NMAX-1);

  gsl_matrix_free (F_mat);

  gsl_vector_free (V_vec);
  gsl_vector_free (R_vec);

  return 0;
}

/* The Lippmann-Schwinger Equation with gaussian cut-off.
 */
int
ls_gc_uncoupled_3c (double *R, double k,
		    double C0, double C2, double C4, 
		    double L0, int L, double (*V)(double p1, double p2))
{
  int i, j, l, s;

  static double p[NMAX];
  static double w[NMAX-1];

  double F_val;

  gsl_matrix *F_mat = gsl_matrix_alloc (NMAX, NMAX);
  gsl_vector *V_vec = gsl_vector_alloc (NMAX);
  gsl_vector *R_vec = gsl_vector_alloc (NMAX);
     
  gsl_permutation * perm = gsl_permutation_alloc (NMAX);
  
  double fac = M / 2.0 / Pi / Pi;
  double V_val, G_sum;

  int n = 3;

  double
    V_ls (double p1, double p2)
    {
      double V_val;

      double fac1, fac2;

      double pol = (C0 + C2 * (p1*p1 + p2*p2) +
		    C4 *(p1*p1*p1*p1 + p2*p2*p2*p2)) *
	pow(p1, L) * pow (p2, L);

      fac1 = exp(-pow(p1/L0, 2*n));
      fac2 = exp(-pow(p2/L0, 2*n));

      V_val = fac1 * (pol + V(p1, p2)) * fac2;

      return V_val;
    }

  gauss (NMAX-1, 2, 0.0, L0/sqrt(sqrt(2.0)), p, w);/* Call gauss integration */

  /* We compute the R-matrix at the last point (= k). */
  p[NMAX-1] = k;

  for (i=0; i < NMAX; i++)
    {
      /* j = 0,1,...,NMAX - 2 */
      for (j=0; j < (NMAX-1); j++)
	{
	  V_val = V_ls (p[i],p[j]);

	  F_val = - fac * V_val * w[j] * p[j]*p[j] / (k*k - p[j]*p[j]);

	  gsl_matrix_set (F_mat, i, j, F_val);
	}

      /* j = NMAX-1 */
      G_sum = 0.0;

      V_val = V_ls (p[i], k);

      for (l=0; l < (NMAX-1); l++)
	{
	  G_sum += w[l] / (k*k - p[l]*p[l]);
	}

      F_val = fac * V_val * k*k * G_sum;

      gsl_matrix_set (F_mat, i, j, F_val);

      /* Last, we need to add the delta_{ij} factors. */
      F_val = 1.0 + gsl_matrix_get (F_mat, i, i);

      gsl_matrix_set (F_mat, i, i, F_val);
    }

  /* Set the vector containing the evaluations of the potential.
   */
  for (l=0; l < NMAX; l++)
    {
      V_val = V_ls (p[l],p[NMAX-1]);

      gsl_vector_set (V_vec, l, V_val);
    }

  /* Solve the linear system F R = V.
   */       
  gsl_linalg_LU_decomp (F_mat, perm, &s);
     
  gsl_linalg_LU_solve (F_mat, perm, V_vec, R_vec);

  *R = gsl_vector_get (R_vec, NMAX-1);

  gsl_matrix_free (F_mat);

  gsl_vector_free (V_vec);
  gsl_vector_free (R_vec);

  return 0;
}

/* The Lippmann-Schwinger Equation with gaussian cut-off.
 */
int
ls_gc_uncoupled_4c (double *R, double k,
		    double C0, double C2, double C4, double C4p,
		    double L0, int L, double (*V)(double p1, double p2))
{
  int i, j, l, s;

  static double p[NMAX];
  static double w[NMAX-1];

  double F_val;

  gsl_matrix *F_mat = gsl_matrix_alloc (NMAX, NMAX);
  gsl_vector *V_vec = gsl_vector_alloc (NMAX);
  gsl_vector *R_vec = gsl_vector_alloc (NMAX);
     
  gsl_permutation * perm = gsl_permutation_alloc (NMAX);
  
  double fac = M / 2.0 / Pi / Pi;
  double V_val, G_sum;

  int n = 3;

  double
    V_ls (double p1, double p2)
    {
      double V_val;

      double fac1, fac2;

      double pol = (C0 + C2 * (p1*p1 + p2*p2) +
		    C4 *(p1*p1*p1*p1 + p2*p2*p2*p2) +
		    C4p * p1*p1 * p2*p2) *
	pow(p1, L) * pow (p2, L);

      fac1 = exp(-pow(p1/L0, 2*n));
      fac2 = exp(-pow(p2/L0, 2*n));

      V_val = fac1 * (pol + V(p1, p2)) * fac2;

      return V_val;
    }

  gauss (NMAX-1, 2, 0.0, L0/sqrt(sqrt(2.0)), p, w);/* Call gauss integration */

  /* We compute the R-matrix at the last point (= k). */
  p[NMAX-1] = k;

  for (i=0; i < NMAX; i++)
    {
      /* j = 0,1,...,NMAX - 2 */
      for (j=0; j < (NMAX-1); j++)
	{
	  V_val = V_ls (p[i],p[j]);

	  F_val = - fac * V_val * w[j] * p[j]*p[j] / (k*k - p[j]*p[j]);

	  gsl_matrix_set (F_mat, i, j, F_val);
	}

      /* j = NMAX-1 */
      G_sum = 0.0;

      V_val = V_ls (p[i], k);

      for (l=0; l < (NMAX-1); l++)
	{
	  G_sum += w[l] / (k*k - p[l]*p[l]);
	}

      F_val = fac * V_val * k*k * G_sum;

      gsl_matrix_set (F_mat, i, j, F_val);

      /* Last, we need to add the delta_{ij} factors. */
      F_val = 1.0 + gsl_matrix_get (F_mat, i, i);

      gsl_matrix_set (F_mat, i, i, F_val);
    }

  /* Set the vector containing the evaluations of the potential.
   */
  for (l=0; l < NMAX; l++)
    {
      V_val = V_ls (p[l],p[NMAX-1]);

      gsl_vector_set (V_vec, l, V_val);
    }

  /* Solve the linear system F R = V.
   */       
  gsl_linalg_LU_decomp (F_mat, perm, &s);
     
  gsl_linalg_LU_solve (F_mat, perm, V_vec, R_vec);

  *R = gsl_vector_get (R_vec, NMAX-1);

  gsl_matrix_free (F_mat);

  gsl_vector_free (V_vec);
  gsl_vector_free (R_vec);

  return 0;
}
