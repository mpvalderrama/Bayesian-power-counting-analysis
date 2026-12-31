/* Routing for computing the Lippmann-Schwinger equation in different 
   regularization schemes.
 */

#include "lippmann-schwinger.h"

#include <math.h>
#include <gsl/gsl_linalg.h>

static const double Pi = 3.141592653589793;

static const double M = 2.0*469.459;	/* Nucleon Mass in MeV */

/* The leading order Lippmann-Schwinger Equation plus the subleading
   perturbative corrections with a sharp cut-off.
 */
int
ls_sc_uncoupled_pert (double *R0, double *R1, 
		      double k, double C0, double L0, int L,
		      double (*V0)(double p1, double p2),
		      double (*V1)(double p1, double p2))
{
  int i, j, l, s;

  static double p[NMAX];
  static double w[NMAX-1];

  double F_val, R_val;

  double A_val, B_val, C_val;

  double B_l;

  gsl_matrix *F_mat = gsl_matrix_alloc (NMAX, NMAX);
  gsl_vector *V_vec = gsl_vector_alloc (NMAX);
  gsl_vector *R_vec = gsl_vector_alloc (NMAX);

  gsl_matrix *R_mat = gsl_matrix_alloc (NMAX, NMAX);
     
  gsl_vector *B_vec = gsl_vector_alloc (NMAX);

  gsl_permutation * perm = gsl_permutation_alloc (NMAX);
  
  double fac = M / 2.0 / Pi / Pi;
  double V_val, G_sum;

  double Pv; /* Additional principal value contribution,
		equal to fac * k * atanh(k/L0) */

  double
    V0_ls (double p1, double p2)
    {
      double V_val;
      double pol;

      pol = C0 * pow(p1, L) * pow (p2, L);

      V_val = pol + V0(p1, p2);

      return V_val;
    }

  double
    V1_ls (double p1, double p2)
    {
      double V_val;

      V_val = V1(p1, p2);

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
	  V_val = V0_ls (p[i],p[j]);

	  F_val = - fac * V_val * w[j] * p[j]*p[j] / (k*k - p[j]*p[j]);

	  gsl_matrix_set (F_mat, i, j, F_val);
	}

      /* j = NMAX-1 */
      G_sum = 0.0;

      V_val = V0_ls (p[i], k);

      for (l=0; l < (NMAX-1); l++)
	{
	  G_sum += w[l] / (k*k - p[l]*p[l]);
	}

      /* Original 2007 version: lacks part of the principal value
	 contribution (discovered by GPT Astra on 30/12/2026).

	 F_val = fac * V_val * k*k * G_sum;

	 The correct version can be found below.
      */

      Pv = fac * k * atanh(k/L0);
      
      F_val = V_val * (fac * k*k * G_sum - Pv);

      gsl_matrix_set (F_mat, i, j, F_val);

      /* Last, we need to add the delta_{ij} factors. */
      F_val = 1.0 + gsl_matrix_get (F_mat, i, i);

      gsl_matrix_set (F_mat, i, i, F_val);
    }

  /* Set the vector containing the evaluations of the potential.
   */

  /* To solve the linear system F R = V we need to perform the LU decomposition
     of the matrix F. This step, however, must be done only once.
   */
  gsl_linalg_LU_decomp (F_mat, perm, &s);

  for (j=0; j < NMAX; j++)
    {
      for (l=0; l < NMAX; l++)
	{
	  V_val = V0_ls (p[l],p[j]);

	  gsl_vector_set (V_vec, l, V_val);
	}

      /* Solve the linear system F R = V.
       */
      gsl_linalg_LU_solve (F_mat, perm, V_vec, R_vec);

      for (i=0; i < NMAX; i++)
	{
	  R_val = gsl_vector_get (R_vec, i);

	  gsl_matrix_set (R_mat, i, j, R_val);
	}
    }

  /* Now we ser the value of the leading order R matrix:
   */

  *R0 = gsl_matrix_get (R_mat, NMAX-1, NMAX-1);

  /* The perturbative contribution to the Lippmann-Schwinger equation can
     be written as the following sum:

     R1 = V1 + A + B + C,

     where V1 is the subleading potential, A = <k | R0 G0 V1 |k>,
     B = <k | V1 G0 R0 |k> and C = <k | R0 G0 V1 G0 R0 |k>.
   */


  /* A = <k | R0 G0 V1 |k>:
   */

  A_val = 0.0;

  /* For the sharp cutoff regulator one has to add
     the principal value of \int_0^{L0} dq / (k^2 - q^2): */
  
  A_val += Pv * (*R0) * V1_ls(k,k);

  for (l=0; l < NMAX-1; l++)
    {
      R_val = gsl_matrix_get (R_mat, NMAX-1, l);

      A_val += fac * w[l] / (k*k - p[l]*p[l]) * 
	(p[l]*p[l] * R_val * V1_ls(p[l],k) - k*k * (*R0) * V1_ls(k,k));
    }

  /* B = <k | V1 G0 R0 |k>:
   */

  for (i=0; i < NMAX; i++)
    {
      B_val = 0.0;

      /* Specific for the sharp cutoff regulator
       */
      B_val += Pv * V1_ls(p[i],k) * (*R0);

      for (l=0; l < NMAX-1; l++)
	{
	  R_val = gsl_matrix_get (R_mat, l, NMAX-1);

	  B_val += fac * w[l] / (k*k - p[l]*p[l]) * 
	    (p[l]*p[l] * V1_ls(p[i], p[l]) * R_val  - 
	     k*k * V1_ls(p[i],k) * (*R0));
	}
      
      gsl_vector_set (B_vec, i, B_val);
    }

  B_val = gsl_vector_get (B_vec, NMAX-1);

  /* C = <k | R0 G0 V1 G0 R0 |k>:
   */
  
  C_val = 0.0;

  /* Specific for the sharp cutoff regulator
   */
  C_val += Pv * (*R0) * B_val;

  for (l=0; l < NMAX-1; l++)
    {
      R_val = gsl_matrix_get (R_mat, NMAX-1, l);
      B_l = gsl_vector_get (B_vec, l);

      C_val += fac * w[l] / (k*k - p[l]*p[l]) * 
	(p[l]*p[l] * R_val * B_l - k*k * (*R0) * B_val);
    }

  /* Now we just need to put all the pieces together:
   */

  *R1 = V1_ls (k,k) +  A_val + B_val + C_val;

  gsl_matrix_free (F_mat);

  gsl_vector_free (V_vec);
  gsl_vector_free (R_vec);

  gsl_permutation_free (perm);

  return 0;
}

/* The leading order Lippmann-Schwinger Equation plus the subleading
   perturbative corrections with a gaussian cut-off.
 */
int
ls_gc_uncoupled_pert (double *R0, double *R1, 
		      double k, double C0, double L0, int L,
		      double (*V0)(double p1, double p2),
		      double (*V1)(double p1, double p2))
{
  int i, j, l, s;

  static double p[NMAX];
  static double w[NMAX-1];

  double F_val, R_val;

  double A_val, B_val, C_val;

  double B_l;

  gsl_matrix *F_mat = gsl_matrix_alloc (NMAX, NMAX);
  gsl_vector *V_vec = gsl_vector_alloc (NMAX);
  gsl_vector *R_vec = gsl_vector_alloc (NMAX);

  gsl_matrix *R_mat = gsl_matrix_alloc (NMAX, NMAX);
     
  gsl_vector *B_vec = gsl_vector_alloc (NMAX);

  gsl_permutation * perm = gsl_permutation_alloc (NMAX);
  
  double fac = M / 2.0 / Pi / Pi;
  double V_val, G_sum;

  int n = 3;

  double
    V0_ls (double p1, double p2)
    {
      double V_val;
      double pol;

      double fac1, fac2;

      pol = C0 * pow(p1, L) * pow (p2, L);

      fac1 = exp(-pow(p1/L0, 2*n));
      fac2 = exp(-pow(p2/L0, 2*n));

      V_val = fac1 * (pol + V0(p1, p2)) * fac2;

      return V_val;
    }

  double
    V1_ls (double p1, double p2)
    {
      double V_val;

      double fac1, fac2;

      fac1 = exp(-pow(p1/L0, 2*n));
      fac2 = exp(-pow(p2/L0, 2*n));

      V_val = fac1 * V1(p1, p2) * fac2;

      return V_val;
    }

  gauss (NMAX-1, 2, 0.0, L0/sqrt(sqrt(2.0)), p, w); /* Call gauss integration */

  /* We compute the R-matrix at the last point (= k). */
  p[NMAX-1] = k;

  for (i=0; i < NMAX; i++)
    {
      /* j = 0,1,...,NMAX - 2 */
      for (j=0; j < (NMAX-1); j++)
	{
	  V_val = V0_ls (p[i],p[j]);

	  F_val = - fac * V_val * w[j] * p[j]*p[j] / (k*k - p[j]*p[j]);

	  gsl_matrix_set (F_mat, i, j, F_val);
	}

      /* j = NMAX-1 */
      G_sum = 0.0;

      V_val = V0_ls (p[i], k);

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

  /* To solve the linear system F R = V we need to perform the LU decomposition
     of the matrix F. This step, however, must be done only once.
   */
  gsl_linalg_LU_decomp (F_mat, perm, &s);

  for (j=0; j < NMAX; j++)
    {
      for (l=0; l < NMAX; l++)
	{
	  V_val = V0_ls (p[l],p[j]);

	  gsl_vector_set (V_vec, l, V_val);
	}

      /* Solve the linear system F R = V.
       */
      gsl_linalg_LU_solve (F_mat, perm, V_vec, R_vec);

      for (i=0; i < NMAX; i++)
	{
	  R_val = gsl_vector_get (R_vec, i);

	  gsl_matrix_set (R_mat, i, j, R_val);
	}
    }

  /* Now we ser the value of the leading order R matrix:
   */

  *R0 = gsl_matrix_get (R_mat, NMAX-1, NMAX-1);

  /* The perturbative contribution to the Lippmann-Schwinger equation can
     be written as the following sum:

     R1 = V1 + A + B + C,

     where V1 is the subleading potential, A = <k | R0 G0 V1 |k>,
     B = <k | V1 G0 R0 |k> and C = <k | R0 G0 V1 G0 R0 |k>.
   */


  /* A = <k | R0 G0 V1 |k>:
   */

  A_val = 0.0;

  for (l=0; l < NMAX-1; l++)
    {
      R_val = gsl_matrix_get (R_mat, NMAX-1, l);

      A_val += fac * w[l] / (k*k - p[l]*p[l]) * 
	(p[l]*p[l] * R_val * V1_ls(p[l],k) - k*k * (*R0) * V1_ls(k,k));
    }

  /* B = <k | V1 G0 R0 |k>:
   */

  for (i=0; i < NMAX; i++)
    {
      B_val = 0.0;

      for (l=0; l < NMAX-1; l++)
	{
	  R_val = gsl_matrix_get (R_mat, l, NMAX-1);

	  B_val += fac * w[l] / (k*k - p[l]*p[l]) * 
	    (p[l]*p[l] * V1_ls(p[i], p[l]) * R_val  - 
	     k*k * V1_ls(p[i],k) * (*R0));
	}
      
      gsl_vector_set (B_vec, i, B_val);
    }

  B_val = gsl_vector_get (B_vec, NMAX-1);

  /* C = <k | R0 G0 V1 G0 R0 |k>:
   */
  
  C_val = 0.0;

  for (l=0; l < NMAX-1; l++)
    {
      R_val = gsl_matrix_get (R_mat, NMAX-1, l);
      B_l = gsl_vector_get (B_vec, l);

      C_val += fac * w[l] / (k*k - p[l]*p[l]) * 
	(p[l]*p[l] * R_val * B_l - k*k * (*R0) * B_val);
    }

  /* Now we just need to put all the pieces together:
   */

  *R1 =  V1_ls (k,k) +  A_val + B_val + C_val;

  gsl_matrix_free (F_mat);

  gsl_vector_free (V_vec);
  gsl_vector_free (R_vec);

  gsl_permutation_free (perm);

  return 0;
}
