/* Program for determining the perturbative counterterms.
 */

#include "lippmann-schwinger.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include <gsl/gsl_errno.h>
#include <gsl/gsl_vector.h>
#include <gsl/gsl_linalg.h>
#include <gsl/gsl_matrix.h>
#include <gsl/gsl_multifit.h>

static const double Pi = 3.141592653589793;

static const double M = 2.0*469.459;	/* Nucleon Mass in MeV */

/* This program determines two counterterms from the eigen phase shifts
   computed at two different energies.
 */
double      
fit_ps_pert_counterterms_gc_1s (double *C0_1, 
				double k_data[], double d_data_1S0[], 
				int n_data, double C0_LO, double L0, int L, 
				double (*V0)(double p1, double p2),
				double (*V1)(double p1, double p2))
{
  int s;

  int status;

  /* The chi^2 value. */
  double chisq;

  int i, j, n = 1; /* number of variable to be fitted. */
  double k;

  double d1, d1_pre;
  double d2, d2_pre;
  double e, e_pre;

  double *d1_LO = malloc (n_data * sizeof (double));
  double *d2_LO = malloc (n_data * sizeof (double));
  double *e_LO = malloc (n_data * sizeof (double));

  double cot1;
  double cot2;
  double tane;
  double cos_2e;
  double sin_2e;
  
  double d1_p;

  double *d1_SL = malloc (n_data * sizeof (double));

  double *d1_C0 = malloc (n_data * sizeof (double));
  double *d1_C2 = malloc (n_data * sizeof (double));
  double *d1_C4 = malloc (n_data * sizeof (double));
  double *d1_C4p = malloc (n_data * sizeof (double));

  double R_LO;
  double iR_LO;

  double R_p;
  double Mk_p;

  double R_SL;
  
  double R_C0;
  double R_C2;
  double R_C4;
  double R_C4p;

  gsl_matrix *X_k, *cov;
  gsl_vector *y_K_M, *w_K_M;
  gsl_vector *c_v;

  gsl_multifit_linear_workspace *w = 
    gsl_multifit_linear_alloc (n_data, n);

  X_k = gsl_matrix_alloc (n_data, n);
  cov = gsl_matrix_alloc (n, n);

  y_K_M = gsl_vector_alloc (n_data);
  c_v = gsl_vector_alloc (n);

  w_K_M = gsl_vector_alloc (n_data);

  /* In first place we determine the LO phase shifts and the perturbative
     contribution coming from the different perturbative contributions.
  */
  d1_pre = 0.0;

  for (i = 0; i < n_data; i++)
    {
      k = k_data[i];

      ls_gc_uncoupled_pert_4s (&R_LO, &R_SL,
			       &R_C0, &R_C2, 
			       &R_C4, &R_C4p,
			       k, C0_LO, L0, L, V0, V1);

      cot1 =  - 4.0 * Pi / M / k / R_LO;

      d1 = 180.0 * atan (1.0 / cot1) / Pi;
	  
      if (fabs (d1 - d1_pre) > 90.0)
	{
	  if ((d1-d1_pre) < 0.0)
	    d1 += 180.0;
	  else
	    d1 -= 180.0;
	}
	  
      d1_pre = d1;

      d1_LO[i] = d1;

      /* Now we determine the perturbative contributions to the phase shifts
	 coming from different sources:

	 (i) Subleading potential:
       */
      R_p = R_SL;

      d1_p = - 4.0 * Pi / M / k * R_p
	/ R_LO / R_LO / (1 + cot1*cot1);

      d1_p = 180.0 * d1_p / Pi;
     
      d1_SL[i] = d1_p;

      /* (ii) C0 perturbation:
      */
      R_p = R_C0;

      d1_p = - 4.0 * Pi / M / k * R_p
	/ R_LO / R_LO / (1 + cot1*cot1);

      d1_p = 180.0 * d1_p / Pi;
     
      d1_C0[i] = d1_p;

      /* (ii) C2 perturbation:
      */
      R_p = R_C2;

      d1_p = - 4.0 * Pi / M / k * R_p
	/ R_LO / R_LO / (1 + cot1*cot1);

      d1_p = 180.0 * d1_p / Pi;
     
      d1_C2[i] = d1_p;

      /* (iii) C4 perturbation:
      */
      R_p = R_C4;

      d1_p = - 4.0 * Pi / M / k * R_p
	/ R_LO / R_LO / (1 + cot1*cot1);

      d1_p = 180.0 * d1_p / Pi;
     
      d1_C4[i] = d1_p;

      /* (iv) C4p perturbation:
      */
      R_p = R_C4p;

      d1_p = - 4.0 * Pi / M / k * R_p
	/ R_LO / R_LO / (1 + cot1*cot1);

      d1_p = 180.0 * d1_p / Pi;
     
      d1_C4p[i] = d1_p;
    }

  /* Now that we have all the contributions, we can prepare the linear fit:
   */

  for (i = 0; i < n_data; i++)
    {
      gsl_matrix_set (X_k, i, 0, d1_C0[i]);

      gsl_vector_set (y_K_M, i, d_data_1S0[i] - d1_LO[i] - d1_SL[i]);

      /* We may assign weights to make the low energy points more important:
	 for that the last argument should be 1.0 / k_data[i].
       */
      gsl_vector_set (w_K_M, i, 1.0);
    }

  status = gsl_multifit_wlinear (X_k, w_K_M, y_K_M, c_v, cov, &chisq, w);

  /* Now we obtain the two fitting parameters.
   */
  *C0_1 = gsl_vector_get (c_v, 0);

  gsl_matrix_free (X_k);
  gsl_matrix_free (cov);
  
  gsl_vector_free (y_K_M);
  gsl_vector_free (c_v);

  gsl_vector_free (w_K_M);

  gsl_multifit_linear_free (w);

  return chisq;
}

/* This program determines two counterterms from the eigen phase shifts
   computed at two different energies.
 */
double      
fit_ps_pert_counterterms_gc_2s (double *C0_1, double *C2_1, 
				double k_data[], double d_data_1S0[], 
				int n_data, double C0_LO, double L0, int L, 
				double (*V0)(double p1, double p2),
				double (*V1)(double p1, double p2))
{
  int s;

  int status;

  /* The chi^2 value. */
  double chisq;

  int i, j, n = 2; /* number of variable to be fitted. */
  double k;

  double d1, d1_pre;
  double d2, d2_pre;
  double e, e_pre;

  double *d1_LO = malloc (n_data * sizeof (double));
  double *d2_LO = malloc (n_data * sizeof (double));
  double *e_LO = malloc (n_data * sizeof (double));

  double cot1;
  double cot2;
  double tane;
  double cos_2e;
  double sin_2e;
  
  double d1_p;

  double *d1_SL = malloc (n_data * sizeof (double));

  double *d1_C0 = malloc (n_data * sizeof (double));
  double *d1_C2 = malloc (n_data * sizeof (double));
  double *d1_C4 = malloc (n_data * sizeof (double));
  double *d1_C4p = malloc (n_data * sizeof (double));

  double R_LO;
  double iR_LO;

  double R_p;
  double Mk_p;

  double R_SL;
  
  double R_C0;
  double R_C2;
  double R_C4;
  double R_C4p;

  gsl_matrix *X_k, *cov;
  gsl_vector *y_K_M, *w_K_M;
  gsl_vector *c_v;

  gsl_multifit_linear_workspace *w = 
    gsl_multifit_linear_alloc (n_data, n);

  X_k = gsl_matrix_alloc (n_data, n);
  cov = gsl_matrix_alloc (n, n);

  y_K_M = gsl_vector_alloc (n_data);
  c_v = gsl_vector_alloc (n);

  w_K_M = gsl_vector_alloc (n_data);

  /* In first place we determine the LO phase shifts and the perturbative
     contribution coming from the different perturbative contributions.
  */
  d1_pre = 0.0;

  for (i = 0; i < n_data; i++)
    {
      k = k_data[i];

      ls_gc_uncoupled_pert_4s (&R_LO, &R_SL,
			       &R_C0, &R_C2, 
			       &R_C4, &R_C4p,
			       k, C0_LO, L0, L, V0, V1);

      cot1 =  - 4.0 * Pi / M / k / R_LO;

      d1 = 180.0 * atan (1.0 / cot1) / Pi;
	  
      if (fabs (d1 - d1_pre) > 90.0)
	{
	  if ((d1-d1_pre) < 0.0)
	    d1 += 180.0;
	  else
	    d1 -= 180.0;
	}
	  
      d1_pre = d1;

      d1_LO[i] = d1;

      /* Now we determine the perturbative contributions to the phase shifts
	 coming from different sources:

	 (i) Subleading potential:
       */
      R_p = R_SL;

      d1_p = - 4.0 * Pi / M / k * R_p
	/ R_LO / R_LO / (1 + cot1*cot1);

      d1_p = 180.0 * d1_p / Pi;
     
      d1_SL[i] = d1_p;

      /* (ii) C0 perturbation:
      */
      R_p = R_C0;

      d1_p = - 4.0 * Pi / M / k * R_p
	/ R_LO / R_LO / (1 + cot1*cot1);

      d1_p = 180.0 * d1_p / Pi;
     
      d1_C0[i] = d1_p;

      /* (ii) C2 perturbation:
      */
      R_p = R_C2;

      d1_p = - 4.0 * Pi / M / k * R_p
	/ R_LO / R_LO / (1 + cot1*cot1);

      d1_p = 180.0 * d1_p / Pi;
     
      d1_C2[i] = d1_p;

      /* (iii) C4 perturbation:
      */
      R_p = R_C4;

      d1_p = - 4.0 * Pi / M / k * R_p
	/ R_LO / R_LO / (1 + cot1*cot1);

      d1_p = 180.0 * d1_p / Pi;
     
      d1_C4[i] = d1_p;

      /* (iv) C4p perturbation:
      */
      R_p = R_C4p;

      d1_p = - 4.0 * Pi / M / k * R_p
	/ R_LO / R_LO / (1 + cot1*cot1);

      d1_p = 180.0 * d1_p / Pi;
     
      d1_C4p[i] = d1_p;
    }

  /* Now that we have all the contributions, we can prepare the linear fit:
   */

  for (i = 0; i < n_data; i++)
    {
      gsl_matrix_set (X_k, i, 0, d1_C0[i]);
      gsl_matrix_set (X_k, i, 1, d1_C2[i]);

      gsl_vector_set (y_K_M, i, d_data_1S0[i] - d1_LO[i] - d1_SL[i]);

      /* We may assign weights to make the low energy points more important:
	 for that the last argument should be 1.0 / k_data[i].
       */
      gsl_vector_set (w_K_M, i, 1.0);
    }

  status = gsl_multifit_wlinear (X_k, w_K_M, y_K_M, c_v, cov, &chisq, w);

  /* Now we obtain the two fitting parameters.
   */
  *C0_1 = gsl_vector_get (c_v, 0);
  *C2_1 = gsl_vector_get (c_v, 1);

  gsl_matrix_free (X_k);
  gsl_matrix_free (cov);
  
  gsl_vector_free (y_K_M);
  gsl_vector_free (c_v);

  gsl_vector_free (w_K_M);

  gsl_multifit_linear_free (w);

  return chisq;
}

/* This program determines two counterterms from the eigen phase shifts
   computed at two different energies.
 */
double      
fit_ps_pert_counterterms_gc_3s (double *C0_1, double *C2_1, double *C4_1, 
				double k_data[], double d_data_1S0[], 
				int n_data, double C0_LO, double L0, int L, 
				double (*V0)(double p1, double p2),
				double (*V1)(double p1, double p2))
{
  int s;

  int status;

  /* The chi^2 value. */
  double chisq;

  int i, j, n = 3; /* number of variable to be fitted. */
  double k;

  double d1, d1_pre;
  double d2, d2_pre;
  double e, e_pre;

  double *d1_LO = malloc (n_data * sizeof (double));
  double *d2_LO = malloc (n_data * sizeof (double));
  double *e_LO = malloc (n_data * sizeof (double));

  double cot1;
  double cot2;
  double tane;
  double cos_2e;
  double sin_2e;
  
  double d1_p;

  double *d1_SL = malloc (n_data * sizeof (double));

  double *d1_C0 = malloc (n_data * sizeof (double));
  double *d1_C2 = malloc (n_data * sizeof (double));
  double *d1_C4 = malloc (n_data * sizeof (double));
  double *d1_C4p = malloc (n_data * sizeof (double));

  double R_LO;
  double iR_LO;

  double R_p;
  double Mk_p;

  double R_SL;
  
  double R_C0;
  double R_C2;
  double R_C4;
  double R_C4p;

  gsl_matrix *X_k, *cov;
  gsl_vector *y_K_M, *w_K_M;
  gsl_vector *c_v;

  gsl_multifit_linear_workspace *w = 
    gsl_multifit_linear_alloc (n_data, n);

  X_k = gsl_matrix_alloc (n_data, n);
  cov = gsl_matrix_alloc (n, n);

  y_K_M = gsl_vector_alloc (n_data);
  c_v = gsl_vector_alloc (n);

  w_K_M = gsl_vector_alloc (n_data);

  /* In first place we determine the LO phase shifts and the perturbative
     contribution coming from the different perturbative contributions.
  */
  d1_pre = 0.0;

  for (i = 0; i < n_data; i++)
    {
      k = k_data[i];

      ls_gc_uncoupled_pert_4s (&R_LO, &R_SL,
			       &R_C0, &R_C2, 
			       &R_C4, &R_C4p,
			       k, C0_LO, L0, L, V0, V1);

      cot1 =  - 4.0 * Pi / M / k / R_LO;

      d1 = 180.0 * atan (1.0 / cot1) / Pi;
	  
      if (fabs (d1 - d1_pre) > 90.0)
	{
	  if ((d1-d1_pre) < 0.0)
	    d1 += 180.0;
	  else
	    d1 -= 180.0;
	}
	  
      d1_pre = d1;

      d1_LO[i] = d1;

      /* Now we determine the perturbative contributions to the phase shifts
	 coming from different sources:

	 (i) Subleading potential:
       */
      R_p = R_SL;

      d1_p = - 4.0 * Pi / M / k * R_p
	/ R_LO / R_LO / (1 + cot1*cot1);

      d1_p = 180.0 * d1_p / Pi;
     
      d1_SL[i] = d1_p;

      /* (ii) C0 perturbation:
      */
      R_p = R_C0;

      d1_p = - 4.0 * Pi / M / k * R_p
	/ R_LO / R_LO / (1 + cot1*cot1);

      d1_p = 180.0 * d1_p / Pi;
     
      d1_C0[i] = d1_p;

      /* (ii) C2 perturbation:
      */
      R_p = R_C2;

      d1_p = - 4.0 * Pi / M / k * R_p
	/ R_LO / R_LO / (1 + cot1*cot1);

      d1_p = 180.0 * d1_p / Pi;
     
      d1_C2[i] = d1_p;

      /* (iii) C4 perturbation:
      */
      R_p = R_C4;

      d1_p = - 4.0 * Pi / M / k * R_p
	/ R_LO / R_LO / (1 + cot1*cot1);

      d1_p = 180.0 * d1_p / Pi;
     
      d1_C4[i] = d1_p;

      /* (iv) C4p perturbation:
      */
      R_p = R_C4p;

      d1_p = - 4.0 * Pi / M / k * R_p
	/ R_LO / R_LO / (1 + cot1*cot1);

      d1_p = 180.0 * d1_p / Pi;
     
      d1_C4p[i] = d1_p;
    }

  /* Now that we have all the contributions, we can prepare the linear fit:
   */

  for (i = 0; i < n_data; i++)
    {
      gsl_matrix_set (X_k, i, 0, d1_C0[i]);
      gsl_matrix_set (X_k, i, 1, d1_C2[i]);
      gsl_matrix_set (X_k, i, 2, d1_C4[i]);

      gsl_vector_set (y_K_M, i, d_data_1S0[i] - d1_LO[i] - d1_SL[i]);

      /* We may assign weights to make the low energy points more important:
	 for that the last argument should be 1.0 / k_data[i].
       */
      gsl_vector_set (w_K_M, i, 1.0);
    }

  status = gsl_multifit_wlinear (X_k, w_K_M, y_K_M, c_v, cov, &chisq, w);

  /* Now we obtain the two fitting parameters.
   */
  *C0_1 = gsl_vector_get (c_v, 0);
  *C2_1 = gsl_vector_get (c_v, 1);
  *C4_1 = gsl_vector_get (c_v, 2);

  gsl_matrix_free (X_k);
  gsl_matrix_free (cov);
  
  gsl_vector_free (y_K_M);
  gsl_vector_free (c_v);

  gsl_vector_free (w_K_M);

  gsl_multifit_linear_free (w);

  return chisq;
}

/* This program determines two counterterms from the eigen phase shifts
   computed at two different energies.
 */
double      
fit_ps_pert_counterterms_gc_4s (double *C0_1, double *C2_1,
				double *C4_1, double *C4p_1,
				double k_data[], double d_data_1S0[], 
				int n_data, double C0_LO, double L0, int L, 
				double (*V0)(double p1, double p2),
				double (*V1)(double p1, double p2))
{
  int s;

  int status;

  /* The chi^2 value. */
  double chisq;

  int i, j, n = 4; /* number of variable to be fitted. */
  double k;

  double d1, d1_pre;
  double d2, d2_pre;
  double e, e_pre;

  double *d1_LO = malloc (n_data * sizeof (double));
  double *d2_LO = malloc (n_data * sizeof (double));
  double *e_LO = malloc (n_data * sizeof (double));

  double cot1;
  double cot2;
  double tane;
  double cos_2e;
  double sin_2e;
  
  double d1_p;

  double *d1_SL = malloc (n_data * sizeof (double));

  double *d1_C0 = malloc (n_data * sizeof (double));
  double *d1_C2 = malloc (n_data * sizeof (double));
  double *d1_C4 = malloc (n_data * sizeof (double));
  double *d1_C4p = malloc (n_data * sizeof (double));

  double R_LO;
  double iR_LO;

  double R_p;
  double Mk_p;

  double R_SL;
  
  double R_C0;
  double R_C2;
  double R_C4;
  double R_C4p;

  gsl_matrix *X_k, *cov;
  gsl_vector *y_K_M, *w_K_M;
  gsl_vector *c_v;

  gsl_multifit_linear_workspace *w = 
    gsl_multifit_linear_alloc (n_data, n);

  X_k = gsl_matrix_alloc (n_data, n);
  cov = gsl_matrix_alloc (n, n);

  y_K_M = gsl_vector_alloc (n_data);
  c_v = gsl_vector_alloc (n);

  w_K_M = gsl_vector_alloc (n_data);

  /* In first place we determine the LO phase shifts and the perturbative
     contribution coming from the different perturbative contributions.
  */
  d1_pre = 0.0;

  for (i = 0; i < n_data; i++)
    {
      k = k_data[i];

      ls_gc_uncoupled_pert_4s (&R_LO, &R_SL,
			       &R_C0, &R_C2, 
			       &R_C4, &R_C4p,
			       k, C0_LO, L0, L, V0, V1);

      cot1 =  - 4.0 * Pi / M / k / R_LO;

      d1 = 180.0 * atan (1.0 / cot1) / Pi;
	  
      if (fabs (d1 - d1_pre) > 90.0)
	{
	  if ((d1-d1_pre) < 0.0)
	    d1 += 180.0;
	  else
	    d1 -= 180.0;
	}
	  
      d1_pre = d1;

      d1_LO[i] = d1;

      /* Now we determine the perturbative contributions to the phase shifts
	 coming from different sources:

	 (i) Subleading potential:
       */
      R_p = R_SL;

      d1_p = - 4.0 * Pi / M / k * R_p
	/ R_LO / R_LO / (1 + cot1*cot1);

      d1_p = 180.0 * d1_p / Pi;
     
      d1_SL[i] = d1_p;

      /* (ii) C0 perturbation:
      */
      R_p = R_C0;

      d1_p = - 4.0 * Pi / M / k * R_p
	/ R_LO / R_LO / (1 + cot1*cot1);

      d1_p = 180.0 * d1_p / Pi;
     
      d1_C0[i] = d1_p;

      /* (ii) C2 perturbation:
      */
      R_p = R_C2;

      d1_p = - 4.0 * Pi / M / k * R_p
	/ R_LO / R_LO / (1 + cot1*cot1);

      d1_p = 180.0 * d1_p / Pi;
     
      d1_C2[i] = d1_p;

      /* (iii) C4 perturbation:
      */
      R_p = R_C4;

      d1_p = - 4.0 * Pi / M / k * R_p
	/ R_LO / R_LO / (1 + cot1*cot1);

      d1_p = 180.0 * d1_p / Pi;
     
      d1_C4[i] = d1_p;

      /* (iv) C4p perturbation:
      */
      R_p = R_C4p;

      d1_p = - 4.0 * Pi / M / k * R_p
	/ R_LO / R_LO / (1 + cot1*cot1);

      d1_p = 180.0 * d1_p / Pi;
     
      d1_C4p[i] = d1_p;
    }

  /* Now that we have all the contributions, we can prepare the linear fit:
   */

  for (i = 0; i < n_data; i++)
    {
      gsl_matrix_set (X_k, i, 0, d1_C0[i]);
      gsl_matrix_set (X_k, i, 1, d1_C2[i]);
      gsl_matrix_set (X_k, i, 2, d1_C4[i]);
      gsl_matrix_set (X_k, i, 3, d1_C4p[i]);

      gsl_vector_set (y_K_M, i, d_data_1S0[i] - d1_LO[i] - d1_SL[i]);

      /* We may assign weights to make the low energy points more important:
	 for that the last argument should be 1.0 / k_data[i].
       */
      gsl_vector_set (w_K_M, i, 1.0);
    }

  status = gsl_multifit_wlinear (X_k, w_K_M, y_K_M, c_v, cov, &chisq, w);

  /* Now we obtain the two fitting parameters.
   */
  *C0_1 = gsl_vector_get (c_v, 0);
  *C2_1 = gsl_vector_get (c_v, 1);
  *C4_1 = gsl_vector_get (c_v, 2);
  *C4p_1 = gsl_vector_get (c_v, 3);

  gsl_matrix_free (X_k);
  gsl_matrix_free (cov);
  
  gsl_vector_free (y_K_M);
  gsl_vector_free (c_v);

  gsl_vector_free (w_K_M);

  gsl_multifit_linear_free (w);

  return chisq;
}

/* This program determines two counterterms from the eigen phase shifts
   computed at two different energies.
 */
double      
fit_ps_pert_counterterms_gc_4s_alt (double *C0_1, double *C2_1,
				    double *C4_1, double *C4p_1,
				    double k_data[], double d_data_1S0[], 
				    int n_data, double C0_LO, double C2_LO,
				    double L0, int L, 
				    double (*V0)(double p1, double p2),
				    double (*V1)(double p1, double p2))
{
  int s;

  int status;

  /* The chi^2 value. */
  double chisq;

  int i, j, n = 4; /* number of variable to be fitted. */
  double k;

  double d1, d1_pre;
  double d2, d2_pre;
  double e, e_pre;

  double *d1_LO = malloc (n_data * sizeof (double));
  double *d2_LO = malloc (n_data * sizeof (double));
  double *e_LO = malloc (n_data * sizeof (double));

  double cot1;
  double cot2;
  double tane;
  double cos_2e;
  double sin_2e;
  
  double d1_p;

  double *d1_SL = malloc (n_data * sizeof (double));

  double *d1_C0 = malloc (n_data * sizeof (double));
  double *d1_C2 = malloc (n_data * sizeof (double));
  double *d1_C4 = malloc (n_data * sizeof (double));
  double *d1_C4p = malloc (n_data * sizeof (double));

  double R_LO;
  double iR_LO;

  double R_p;
  double Mk_p;

  double R_SL;
  
  double R_C0;
  double R_C2;
  double R_C4;
  double R_C4p;

  gsl_matrix *X_k, *cov;
  gsl_vector *y_K_M, *w_K_M;
  gsl_vector *c_v;

  gsl_multifit_linear_workspace *w = 
    gsl_multifit_linear_alloc (n_data, n);

  X_k = gsl_matrix_alloc (n_data, n);
  cov = gsl_matrix_alloc (n, n);

  y_K_M = gsl_vector_alloc (n_data);
  c_v = gsl_vector_alloc (n);

  w_K_M = gsl_vector_alloc (n_data);

  /* In first place we determine the LO phase shifts and the perturbative
     contribution coming from the different perturbative contributions.
  */
  d1_pre = 0.0;

  for (i = 0; i < n_data; i++)
    {
      k = k_data[i];

      ls_gc_uncoupled_pert_4s_alt (&R_LO, &R_SL,
				   &R_C0, &R_C2, 
				   &R_C4, &R_C4p,
				   k, C0_LO, C2_LO, L0, L, V0, V1);

      cot1 =  - 4.0 * Pi / M / k / R_LO;

      d1 = 180.0 * atan (1.0 / cot1) / Pi;
	  
      if (fabs (d1 - d1_pre) > 90.0)
	{
	  if ((d1-d1_pre) < 0.0)
	    d1 += 180.0;
	  else
	    d1 -= 180.0;
	}
	  
      d1_pre = d1;

      d1_LO[i] = d1;

      /* Now we determine the perturbative contributions to the phase shifts
	 coming from different sources:

	 (i) Subleading potential:
       */
      R_p = R_SL;

      d1_p = - 4.0 * Pi / M / k * R_p
	/ R_LO / R_LO / (1 + cot1*cot1);

      d1_p = 180.0 * d1_p / Pi;
     
      d1_SL[i] = d1_p;

      /* (ii) C0 perturbation:
      */
      R_p = R_C0;

      d1_p = - 4.0 * Pi / M / k * R_p
	/ R_LO / R_LO / (1 + cot1*cot1);

      d1_p = 180.0 * d1_p / Pi;
     
      d1_C0[i] = d1_p;

      /* (ii) C2 perturbation:
      */
      R_p = R_C2;

      d1_p = - 4.0 * Pi / M / k * R_p
	/ R_LO / R_LO / (1 + cot1*cot1);

      d1_p = 180.0 * d1_p / Pi;
     
      d1_C2[i] = d1_p;

      /* (iii) C4 perturbation:
      */
      R_p = R_C4;

      d1_p = - 4.0 * Pi / M / k * R_p
	/ R_LO / R_LO / (1 + cot1*cot1);

      d1_p = 180.0 * d1_p / Pi;
     
      d1_C4[i] = d1_p;

      /* (iv) C4p perturbation:
      */
      R_p = R_C4p;

      d1_p = - 4.0 * Pi / M / k * R_p
	/ R_LO / R_LO / (1 + cot1*cot1);

      d1_p = 180.0 * d1_p / Pi;
     
      d1_C4p[i] = d1_p;
    }

  /* Now that we have all the contributions, we can prepare the linear fit:
   */

  for (i = 0; i < n_data; i++)
    {
      gsl_matrix_set (X_k, i, 0, d1_C0[i]);
      gsl_matrix_set (X_k, i, 1, d1_C2[i]);
      gsl_matrix_set (X_k, i, 2, d1_C4[i]);
      gsl_matrix_set (X_k, i, 3, d1_C4p[i]);

      gsl_vector_set (y_K_M, i, d_data_1S0[i] - d1_LO[i] - d1_SL[i]);

      /* We may assign weights to make the low energy points more important:
	 for that the last argument should be 1.0 / k_data[i].
       */
      gsl_vector_set (w_K_M, i, 1.0);
    }

  status = gsl_multifit_wlinear (X_k, w_K_M, y_K_M, c_v, cov, &chisq, w);

  /* Now we obtain the two fitting parameters.
   */
  *C0_1 = gsl_vector_get (c_v, 0);
  *C2_1 = gsl_vector_get (c_v, 1);
  *C4_1 = gsl_vector_get (c_v, 2);
  *C4p_1 = gsl_vector_get (c_v, 3);

  gsl_matrix_free (X_k);
  gsl_matrix_free (cov);
  
  gsl_vector_free (y_K_M);
  gsl_vector_free (c_v);

  gsl_vector_free (w_K_M);

  gsl_multifit_linear_free (w);

  return chisq;
}
