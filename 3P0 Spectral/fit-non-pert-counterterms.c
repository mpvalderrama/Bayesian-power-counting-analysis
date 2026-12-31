/* Program for fitting the counterterms non-perturbatively to
   the phase shifts.
 */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include "lippmann-schwinger.h"

#include <gsl/gsl_errno.h>
#include <gsl/gsl_vector.h>
#include <gsl/gsl_multimin.h>
#include <gsl/gsl_roots.h>

#define MAX_ITER	5000 	/* Maximum number of iterations. */

#define ACCURACY	1.e-23

extern const double Pi;
extern const double M;

extern const double epsilon;

/* Data structure for the LO fit:
 */
struct min_data_lo
{
  int n_data;
  double *k_cm_data;
  
  double *d_data;
  double *err_data;
  
  double L0;

  int L;

  double (*V)(double p1, double p2);
};

/* Functions for fitting the data, 4 counterterms:
 */
double
chi_min_4c (double C0, double C2, double C4, double C4p,
	    double k_cm_data[],
	    double d_data[], double e_data[],
	    int n_data, double L0, int L,
	    double (*V)(double p1, double p2))
{
  double chi2 = 0.0;

  int i;

  double R; 
  double d, cotd, k_cm;

  double w;

  for (i = 0; i < n_data; i++)
    {
      k_cm = k_cm_data[i];

      ls_gc_uncoupled_4c (&R, k_cm, C0, C2, C4, C4p, L0, L, V);

      cotd = - 4.0 * Pi / M / k_cm / R;
      
      w = 1.0/e_data[i];
      
      d = 180.0 * atan (1.0 / cotd) / Pi;
      
      chi2 += (d - d_data[i])*(d - d_data[i]) *w*w;

      /*
      printf ("%f\t%f\n", k_cm, d);
      */
    }

  return chi2;
}


double
chi_min_4c_wrapper (const gsl_vector *pol, void *params)
{
  double chi2;

  double C0 = gsl_vector_get (pol, 0);
  double C2 = gsl_vector_get (pol, 1);
  double C4 = gsl_vector_get (pol, 2);
  double C4p = gsl_vector_get (pol, 3);

  struct min_data_lo *data = (struct min_data_lo *) params;
  
  chi2 = chi_min_4c (C0, C2, C4, C4p,
		     data->k_cm_data,
		     data->d_data, data->err_data,
		     data->n_data,
		     data->L0, data->L, data->V);

  return chi2;
}


/* Here we write the main program for fitting the phase shifts:
 */
double
ps_fit_4c (double *C0, double *C2, double *C4, double *C4p,
	   double C0_step, double C2_step,
	   double C4_step, double C4p_step,
	   double k_cm_data[],
	   double d_data[], double e_data[],
	   int n_data,
	   double L0, int L, double (*V)(double p1, double p2))
{
  int status;
  int i, iter = 0, max_iter = MAX_ITER;

  double size;

  double chi2;

  double k_cm, d;

  gsl_vector *pol_ini = gsl_vector_alloc (4);
  gsl_vector *pol_step = gsl_vector_alloc (4);

  struct min_data_lo data;

  const gsl_multimin_fminimizer_type *T = gsl_multimin_fminimizer_nmsimplex;
  gsl_multimin_fminimizer *s = gsl_multimin_fminimizer_alloc (T, 4);

  gsl_multimin_function F = {&chi_min_4c_wrapper, 4, NULL};

  /* Now we can fill in the data structures and complete the declaration of
     the function to minimize.
   */
  data.n_data = n_data;
  data.k_cm_data = k_cm_data;

  /* Beware the correct choice of data here! */

  data.d_data = d_data;
  data.err_data = e_data;

  data.L0 = L0;
  data.L = L;

  data.V = V;
  
  F.params = &data;

  /* We set the inital points for the simplex:
   */
  
  gsl_vector_set (pol_ini, 0, *C0);
  gsl_vector_set (pol_step, 0, C0_step);
  
  gsl_vector_set (pol_ini, 1, *C2);
  gsl_vector_set (pol_step, 1, C2_step);
  
  gsl_vector_set (pol_ini, 2, *C4);
  gsl_vector_set (pol_step, 2, C4_step);
  
  gsl_vector_set (pol_ini, 3, *C4p);
  gsl_vector_set (pol_step, 3, C4p_step);
  
  gsl_multimin_fminimizer_set (s, &F, pol_ini, pol_step);

  do
    {
      iter++;
      status = gsl_multimin_fminimizer_iterate (s);

      size = gsl_multimin_fminimizer_size (s);
      status = gsl_multimin_test_size (size, ACCURACY);

      printf ("%5d ", iter);

      for (i=0; i < 4; i++)
	{
	  printf ("%.3e ", gsl_vector_get (s->x, i));
	}

      printf ("f() = %.3e size = %.3e\n", s->fval, size);
    }
  while (status == GSL_CONTINUE && iter < max_iter);

  *C0 = gsl_vector_get (s->x, 0);
  *C2 = gsl_vector_get (s->x, 1);
  *C4 = gsl_vector_get (s->x, 2);
  *C4p = gsl_vector_get (s->x, 3);

  chi2 = s->fval;
  
  gsl_vector_free (pol_ini);
  gsl_vector_free (pol_step);

  gsl_multimin_fminimizer_free (s);

  return chi2;
}

/*************************************************** 
 * Functions for fitting the data, 3 counterterms: *
 ***************************************************/
double
chi_min_3c (double C0, double C2, double C4,
	    double k_cm_data[],
	    double d_data[], double e_data[],
	    int n_data, double L0, int L,
	    double (*V)(double p1, double p2))
{
  double chi2 = 0.0;

  int i;

  double R; 
  double d, cotd, k_cm;

  double w;

  for (i = 0; i < n_data; i++)
    {
      k_cm = k_cm_data[i];

      ls_gc_uncoupled_3c (&R, k_cm, C0, C2, C4, L0, L, V);

      cotd = - 4.0 * Pi / M / k_cm / R;
      
      w = 1.0/e_data[i];
      
      d = 180.0 * atan (1.0 / cotd) / Pi;
      
      chi2 += (d - d_data[i])*(d - d_data[i]) *w*w;

      /*
      printf ("%f\t%f\n", k_cm, d);
      */
    }

  return chi2;
}


double
chi_min_3c_wrapper (const gsl_vector *pol, void *params)
{
  double chi2;

  double C0 = gsl_vector_get (pol, 0);
  double C2 = gsl_vector_get (pol, 1);
  double C4 = gsl_vector_get (pol, 2);

  struct min_data_lo *data = (struct min_data_lo *) params;
  
  chi2 = chi_min_3c (C0, C2, C4, 
		     data->k_cm_data,
		     data->d_data, data->err_data,
		     data->n_data,
		     data->L0, data->L, data->V);

  return chi2;
}


/* Here we write the main program for fitting the phase shifts:
 */
double
ps_fit_3c (double *C0, double *C2, double *C4, 
	   double C0_step, double C2_step,
	   double C4_step, 
	   double k_cm_data[],
	   double d_data[], double e_data[],
	   int n_data,
	   double L0, int L, double (*V)(double p1, double p2))
{
  int status;
  int i, iter = 0, max_iter = MAX_ITER;

  double size;

  double chi2;

  double k_cm, d;

  gsl_vector *pol_ini = gsl_vector_alloc (3);
  gsl_vector *pol_step = gsl_vector_alloc (3);

  struct min_data_lo data;

  const gsl_multimin_fminimizer_type *T = gsl_multimin_fminimizer_nmsimplex;
  gsl_multimin_fminimizer *s = gsl_multimin_fminimizer_alloc (T, 3);

  gsl_multimin_function F = {&chi_min_3c_wrapper, 3, NULL};

  /* Now we can fill in the data structures and complete the declaration of
     the function to minimize.
   */
  data.n_data = n_data;
  data.k_cm_data = k_cm_data;

  /* Beware the correct choice of data here! */

  data.d_data = d_data;
  data.err_data = e_data;

  data.L0 = L0;
  data.L = L;

  data.V = V;
  
  F.params = &data;

  /* We set the inital points for the simplex:
   */
  
  gsl_vector_set (pol_ini, 0, *C0);
  gsl_vector_set (pol_step, 0, C0_step);
  
  gsl_vector_set (pol_ini, 1, *C2);
  gsl_vector_set (pol_step, 1, C2_step);
  
  gsl_vector_set (pol_ini, 2, *C4);
  gsl_vector_set (pol_step, 2, C4_step);
 
  gsl_multimin_fminimizer_set (s, &F, pol_ini, pol_step);

  do
    {
      iter++;
      status = gsl_multimin_fminimizer_iterate (s);

      size = gsl_multimin_fminimizer_size (s);
      status = gsl_multimin_test_size (size, ACCURACY);

      printf ("%5d ", iter);

      for (i=0; i < 3; i++)
	{
	  printf ("%.3e ", gsl_vector_get (s->x, i));
	}

      printf ("f() = %.3e size = %.3e\n", s->fval, size);
    }
  while (status == GSL_CONTINUE && iter < max_iter);

  *C0 = gsl_vector_get (s->x, 0);
  *C2 = gsl_vector_get (s->x, 1);
  *C4 = gsl_vector_get (s->x, 2);

  chi2 = s->fval;
  
  gsl_vector_free (pol_ini);
  gsl_vector_free (pol_step);

  gsl_multimin_fminimizer_free (s);

  return chi2;
}

/*************************************************** 
 * Functions for fitting the data, 2 counterterms: *
 ***************************************************/

double
chi_min_2c (double C0, double C2, 
	    double k_cm_data[],
	    double d_data[], double e_data[],
	    int n_data, double L0, int L,
	    double (*V)(double p1, double p2))
{
  double chi2 = 0.0;

  int i;

  double R; 
  double d, cotd, k_cm;

  double w;

  for (i = 0; i < n_data; i++)
    {
      k_cm = k_cm_data[i];

      ls_gc_uncoupled_2c (&R, k_cm, C0, C2, L0, L, V);

      cotd = - 4.0 * Pi / M / k_cm / R;
      
      w = 1.0/e_data[i];
      
      d = 180.0 * atan (1.0 / cotd) / Pi;
      
      chi2 += (d - d_data[i])*(d - d_data[i]) *w*w;

      /*
      printf ("%f\t%f\n", k_cm, d);
      */
    }

  return chi2;
}


double
chi_min_2c_wrapper (const gsl_vector *pol, void *params)
{
  double chi2;

  double C0 = gsl_vector_get (pol, 0);
  double C2 = gsl_vector_get (pol, 1);

  struct min_data_lo *data = (struct min_data_lo *) params;
  
  chi2 = chi_min_2c (C0, C2,
		     data->k_cm_data,
		     data->d_data, data->err_data,
		     data->n_data,
		     data->L0, data->L, data->V);

  return chi2;
}


/* Here we write the main program for fitting the phase shifts:
 */
double
ps_fit_2c (double *C0, double *C2, 
	   double C0_step, double C2_step,
	   double k_cm_data[],
	   double d_data[], double e_data[],
	   int n_data,
	   double L0, int L, double (*V)(double p1, double p2))
{
  int status;
  int i, iter = 0, max_iter = MAX_ITER;

  double size;

  double chi2;

  double k_cm, d;

  gsl_vector *pol_ini = gsl_vector_alloc (2);
  gsl_vector *pol_step = gsl_vector_alloc (2);

  struct min_data_lo data;

  const gsl_multimin_fminimizer_type *T = gsl_multimin_fminimizer_nmsimplex;
  gsl_multimin_fminimizer *s = gsl_multimin_fminimizer_alloc (T, 2);

  gsl_multimin_function F = {&chi_min_2c_wrapper, 2, NULL};

  /* Now we can fill in the data structures and complete the declaration of
     the function to minimize.
   */
  data.n_data = n_data;
  data.k_cm_data = k_cm_data;

  /* Beware the correct choice of data here! */

  data.d_data = d_data;
  data.err_data = e_data;

  data.L0 = L0;
  data.L = L;

  data.V = V;
  
  F.params = &data;

  /* We set the inital points for the simplex:
   */
  
  gsl_vector_set (pol_ini, 0, *C0);
  gsl_vector_set (pol_step, 0, C0_step);
  
  gsl_vector_set (pol_ini, 1, *C2);
  gsl_vector_set (pol_step, 1, C2_step);
  
  gsl_multimin_fminimizer_set (s, &F, pol_ini, pol_step);

  do
    {
      iter++;
      status = gsl_multimin_fminimizer_iterate (s);

      size = gsl_multimin_fminimizer_size (s);
      status = gsl_multimin_test_size (size, ACCURACY);

      printf ("%5d ", iter);

      for (i=0; i < 2; i++)
	{
	  printf ("%.3e ", gsl_vector_get (s->x, i));
	}

      printf ("f() = %.3e size = %.3e\n", s->fval, size);
    }
  while (status == GSL_CONTINUE && iter < max_iter);

  *C0 = gsl_vector_get (s->x, 0);
  *C2 = gsl_vector_get (s->x, 1);

  chi2 = s->fval;
  
  gsl_vector_free (pol_ini);
  gsl_vector_free (pol_step);

  gsl_multimin_fminimizer_free (s);

  return chi2;
}


/************************************************** 
 * Functions for fitting the data, 1 counterterm: *
 **************************************************/

double
chi_min_1c (double C0,
	    double k_cm_data[],
	    double d_data[], double e_data[],
	    int n_data, double L0, int L,
	    double (*V)(double p1, double p2))
{
  double chi2 = 0.0;

  int i;

  double R; 
  double d, cotd, k_cm;

  double w;

  for (i = 0; i < n_data; i++)
    {
      k_cm = k_cm_data[i];

      ls_gc_uncoupled (&R, k_cm, C0, L0, L, V);

      cotd = - 4.0 * Pi / M / k_cm / R;
      
      w = 1.0/e_data[i];
      
      d = 180.0 * atan (1.0 / cotd) / Pi;
      
      chi2 += (d - d_data[i])*(d - d_data[i]) *w*w;
    }

  return chi2;
}


double
chi_min_1c_wrapper (const gsl_vector *pol, void *params)
{
  double chi2;

  double C0 = gsl_vector_get (pol, 0);

  struct min_data_lo *data = (struct min_data_lo *) params;
  
  chi2 = chi_min_1c (C0,
		     data->k_cm_data,
		     data->d_data, data->err_data,
		     data->n_data,
		     data->L0, data->L, data->V);

  return chi2;
}


/* Here we write the main program for fitting the phase shifts:
 */
double
ps_fit_1c (double *C0, double C0_step, 
	   double k_cm_data[],
	   double d_data[], double e_data[],
	   int n_data,
	   double L0, int L, double (*V)(double p1, double p2))
{
  int status;
  int i, iter = 0, max_iter = MAX_ITER;

  double size;

  double chi2;

  double k_cm, d;

  gsl_vector *pol_ini = gsl_vector_alloc (1);
  gsl_vector *pol_step = gsl_vector_alloc (1);

  struct min_data_lo data;

  const gsl_multimin_fminimizer_type *T = gsl_multimin_fminimizer_nmsimplex;
  gsl_multimin_fminimizer *s = gsl_multimin_fminimizer_alloc (T, 1);

  gsl_multimin_function F = {&chi_min_1c_wrapper, 1, NULL};

  /* Now we can fill in the data structures and complete the declaration of
     the function to minimize.
   */
  data.n_data = n_data;
  data.k_cm_data = k_cm_data;

  /* Beware the correct choice of data here! */

  data.d_data = d_data;
  data.err_data = e_data;

  data.L0 = L0;
  data.L = L;

  data.V = V;
  
  F.params = &data;

  /* We set the inital points for the simplex:
   */
  
  gsl_vector_set (pol_ini, 0, *C0);
  gsl_vector_set (pol_step, 0, C0_step);
  
  gsl_multimin_fminimizer_set (s, &F, pol_ini, pol_step);

  do
    {
      iter++;
      status = gsl_multimin_fminimizer_iterate (s);

      size = gsl_multimin_fminimizer_size (s);
      status = gsl_multimin_test_size (size, ACCURACY);

      printf ("%5d ", iter);

      for (i=0; i < 1; i++)
	{
	  printf ("%.3e ", gsl_vector_get (s->x, i));
	}

      printf ("f() = %.3e size = %.3e\n", s->fval, size);
    }
  while (status == GSL_CONTINUE && iter < max_iter);

  *C0 = gsl_vector_get (s->x, 0);

  chi2 = s->fval;
  
  gsl_vector_free (pol_ini);
  gsl_vector_free (pol_step);

  gsl_multimin_fminimizer_free (s);

  return chi2;
}
