/* Programs for evaluating the bayesian likelihood within EFT.
 */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include <gsl/gsl_sf_lambert.h>
#include <gsl/gsl_integration.h>

#define N_INTEG         16   /* Gauss integration points */
#define ACCURACY	1.e-11  /* Integration accuracy */

extern const double Pi;

struct L_params
{
  int n_params;
  double chi;

  double w;
  double h;
};

/* Here I write down the naive version of the integrals required
   for calculating the Bayesian preference, so to speak:

   this version implements the required expressions
   for the integrands verbatim, which is not ideal
   owing to the extreme values that often happen
   when evaluating it.
 */
double
L_integrand_naive (double x, void *params)
{
  struct L_params *p = (struct L_params *) params;
  
  int n = p->n_params;
  double chi = p->chi;

  double s = log(2.0);

  double inte = exp (- x*x/2.0/s/s - n*x - chi*exp(-2.0*x)/2.0 );
  
  return inte;
}

double
L_integration_naive (double chi, int n)
{
  double log_val;
  double L_val, L_err;
  
  struct L_params params = {n, chi, 0.0, 0.0};

  const int n_limit = N_INTEG;
  gsl_integration_workspace
    *w = gsl_integration_workspace_alloc (n_limit);

  /* The function to integrate: */
  gsl_function F = {&L_integrand_naive, &params};   

  int status = gsl_integration_qagi(&F, ACCURACY, ACCURACY,
				    n_limit, w, &L_val, &L_err);
  
  gsl_integration_workspace_free(w);

  log_val = log(L_val);
  
  return log_val;
}

/* Now I implement a more sophisticated version that is more suitable
   for large values of the log-Bayes likelihood.

   The trick for achieving a better convergence is to rewrite
   the original integral as:

   \int dx e^{-f(x)} = e^{-f(x_0)} \int x e^{-(f(x) - f(x_0))}

   with x_0 the minimum of f(x), df/dx = 0 for x = x_0.

   After that, one makes the change of variables x = x_0 + h y,
   with h = 1 / sqrt(f''(x)) at x = x_0, and one obtains:

   \int dx e^{-f(x)} = e^{-f(x_0)} h \int y e^{-g(y)}

   where:

   f(x) = x*x/2.0/s/s + n*x + chi*exp(-2.0*x)/2.0

   x_0 = w/2 - n *s*s

   w = W_0 (2.0 * s*s * chi*exp(2.0*n*s*s)) with W_0 the main branch
   of the Lambert W function

   g(y) = h*h*y*y/2.0/s/s  +
          (w/4.0/s/s) * (exp(-2.0*h*y) - 1.0 + 2.0*h*y))

   First, we implement the integrand, e^{-g(y)}, and then
   the integral via quadrature/
 */
double
L_integrand (double y, void *params)
{
  struct L_params *p = (struct L_params *) params;
  
  double w = p->w;
  double h = p->h;
  
  double s = log(2.0);

  double inte = exp (- h*h*y*y/2.0/s/s  -
		     (w/4.0/s/s) * (exp(-2.0*h*y) - 1.0 + 2.0*h*y));
  
  return inte;
}

/* Now we integrate the integrand:
 */
double
L_integration (double chi, int n)
{
  double log_val;
  double L_val, L_err;

  double s = log(2.0);

  gsl_sf_result w_res;

  int lambert_status =
    gsl_sf_lambert_W0_e (2.0 * s*s * chi*exp(2.0*n*s*s), &w_res);

  double w = w_res.val;
    
  double h = s / sqrt(1.0 + w);
  
  double x_0 = w / 2.0 - n * s*s;
  
  struct L_params params = {0.0, 0.0, w, h};

  double f_x_0 = x_0*x_0/2.0/s/s + n*x_0 + chi*exp(-2.0*x_0)/2.0;
  
  const int n_limit = N_INTEG;
  gsl_integration_workspace
    *wk = gsl_integration_workspace_alloc (n_limit);

  /* The function to integrate: */
  gsl_function F = {&L_integrand, &params};   

  int status;

  /* If by chance chi = 0, the integration will fail.

     However, the result of the integral is analytic and one
     can simply return back the value:
   */
  if (chi == 0.0)
    return 0.5 * n * n * s * s;

  /* Now we integrate:
   */
  status = gsl_integration_qagi(&F, ACCURACY, ACCURACY,
				n_limit, wk, &L_val, &L_err);
  
  gsl_integration_workspace_free(wk);

  /* Finally, we shift the log of the integral to take into account
     the change of variables and the like.

     Note: if one only worries about log-bayes for two different models,
     there is no issue in ignoring any contribution to log_val
     that is indenpendent of chi or n.
   */
  log_val = log(L_val) - f_x_0 + log(h);
  
  return log_val;
}

/* From the previous integral, it is now trivial to reconstruct
   the log-likelihoods of the three criteria in Lucas' preprint:
 */
double
L_integration_A (double chi, double c_2, double c_3, int n)
{
  double log_val_N = L_integration (chi + c_2 + c_3, 3*n);
  double log_val_D = L_integration (c_2 + c_3, 2*n);

  return (log_val_N - log_val_D);
}

double
L_integration_B (double chi, double c_3, int n)
{
  double log_val_N = L_integration (chi + c_3, 2*n);
  double log_val_D = L_integration (c_3, n);

  return (log_val_N - log_val_D);
}

double
L_integration_C (double chi, int n)
{
  double log_val = L_integration (chi, n);

  return log_val;
}
