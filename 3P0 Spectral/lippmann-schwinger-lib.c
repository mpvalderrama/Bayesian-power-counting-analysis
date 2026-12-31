/* Program for calculating gauss points and weights, either for
   the integration of the Lippmann-Schwinger equation or
   the partial wave projection of the p-space potentials.

   The interface is identical to the one from a gauss.c file written
   by the Oregon State University Nuclear Theory Group (Guangliang
   He & Rubin H. Landau), with copyright from RH Landau.

   The license is unknown. Thus, I rewrote it using
   the gsl library to prevent any type of issue.
 */

#include <math.h>
#include <gsl/gsl_integration.h>

/* The program returns the gauss points and their weights
   in the x[] and w[] arrays, with npts the number of
   gauss points.

   job specifies the type of gauss points:

   job = 0 works for the (a,b) finite interval
       = 1 works for the (0,b) finite interval, with half the points
           inside (0, ab/(a+b))
       = 2 works for the (a,infinity) interval, with half the points
           inside (a, b+2a)
 */
void
gauss(int npts, int job, double a, double b, double x[], double w[])
{
  int i; /* loop variable */

  /* Here we originally generate gauss-legendre points and
     weigths in the (0,1) interval, and then make
     a suitable transformation into the desired
     type of interval (indicated by job).
   */
  
  double u, v, r; /* For the change of variables. */
  double jacobian;
  
  /* And then we generate the points and weights
     for the (0,1) interval:
   */
  gsl_integration_fixed_workspace *rule =
    gsl_integration_fixed_alloc(gsl_integration_fixed_legendre,
				    npts, 0.0, 1.0, 0.0, 0.0);

  const double *nodes =
    gsl_integration_fixed_nodes(rule);

  const double *weights =
    gsl_integration_fixed_weights(rule);

  /* Depending on the job, we transform them accordingly:
   */
  for (i = 0; i < npts; i++)
    {
      u = nodes[i];
      v = 1.0 - u;

      /* First, the points and the jacobian:
       */
      if (job == 0)
	{
	  x[i] = a + (b-a)*u;
	  jacobian = b-a;
	}
      else if (job == 1)
	{
	  r = b / (b*v + a*u);

	  x[i] = a*u*r;
	  jacobian = a*r*r;
	}
      else
	{
	  x[i] = a + (a+b)*u/v;
	  jacobian = (a+b)/(v*v);
	}

      /* Then we weights:
       */
      w[i] = weights[i] * jacobian;
    }

  gsl_integration_fixed_free(rule);
 
  return;
}
