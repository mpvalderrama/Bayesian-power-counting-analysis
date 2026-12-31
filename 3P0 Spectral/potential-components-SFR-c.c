/* The toy potentials in momentum space
 */

#include <math.h>

extern const double Pi;

static const double epsilon = 1.0e-6;

extern const double hbar_c;
extern const double M;

extern const double MPion_c;

extern const double FPion;

extern const double g_gt;
extern const double g;

extern double c1;
extern double c3;
extern double c4;

/* The tensor component of the leading order potential (in units of MeV^{-4}).
 */
double
WT_LO_c (double q)
{
  double V_val;

  double m = MPion_c;
  double f = FPion;

  V_val = - g_gt*g_gt / 2.0/2.0/f/f / (q*q + m*m);

  return V_val;
}

/* Some auxiliary functions needed for computing the chiral NN potentials:
 */
double
L_SFR_c (double q, double Lambda)
{
  double L_val;

  double m = MPion_c;

  double w, s;

  q = q + epsilon;

  w = sqrt (q*q + 4.0*m*m);
  s = sqrt (Lambda*Lambda - 4.0*m*m);
  
  if (Lambda > 2.0*m)
    {
      L_val = w / 2.0 / q * 
	log ((Lambda*Lambda*w*w + q*q*s*s + 2.0*Lambda*q*w*s) / 
	     (Lambda*Lambda + q*q) / 4.0 / m / m);
    }
  else
    {
      L_val = 0.0;
    }

  return L_val;
}

double
A_SFR_c (double q, double Lambda)
{
  double A_val;

  double m = MPion_c;

  q = q + epsilon;

  if (Lambda > 2.0*m)
    {
      A_val = 1.0 / 2.0 / q * 
	atan (q * (Lambda - 2.0*m) / 
	      (q*q + 2.0*Lambda*m));
    }
  else
    {
      A_val = 0.0;
    }

  return A_val;
}

/* The central component of the next to leading order potential
   (in units of MeV^{-2}).
 */
double
WC_NLO_SFR_c (double q, double Lambda)
{
  double V_val, V_0;

  double m = MPion_c;
  double f = FPion;

  V_0 = 4.0*m*m*(5.0*g*g*g*g - 4.0*g*g - 1)
    + q*q*(23.0*g*g*g*g - 10.0*g*g - 1) + 48.0*g*g*g*g*m*m*m*m/(q*q + 4.0*m*m);

  V_val = - L_SFR_c(q, Lambda) / 384.0 / Pi / Pi / f/f/f/f * V_0;

  return V_val;
}

/* The tensor component of the next to leading order potential
   (in units of MeV^{-4}).
 */
double
VT_NLO_SFR_c (double q, double Lambda)
{
  double V_val;

  double m = MPion_c;
  double f = FPion;

  V_val = - 3.0 *g*g*g*g * L_SFR_c (q, Lambda) / 64.0 / Pi / Pi / f/f/f/f;

  return V_val;
}

/* The spin-spin component of the next to leading order potential
   (in units of MeV^{-2}).
 */
double
VS_NLO_SFR_c (double q, double Lambda)
{
  double V_val;

  double m = MPion_c;
  double f = FPion;

  V_val = q*q * 3.0 *g*g*g*g * L_SFR_c (q, Lambda) / 64.0 / Pi / Pi / f/f/f/f;

  return V_val;
}

/* The central component of the next-to-next to leading order potential
   (in units of MeV^{-2}).
 */
double
VC_N2LO_SFR_c (double q, double Lambda)
{
  double V_val;

  double m = MPion_c;
  double f = FPion;

  double V_0;

  V_0 = (2.0*m*m*(2.0*c1 - c3) - q*q*c3) * (2.0*m*m + q*q) * 
    A_SFR_c(q, Lambda);

  V_val = - 3.0*g*g * V_0 / 16.0 / Pi / f/f/f/f;
  
  return V_val;
}

/* The tensor component of the next-to-next to leading order potential
   (in units of MeV^{-4}).
 */
double
WT_N2LO_SFR_c (double q, double Lambda)
{
  double V_val;

  double m = MPion_c;
  double f = FPion;

  V_val = - g*g * c4 / 32.0 / Pi / f/f/f/f * (4.0*m*m + q*q) * 
    A_SFR_c(q, Lambda);

  return V_val;
}

/* The spin-spin component of the next-to-next to leading order potential
   (in units of MeV^{-2}).
 */
double
WS_N2LO_SFR_c (double q, double Lambda)
{
  double V_val;

  double m = MPion_c;
  double f = FPion;

  V_val = q*q * g*g * c4 / 32.0 / Pi / f/f/f/f * (4.0*m*m + q*q) * 
    A_SFR_c(q, Lambda);

  return V_val;
}

/* The 1/M corrections to the N2LO potential: they can either be included
   in the N2LO potential or in the N3LO potential depending
   on the counting rules.
 */
double
VC_N2LO_M_SFR_c (double q, double Lambda)
{
  double V_val;

  double m = MPion_c;
  double f = FPion;

  double w = sqrt (q*q + 4.0*m*m);

  double V_0;

  V_0 = 2.0*m*m*m*m*m/w/w - 3.0*(4.0*m*m*m*m - q*q*q*q) * A_SFR_c(q, Lambda);

  V_val = 3.0 * g*g*g*g * V_0 / 512.0 / Pi / M / f/f/f/f;

  return V_val;
}

double
WC_N2LO_M_SFR_c (double q, double Lambda)
{
  double V_val;

  double m = MPion_c;
  double f = FPion;

  double w = sqrt (q*q + 4.0*m*m);

  double V_0;

  V_0 = 3.0 * g*g* m*m*m*m*m / w/w - 
    (4.0 * m*m + 2.0 * q*q - g*g * (7.0*m*m + 9.0*q*q/2.0)) * 
    (2.0*m*m + q*q) * A_SFR_c(q, Lambda);

  V_val = g*g * V_0 / 128.0 / Pi / M / f/f/f/f;

  return V_val;
}

double
VT_N2LO_M_SFR_c (double q, double Lambda)
{
  double V_val;

  double m = MPion_c;
  double f = FPion;

  double w = sqrt (q*q + 4.0*m*m);

  double V_0;

  V_0 = (4.0*m*m + 3.0*q*q/2.0) * A_SFR_c(q, Lambda);

  V_val = 9.0 * g*g * V_0 / 512.0 / Pi / M / f/f/f/f;

  return V_val;
}

double
VS_N2LO_M_SFR_c (double q, double Lambda)
{
  double V_val;

  double m = MPion_c;
  double f = FPion;

  double w = sqrt (q*q + 4.0*m*m);

  double V_0;

  V_0 = (4.0*m*m + 3.0*q*q/2.0) * A_SFR_c(q, Lambda);

  V_val = -q*q * 9.0 * g*g * V_0 / 512.0 / Pi / M / f/f/f/f;

  return V_val;
}

double
WT_N2LO_M_SFR_c (double q, double Lambda)
{
  double V_val;

  double m = MPion_c;
  double f = FPion;

  double w = sqrt (q*q + 4.0*m*m);

  double V_0;

  V_0 = (8.0*m*m + 2.0*q*q - g*g*(8.0*m*m + 5.0*q*q/2.0)) * A_SFR_c(q, Lambda);

  V_val = - g*g * V_0 / 256.0 / Pi / M / f/f/f/f;

  return V_val;
}

double
WS_N2LO_M_SFR_c (double q, double Lambda)
{
  double V_val;

  double m = MPion_c;
  double f = FPion;

  double w = sqrt (q*q + 4.0*m*m);

  double V_0;

  V_0 = (8.0*m*m + 2.0*q*q - g*g*(8.0*m*m + 5.0*q*q/2.0)) * A_SFR_c(q, Lambda);

  V_val = q*q * g*g * V_0 / 256.0 / Pi / M / f/f/f/f;

  return V_val;
}

double
VLS_N2LO_M_SFR_c (double q, double Lambda)
{
  double V_val;

  double m = MPion_c;
  double f = FPion;

  double w = sqrt (q*q + 4.0*m*m);

  double V_0;

  V_0 = (2.0*m*m + q*q) * A_SFR_c(q, Lambda);

  V_val = - 3.0 * g*g*g*g * V_0 / 64.0 / Pi / M / f/f/f/f;

  return V_val;
}

double
WLS_N2LO_M_SFR_c (double q, double Lambda)
{
  double V_val;

  double m = MPion_c;
  double f = FPion;

  double w = sqrt (q*q + 4.0*m*m);

  double V_0;

  V_0 = (4.0*m*m + q*q) * A_SFR_c(q, Lambda);

  V_val = -  g*g * (1.0 - g*g) * V_0 / 64.0 / Pi / M / f/f/f/f;

  return V_val;
}
