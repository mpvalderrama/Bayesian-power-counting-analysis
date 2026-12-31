/* The OPE potentials in momentum space.
 */

#include <math.h>

#include "matrix.h"

#include <gsl/gsl_sf.h>

/* Number of Gauss points for the angular integration, i.e.,
   for the partial wave projection: 8 is usually more
   than enough.
 */
#define NQUAD 8

extern const double Pi;

static const double epsilon = 1.0e-6;

extern const double hbar_c;
extern const double M;

extern const double MPion;

extern const double FPion;

extern const double g_gt;
extern const double g;

extern double c1;
extern double c3;
extern double c4;

/* The different components of the potential:
 */

double WT_LO (double q);

double WC_NLO_SFR (double q, double Lambda);
double VT_NLO_SFR (double q, double Lambda);
double VS_NLO_SFR (double q, double Lambda);

double VC_N2LO_SFR (double q, double Lambda);
double WT_N2LO_SFR (double q, double Lambda);
double WS_N2LO_SFR (double q, double Lambda);

double VC_N2LO_M_SFR (double q, double Lambda);
double WC_N2LO_M_SFR (double q, double Lambda);
double VT_N2LO_M_SFR (double q, double Lambda);
double WT_N2LO_M_SFR (double q, double Lambda);
double VS_N2LO_M_SFR (double q, double Lambda);
double WS_N2LO_M_SFR (double q, double Lambda);
double VLS_N2LO_M_SFR (double q, double Lambda);
double WLS_N2LO_M_SFR (double q, double Lambda);


double WT_LO_c (double q);

double WC_NLO_SFR_c (double q, double Lambda);
double VT_NLO_SFR_c (double q, double Lambda);
double VS_NLO_SFR_c (double q, double Lambda);

double VC_N2LO_SFR_c (double q, double Lambda);
double WT_N2LO_SFR_c (double q, double Lambda);
double WS_N2LO_SFR_c (double q, double Lambda);

double WT_LO_n (double q);

double WC_NLO_SFR_n (double q, double Lambda);
double VT_NLO_SFR_n (double q, double Lambda);
double VS_NLO_SFR_n (double q, double Lambda);

double VC_N2LO_SFR_n (double q, double Lambda);
double WT_N2LO_SFR_n (double q, double Lambda);
double WS_N2LO_SFR_n (double q, double Lambda);


/* The program which compute the gauss points, needed for a better
   angular projection of the potentials
 */
void gauss(int npts, int job, double a, double b,
	   double x[], double w[]);

double
V_3P0_LO (double p1, double p2)
{
  double V_val;

  double m = MPion;
  double f = FPion;

  double I_P = 0.0;

  double pl_P;
  
  double V_sq;

  double z;
  double q;
  double w;

  int j = 1;

  double tau = 1.0;
  double s = 1.0;

  /* Gauss-Legendre points and weights: 
   */
  int nquad = NQUAD;
  
  double t_L[NQUAD]; 
  double w_L[NQUAD];

  int i;
  
  gauss (nquad, 0, -1.0, 1.0, t_L, w_L);

  for (i = 0; i < nquad; i++)
    {
      z = t_L[i];
      w = w_L[i];

      q = sqrt (p1*p1 + p2*p2 - 2*p1*p2*z) + epsilon;

      V_sq = tau * WT_LO (q);

      I_P += 0.5 * w * (- ((p1*p1 + p2*p2)*z - 2.0 *p1*p2) * V_sq);
    }

  V_val = I_P;

  return V_val;
}

double
V_3P0_NLO_SFR (double p1, double p2, double Lambda)
{
  double V_val;

  double m = MPion;
  double f = FPion;

  double I_P = 0.0;
  
  double V_sq, V_c, V_s;

  double z;
  double q;
  double w;

  int j = 1;

  double tau = 1.0;
  double s = 1.0;

  /* Gauss-Legendre points and weights: 
   */
  int nquad = NQUAD;
  
  double t_L[NQUAD]; 
  double w_L[NQUAD];

  int i;
  
  gauss (nquad, 0, -1.0, 1.0, t_L, w_L);

  for (i = 0; i < nquad; i++)
    {
      z = t_L[i];
      w = w_L[i];
      
      q = sqrt (p1*p1 + p2*p2 - 2*p1*p2*z);

      V_sq = VT_NLO_SFR (q, Lambda);
      V_c = tau * WC_NLO_SFR (q, Lambda);
      V_s = VS_NLO_SFR (q, Lambda);

      I_P += 0.5 * w * (z * (V_c + V_s) - 
			((p1*p1 + p2*p2)*z - 2.0 *p1*p2) * V_sq);
    }

  V_val = I_P;

  return V_val;
}

double
V_3P0_N2LO_SFR (double p1, double p2, double Lambda)
{
  double V_val;

  double m = MPion;
  double f = FPion;

  double I_P = 0.0;
  
  double V_sq, V_c, V_s;

  double z;
  double q;
  double w;

  int j = 1;

  double tau = 1.0;
  double s = 1.0;

  /* Gauss-Legendre points and weights: 
   */
  int nquad = NQUAD;
  
  double t_L[NQUAD]; 
  double w_L[NQUAD];

  int i;
  
  gauss (nquad, 0, -1.0, 1.0, t_L, w_L);

  for (i = 0; i < nquad; i++)
    {
      z = t_L[i];
      w = w_L[i];

      q = sqrt (p1*p1 + p2*p2 - 2*p1*p2*z);

      V_sq = tau * WT_N2LO_SFR (q, Lambda);
      V_c = VC_N2LO_SFR (q, Lambda);
      V_s = tau * WS_N2LO_SFR (q, Lambda);

      I_P += 0.5 * w * (z * (V_c + V_s) - 
			((p1*p1 + p2*p2)*z - 2.0 *p1*p2) * V_sq);
    }

  V_val = I_P;

  return V_val;
}


double
V_3P0_LO_CD (double p1, double p2)
{
  double V_val;

  double m = MPion;
  double f = FPion;

  double I_P = 0.0;

  double pl_P;
  
  double V_sq;

  double z;
  double q;
  double w;

  int j = 1;

  double tau = 1.0;
  double s = 1.0;

  /* Gauss-Legendre points and weights: 
   */
  int nquad = NQUAD;
  
  double t_L[NQUAD]; 
  double w_L[NQUAD];

  int i;
  
  gauss (nquad, 0, -1.0, 1.0, t_L, w_L);

  for (i = 0; i < nquad; i++)
    {
      z = t_L[i];
      w = w_L[i];

      q = sqrt (p1*p1 + p2*p2 - 2*p1*p2*z) + epsilon;

      V_sq = tau * (- WT_LO_n (q) + 2.0 * WT_LO_c (q));

      I_P += 0.5 * w * (- ((p1*p1 + p2*p2)*z - 2.0 *p1*p2) * V_sq);
    }

  V_val = I_P;

  return V_val;
}

double
V_3P0_NLO_SFR_CD (double p1, double p2, double Lambda)
{
  double V_val;

  double m = MPion;
  double f = FPion;

  double I_P = 0.0;
  
  double V_sq, V_c, V_s;

  double z;
  double q;
  double w;

  int j = 1;

  double tau = 1.0;
  double s = 1.0;

  /* Gauss-Legendre points and weights: 
   */
  int nquad = NQUAD;
  
  double t_L[NQUAD]; 
  double w_L[NQUAD];

  int i;
  
  gauss (nquad, 0, -1.0, 1.0, t_L, w_L);

  for (i = 0; i < nquad; i++)
    {
      z = t_L[i];
      w = w_L[i];

      q = sqrt (p1*p1 + p2*p2 - 2*p1*p2*z);

      V_sq = VT_NLO_SFR_n (q, Lambda);
      V_c = tau * (- WC_NLO_SFR_n (q, Lambda) + 2.0 * WC_NLO_SFR_c (q,Lambda));
      V_s = VS_NLO_SFR_n (q, Lambda);

      I_P += 0.5 * w * (z * (V_c + V_s) - 
			((p1*p1 + p2*p2)*z - 2.0 *p1*p2) * V_sq);
    }

  V_val = I_P;

  return V_val;
}

double
V_3P0_N2LO_SFR_CD (double p1, double p2, double Lambda)
{
  double V_val;

  double m = MPion;
  double f = FPion;

  double I_P = 0.0;
  
  double V_sq, V_c, V_s;

  double z;
  double q;
  double w;

  int j = 1;

  double tau = 1.0;
  double s = 1.0;

  /* Gauss-Legendre points and weights: 
   */
  int nquad = NQUAD;
  
  double t_L[NQUAD]; 
  double w_L[NQUAD];

  int i;
  
  gauss (nquad, 0, -1.0, 1.0, t_L, w_L);

  for (i = 0; i < nquad; i++)
    {
      z = t_L[i];
      w = w_L[i];

      q = sqrt (p1*p1 + p2*p2 - 2*p1*p2*z);

      V_sq = tau * (-WT_N2LO_SFR_n (q, Lambda) + 2.0*WT_N2LO_SFR_c(q,Lambda));
      V_c = VC_N2LO_SFR_n (q, Lambda);
      V_s = tau * (-WS_N2LO_SFR_n (q, Lambda) + 2.0*WS_N2LO_SFR_c (q, Lambda));

      I_P += 0.5 * w * (z * (V_c + V_s) - 
			((p1*p1 + p2*p2)*z - 2.0 *p1*p2) * V_sq);
    }

  V_val = I_P;

  return V_val;
}
