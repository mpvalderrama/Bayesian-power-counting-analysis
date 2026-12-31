/* Program for analyzing the NLO and N2LO phase shifts by Evgeny
 */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include "lippmann-schwinger.h"

#define CROSS_SECTION 1

#define N_CUTOFF 17
#define N_DATA   4 /* Size of the dataset to be fitted */
#define N_PLOT   9 /* Size of the dataset over which
		      the Bayesian analysis is done */

#define N_NIJM   9

const double Pi = 3.141592653589793;

const double hbar_c = 197.32858;  	/* hbar_c is in MeV*fm */
const double FPion = 92.4;	/* Pion Decay constant */
const double M = 2.0*469.459;	/* Nucleon Mass in MeV */
const double MPion = 138.03;	/* Pion Mass in MeV */

const double MPion_c = 139.570;
const double MPion_n = 134.977;

const double g_ex = 1.29; /* Axial coupling + GT discrepancy. */
const double g_gt = 1.29; /* Axial coupling + GT discrepancy. */
const double g = 1.29; /* Axial coupling. */

const double epsilon = 1.0e-10;

/* The Chiral Couplings:
 */
double c1 = -0.81e-3;
double c3 = -3.40e-3;
double c4 = +3.40e-3;

/* The SFR Cut-off:
 */
double L0_SFR = 600.0;

double V_3P0_LO (double p1, double p2);
double V_3P0_NLO_SFR (double p1, double p2, double Lambda);
double V_3P0_N2LO_SFR (double p1, double p2, double Lambda);

double V_3P0_LO_CD (double p1, double p2);


double V_3P0_LO (double p1, double p2);
double V_3P0_NLO_SFR (double p1, double p2, double Lambda);
double V_3P0_N2LO_SFR (double p1, double p2, double Lambda);

double V_3P0_LO_CD (double p1, double p2);
double V_3P0_NLO_SFR_CD (double p1, double p2, double Lambda);
double V_3P0_N2LO_SFR_CD (double p1, double p2, double Lambda);

double
V_3P0_LO_EM (double p1, double p2)
{
  double V_val;

  V_val = V_3P0_LO_CD (p1, p2);

  return V_val;
}

double
V_3P0_NLO_EM (double p1, double p2)
{
  double V_val;

  V_val = V_3P0_LO_CD (p1, p2) + V_3P0_NLO_SFR (p1, p2, L0_SFR);

  return V_val;
}

double
V_3P0_N2LO_EM (double p1, double p2)
{
  double V_val;

  V_val = V_3P0_LO_CD (p1, p2) + V_3P0_NLO_SFR (p1, p2, L0_SFR)
    + V_3P0_N2LO_SFR (p1, p2, L0_SFR);

  return V_val;
}


double
V_3P0_0 (double p1, double p2)
{
  double V_val = V_3P0_LO_CD (p1, p2);

  return V_val;
}

double
V_3P0_SL (double p1, double p2)
{
  double V_val = 
    V_3P0_NLO_SFR (p1, p2, L0_SFR) +
    V_3P0_N2LO_SFR (p1, p2, L0_SFR);

  return V_val;
}

double
V_3P0_SL_L (double p1, double p2)
{
  double V_val = 
    V_3P0_NLO_SFR (p1, p2, L0_SFR);

  return V_val;
}

int
compute_ps_nijm2_1S0 (double *cotd, double k, double R_min, double R_max);

double
ps_fit_1c (double *C0, double C0_step, 
	   double k_cm_data[],
	   double d_data[], double e_data[],
	   int n_data,
	   double L0, int L, double (*V)(double p1, double p2));

double
ps_fit_2c (double *C0, double *C2, 
	   double C0_step, double C2_step, 
	   double k_cm_data[],
	   double d_data[], double e_data[],
	   int n_data,
	   double L0, int L, double (*V)(double p1, double p2));

double      
fit_ps_pert_counterterms_gc_1s (double *C0_1, 
				double k_data[], double d_data_1S0[], 
				int n_data, double C0_LO, double L0, int L, 
				double (*V0)(double p1, double p2),
				double (*V1)(double p1, double p2));
double      
fit_ps_pert_counterterms_gc_2s (double *C0_1, double *C2_1, 
				double k_data[], double d_data_1S0[], 
				int n_data, double C0_LO, double L0, int L, 
				double (*V0)(double p1, double p2),
				double (*V1)(double p1, double p2));

double      
fit_ps_pert_counterterms_gc_3s (double *C0_1, double *C2_1,
				double *C4_1,
				double k_data[], double d_data_1S0[], 
				int n_data, double C0_LO, double L0, int L, 
				double (*V0)(double p1, double p2),
				double (*V1)(double p1, double p2));

double      
fit_ps_pert_counterterms_gc_4s (double *C0_1, double *C2_1,
				double *C4_1, double *C4p_1,
				double k_data[], double d_data_1S0[], 
				int n_data, double C0_LO, double L0, int L, 
				double (*V0)(double p1, double p2),
				double (*V1)(double p1, double p2));

double      
fit_ps_pert_counterterms_gc_4s_alt (double *C0_1, double *C2_1,
				    double *C4_1, double *C4p_1,
				    double k_data[], double d_data_1S0[], 
				    int n_data, double C0_LO, double C2_LO,
				    double L0, int L, 
				    double (*V0)(double p1, double p2),
				    double (*V1)(double p1, double p2));

double L_integration_A (double chi, double c_2, double c_3, int n);
double L_integration_B (double chi, double c_3, int n);
double L_integration_C (double chi, int n);

int
main (void)
{
  int L;

  double C0 = 0.0, C0_i, C0_f;
  double L0 = 600.0, L0_i, L0_f;

  double C0_NLO, C0_N2LO;
  
  double C2;
  
  double alpha_1, alpha_2, alpha_3;

  double C0_a, C2_a;
  double C0_b, C2_b;

  double R_a, R_b, R_c, R_d;
  double R_LO_a, R_LO_b, R_LO_c, R_LO_d;

  double C4_a, C4_b;
  double C4p_a, C4p_b;
  double C0_step, C2_step, C4_step, C4p_step;
  
  double k, k_max = 400.5, k_step = 20.0;

  double Mbreak;
  
  double R, d, d_pre, cotd;

  /* Non-perturbative R-matrix and phase shifts:
   */
  double R_LO, R_NLO, R_N2LO;
  double d_0, d_1, d_0_pre, d_1_pre;
  double cotd_0, cotd_1;

  double d_2_pre, cotd_2;

  double C0_LO_a, C0_LO_b, C0_LO_c;
  
  double C0_1_a, C0_1_b, C0_1_c;
  double C2_1_a, C2_1_b, C2_1_c;
  
  double C0_1_SL, C0_2_SL;
  double C2_1_SL, C2_2_SL;

  double beta;
  
  double d_0_a, d_0_b, d_1_a, d_1_b, d_p_a, d_p_b;
  double d_2_a, d_2_b, d_p_c;
  
  double R_p_a, R_p_b, R_p_c;
  double R_C0_a, R_C0_b, R_C0_c;
  double R_C2_a, R_C2_b, R_C2_c;
   
  double R_p_3;
  double R_C0_3;
  double R_C2_3;
  
  double d_p_2, d_p_3;
  
  double V_LO, V_NLO;

  double C0_LO, C2_LO;
  double D0_LO, D0_NLO, D2_LO;

  /* Perturbative R-matrix and phase shifts:
   */
  double R_p, d_p, d_p_pre, cotd_p;

  double C0_1, C2_1, C4_1, C4p_1, C6_1, C6p_1, C6pp_1;
  double C0_2, C2_2, C4_2, C4p_2, C6_2, C6p_2, C6pp_2;
  double C0_3, C2_3, C4_3, C4p_3, C6_3, C6p_3, C6pp_3;

  double R_p_err, d_p_err, d_p_res;
  double C0_err, C2_err, C4_err, C4p_err, C6_err, C6p_err, C6pp_err;

  double R_C0, R_C2, R_C4, R_C4p, R_C6, R_C6p, R_C6pp;

  /* Subtraction parameters:
   */
  double k_1, k_2, k_3, k_4;
  double R_1, R_2, R_3;
  double d_2, d_3, d_4;

  double R_LO_1, R_LO_2;
  double R_p_1, R_p_2;
  double R_C0_1, R_C0_2;
  double R_C2_1, R_C2_2;

  FILE *out, *out_extra;

  double chisq, chisq_1, chisq_2;

  double E_lab, mu;
  double E_data[11] = {1.0, 5.0, 10.0, 25.0, 50.0, 100.0, 150.0, 200.0,
		       250.0, 300.0, 350.0};

  double R_min, R_max = 20.0;
  double k_cm, k_cm_min, k_cm_max, k_cm_step;

  double cot2, d2, d2_pre = 0.0;
  double cot1, d1, d1_pre = 0.0;
  double cot0, d0, d0_pre = 0.0;

  int i, j, n_shift, n_total;

  /* Nijmegen PWA for 3P0:
   */
  int n_nijm = N_NIJM;

  static double E_lab_nijm[N_NIJM] =
    {1.0, 5.0, 10.0, 25.0, 50.0, 100.0, 150.0, 200.0, 250.0};
  
  static double k_nijm[N_NIJM];
  
  static double d_nijm_3P0[N_NIJM] =
    {0.18, 1.63, 3.65, 8.13, 10.70, 8.46, 3.69, -1.44, -6.51};

  static double e_nijm_3P0[N_NIJM] =
    {0.05, 0.05, 0.05, 0.05, 0.05, 0.05, 0.05, 0.05, 0.05};

  /* Fit data for the Weinberg and modified Weinberg phase shifts:
   */
  static double E_lab_fit[N_DATA] = {25.0, 50.0, 75.0, 100.0};

  static double k_fit[N_DATA];

  static double d_fit_3P0[N_DATA] = {8.095569, 10.756948, 10.355427, 8.645518};

  /* This is included because the non-perturbative fit requires errors
     for the data: I simply add constant ones. */
  static double e_fit_3P0[N_DATA] = {0.1, 0.1, 0.1, 0.1}; 
							     
  /* Test data for the Bayesian analysis:
   */
  static double E_lab_bayes[N_PLOT] = {5.0, 20.0, 40.0, 70.0, 90.0,
					125.0, 150.0, 175.0, 200.0};

  static double k_bayes[N_PLOT];

  static double d_bayes_3P0[N_PLOT] =
    {1.605878, 6.903512, 10.218212, 10.575779, 9.426608, 6.358926,
     3.824183, 1.200220, -1.432006};
  
  static double sigma_bayes_3P0[N_PLOT];

  double sigma_min = 0.005 / pow(hbar_c,2); /* 0.05 mb in MeV^{-2} */
  double sigma_ref, d_ref;
  static double sigma_ref_3P0[N_PLOT];
      
  /* The cutoffs and the corresponding couplings:
   */ 
  static double L0_val[N_CUTOFF] =
    {400.0, 425.0, 450.0, 475.0,
     500.0, 525.0, 550.0, 575.0,
     600.0, 625.0, 650.0, 675.0,
     700.0, 725.0, 750.0, 775.0, 800.0};

  static double C0_W_NLO_val[N_CUTOFF];
  static double C0_W_N2LO_val[N_CUTOFF];
  
  static double C0_MW_LO_val[N_CUTOFF];
  static double C0_MW_2_val[N_CUTOFF];
  static double C0_MW_3_val[N_CUTOFF];

  static double C2_MW_2_val[N_CUTOFF];
  static double C2_MW_3_val[N_CUTOFF];

  /* The phase shifts:
   */
  static double d_3P0_W_LO[N_CUTOFF][N_PLOT];
  static double d_3P0_W_NLO[N_CUTOFF][N_PLOT];
  static double d_3P0_W_N2LO[N_CUTOFF][N_PLOT];

  static double d_3P0_MW_LO[N_CUTOFF][N_PLOT];
  static double d_3P0_MW_NLO[N_CUTOFF][N_PLOT];
  static double d_3P0_MW_N2LO[N_CUTOFF][N_PLOT];
  
  static double d_3P0_MW_2[N_CUTOFF][N_PLOT];
  static double d_3P0_MW_3[N_CUTOFF][N_PLOT];

  /* The cross sections:
   */
  static double sigma_3P0_W_LO[N_CUTOFF][N_PLOT];
  static double sigma_3P0_W_NLO[N_CUTOFF][N_PLOT];
  static double sigma_3P0_W_N2LO[N_CUTOFF][N_PLOT];

  static double sigma_3P0_MW_LO[N_CUTOFF][N_PLOT];
  static double sigma_3P0_MW_NLO[N_CUTOFF][N_PLOT];
  static double sigma_3P0_MW_N2LO[N_CUTOFF][N_PLOT];
  
  static double sigma_3P0_MW_2[N_CUTOFF][N_PLOT];
  static double sigma_3P0_MW_3[N_CUTOFF][N_PLOT];
  
  /* The chi_3P0 and L_3P0:
   */
  static double chi_3P0_W[N_CUTOFF];
  static double chi_3P0_MW[N_CUTOFF];

  static double c2_3P0_W[N_CUTOFF];
  static double c2_3P0_MW[N_CUTOFF];

  static double c3_3P0_W[N_CUTOFF];
  static double c3_3P0_MW[N_CUTOFF];

  static double LA_3P0_W[N_CUTOFF];
  static double LA_3P0_MW[N_CUTOFF];

  static double LB_3P0_W[N_CUTOFF];
  static double LB_3P0_MW[N_CUTOFF];

  static double LC_3P0_W[N_CUTOFF];
  static double LC_3P0_MW[N_CUTOFF];

  double M0 = 600.0; /* The (assumed) breakdown scale */
  static double Q_3P0[N_PLOT]; /* The expansion parameter */
  
  static double Delta_3P0_LO[N_CUTOFF][N_PLOT];
  static double Delta_3P0_NLO[N_CUTOFF][N_PLOT];
  static double Delta_3P0_N2LO[N_CUTOFF][N_PLOT];
  
  static double Delta_3P0_W_LO[N_CUTOFF][N_PLOT];
  static double Delta_3P0_W_NLO[N_CUTOFF][N_PLOT];
  static double Delta_3P0_W_N2LO[N_CUTOFF][N_PLOT];
  
  static double Delta_3P0_MW_LO[N_CUTOFF][N_PLOT];
  static double Delta_3P0_MW_NLO[N_CUTOFF][N_PLOT];
  static double Delta_3P0_MW_N2LO[N_CUTOFF][N_PLOT];
  
  double LA_3P0_W_max, LA_3P0_MW_max;
  double ZA_3P0_W, ZA_3P0_MW;
  
  double LB_3P0_W_max, LB_3P0_MW_max;
  double ZB_3P0_W, ZB_3P0_MW;
  
  double LC_3P0_W_max, LC_3P0_MW_max;
  double ZC_3P0_W, ZC_3P0_MW;

  double Delta_log_prod_LO, Delta_log_prod_NLO, Delta_log_prod_N2LO;
  double Delta_log_prod_W_LO, Delta_log_prod_W_NLO,
    Delta_log_prod_W_N2LO;
  double Delta_log_prod_MW_LO, Delta_log_prod_MW_NLO,
    Delta_log_prod_MW_N2LO;
  
  /* Here we calculate the momenta of the nijm, fit and bayes data:
   */
  mu = M / 2.0;
  
  for (i = 0; i < n_nijm; i++)
    {
      k_nijm[i] = sqrt (mu * E_lab_nijm[i]);
    }

  for (i = 0; i < N_DATA; i++)
    {
      k_fit[i] = sqrt (mu * E_lab_fit[i]);
    }

  for (i = 0; i < N_PLOT; i++)
    {
      k_bayes[i] = sqrt (mu * E_lab_bayes[i]);
    }

  /* And here the 3P0 partial cross sections for the nijm PWA:
   */
  for (i = 0; i < N_PLOT; i++)
    {
      sigma_bayes_3P0[i] = 4.0*Pi *
	pow (sin(Pi*d_bayes_3P0[i]/180.0) / k_bayes[i],2);

      if (sigma_bayes_3P0[i] < sigma_min)
	{
	  sigma_ref_3P0[i] = sigma_min;
	}
      else
	{
	  sigma_ref_3P0[i] = sigma_bayes_3P0[i];
	}
    }  

  /* We begin by testing the non-perturbative fitting procedure:
   */

  L = 1;

  L0 = 800.0;
  L0_SFR = 600.0;

  C0 = -1.6 / pow(hbar_c, 4);
  C0_step = 5.0 / pow(hbar_c, 4);


  /* First, calculate the Weinberg couplings at NLO and N2LO:
   */
  for (i=0; i < N_CUTOFF; i++)
    {
      L0 = L0_val[i];

      /* NLO:
       */
      C0 = -5.0 / pow(hbar_c, 4);
      C0_step = 10.0 / pow(hbar_c, 4);

      /* We fit to the E_lab = 50 MeV phase shift: 
       */
      n_shift = 1;
      n_total = 1;
      
      chisq =
	ps_fit_1c (&C0, C0_step, 
		   &k_fit[n_shift], &d_fit_3P0[n_shift], &e_fit_3P0[n_shift],
		   n_total, L0, L, 
		   V_3P0_NLO_EM);		   

      C0_W_NLO_val[i] = C0;

      
      /* N2LO:
       */
      C0 = -5.0 / pow(hbar_c, 4);
      C0_step = 10.0 / pow(hbar_c, 4);

      /* We fit to the E_lab = 75 and 100 MeV phase shifts: 
       */
      n_shift = 2;
      n_total = 2;
      
      chisq =
	ps_fit_1c (&C0, C0_step, 
		   &k_fit[n_shift], &d_fit_3P0[n_shift], &e_fit_3P0[n_shift],
		   n_total, L0, L, 
		   V_3P0_N2LO_EM);		   

      C0_W_N2LO_val[i] = C0;
    }

  /* Then, modified Weinberg:
   */
  
  for (i=0; i < N_CUTOFF; i++)
    {
      L0 = L0_val[i];

      C0 = -5.0 / pow(hbar_c, 4);
      C0_step = 10.0 / pow(hbar_c, 4);

      /* LO: we fit to the 25 MeV phase shift
       */
      n_shift = 0;
      n_total = 1;
      
      chisq =
	ps_fit_1c (&C0, C0_step, 
		   &k_fit[n_shift], &d_fit_3P0[n_shift], &e_fit_3P0[n_shift],
		   n_total, L0, L, 
		   V_3P0_LO_EM);		   

      C0_MW_LO_val[i] = C0;

      /* NLO: we fit to the 25 and 50 MeV phase shifts
       */
      n_shift = 0;
      n_total = 2;
      
      chisq = fit_ps_pert_counterterms_gc_2s
	(&C0_2, &C2_2,
	 &k_fit[n_shift], &d_fit_3P0[n_shift],
	 n_total, C0, L0, L,
	 V_3P0_LO_EM, V_3P0_SL_L);

      C0_MW_2_val[i] = C0_2;
      C2_MW_2_val[i] = C2_2;
	    
      /* N2LO: we fit to the 75 and 100 MeV phase shifts
       */
      n_shift = 2;
      n_total = 2;
      
      chisq = fit_ps_pert_counterterms_gc_2s
	(&C0_3, &C2_3,
	 &k_fit[n_shift], &d_fit_3P0[n_shift],
	 n_total, C0, L0, L,
	 V_3P0_LO_EM, V_3P0_SL);
      
      C0_MW_3_val[i] = C0_3;
      C2_MW_3_val[i] = C2_3;
    }

  /* Print the Weinberg couplings:
   */
  for (i=0; i < N_CUTOFF; i++)
    {
      printf ("L0 = %f\t, C0(NLO) = %f (N2LO) = %f\n",
	      L0_val[i],
	      pow(hbar_c, 4) * C0_W_NLO_val[i],
	      pow(hbar_c, 4) * C0_W_N2LO_val[i]);
    }

  /* Print the modified Weinberg couplings:
   */
  for (i=0; i < N_CUTOFF; i++)
    {
      printf ("L0 = %f\t, C0(0) = %f (2) = %f (3) = %f\n \t\t C_2(2) = %f (3) = %f\n",
	      L0_val[i],
	      pow(hbar_c, 4) * C0_MW_LO_val[i],
	      pow(hbar_c, 4) * C0_MW_2_val[i],
	      pow(hbar_c, 4) * C0_MW_3_val[i],
	      pow(hbar_c, 6) * C2_MW_2_val[i],
	      pow(hbar_c, 6) * C2_MW_3_val[i]);
    }

  /* Now we generate the phase shifts at all orders and for all cutoffs:
   */

  /* First, Weinberg (plus the expected uncertainty):
   */  
  for (i = 0; i < N_CUTOFF; i++)
    {
      d0_pre = 0.0;
      d1_pre = 0.0;
      d2_pre = 0.0;

      L = 1;
      L0 = L0_val[i];
      
      C0_LO = 0.0;
      C0_NLO = C0_W_NLO_val[i];
      C0_N2LO = C0_W_N2LO_val[i];
      
      for (j = 0; j < N_PLOT; j++)
	{
	  k_cm = k_bayes[j];

	  ls_gc_uncoupled (&R_LO, k_cm, C0_LO, 
			   L0, L, V_3P0_LO_EM);
	  
	  ls_gc_uncoupled (&R_NLO, k_cm, C0_NLO, 
			   L0, L, V_3P0_NLO_EM);
	  
	  ls_gc_uncoupled (&R_N2LO, k_cm, C0_N2LO, 
			   L0, L, V_3P0_N2LO_EM);
	  
	  cot0 = - 4.0 * Pi / M / k_cm / R_LO;
	  cot1 = - 4.0 * Pi / M / k_cm / R_NLO;
	  cot2 = - 4.0 * Pi / M / k_cm / R_N2LO;

	  d0 = 180.0 * atan (1.0 / cot0) / Pi;
	  d1 = 180.0 * atan (1.0 / cot1) / Pi;
	  d2 = 180.0 * atan (1.0 / cot2) / Pi;

	  if (fabs (d0 - d0_pre) > 90.0)
	    {
	      if ((d0-d0_pre) < 0.0)
		d0 += 180.0;
	      else
		d0 -= 180.0;
	    }

	  d0_pre = d0;

	  if (fabs (d1 - d1_pre) > 90.0)
	    {
	      if ((d1-d1_pre) < 0.0)
		d1 += 180.0;
	      else
		d1 -= 180.0;
	    }

	  d1_pre = d1;

	  if (fabs (d2 - d2_pre) > 90.0)
	    {
	      if ((d2-d2_pre) < 0.0)
		d2 += 180.0;
	      else
		d2 -= 180.0;
	    }

	  d2_pre = d2;
      
	  d_3P0_W_LO[i][j] = d0;
	  d_3P0_W_NLO[i][j] = d1;
	  d_3P0_W_N2LO[i][j] = d2;

	  sigma_3P0_W_LO[i][j] =
	    4.0*Pi * pow (sin(Pi*d0/180.0)/k_cm,2);
	  sigma_3P0_W_NLO[i][j] =
	    4.0*Pi * pow (sin(Pi*d1/180.0)/k_cm,2);
	  sigma_3P0_W_N2LO[i][j] = 
	    4.0*Pi * pow (sin(Pi*d2/180.0)/k_cm,2);
	  
	  /* Now the error part:
	   */
	  if (k_cm < MPion)
	    {
	      Q_3P0[j] = MPion / M0;
	    }
	  else
	    {
	      Q_3P0[j] = k_cm / M0;
	    }

	  if (CROSS_SECTION)
	    {
	      Delta_3P0_LO[i][j] = pow (Q_3P0[j],2) * sigma_ref_3P0[j];
	      Delta_3P0_NLO[i][j] = pow (Q_3P0[j],3) * sigma_ref_3P0[j];
	      Delta_3P0_N2LO[i][j] = pow (Q_3P0[j],4) * sigma_ref_3P0[j];
	    }
	  else
	    {
	      Delta_3P0_LO[i][j] = pow (Q_3P0[j],2) * d_bayes_3P0[j];
	      Delta_3P0_NLO[i][j] = pow (Q_3P0[j],3) * d_bayes_3P0[j];
	      Delta_3P0_N2LO[i][j] = pow (Q_3P0[j],4) * d_bayes_3P0[j];
	    }
	}
    }
  
  /* Then, modified Weinberg:
   */
  for (i = 0; i < N_CUTOFF; i++)
    {
      d0_pre = 0.0;

      L = 1;
      L0 = L0_val[i];
      
      C0_LO = C0_MW_LO_val[i];
      C0_2 = C0_MW_2_val[i];
      C0_3 = C0_MW_3_val[i];

      C2_2 = C2_MW_2_val[i];
      C2_3 = C2_MW_3_val[i];
      
      for (j = 0; j < N_PLOT; j++)
	{
	  k_cm = k_bayes[j];
	  k = k_cm;

	  ls_gc_uncoupled (&R_LO, k_cm, C0_LO, 
			   L0, L, V_3P0_LO_EM);

	  ls_gc_uncoupled_pert_4s (&R_2, &R_p_2, &R_C0_2, &R_C2_2,
				   &R_C4, &R_C4p, 
				   k, C0_LO, L0, L, V_3P0_0, V_3P0_SL_L);

	  ls_gc_uncoupled_pert_4s (&R_3, &R_p_3, &R_C0_3, &R_C2_3,
				   &R_C4, &R_C4p, 
				   k, C0_LO, L0, L, V_3P0_0, V_3P0_SL);
	  
	  cot0 = - 4.0 * Pi / M / k_cm / R_LO;

	  d0 = 180.0 * atan (1.0 / cot0) / Pi;

	  if (fabs (d0 - d0_pre) > 90.0)
	    {
	      if ((d0-d0_pre) < 0.0)
		d0 += 180.0;
	      else
		d0 -= 180.0;
	    }

	  d0_pre = d0;

	  /* Perturbative corrections:
	   */
	  d_p_2 = - 4.0 * Pi / M / k * 
	    (R_p_2 + C0_2 * R_C0_2 + C2_2 * R_C2_2)
	    / R_LO / R_LO / (1 + cot0*cot0);

	  d_p_2  = (180.0 / Pi) * d_p_2 ;

	  d_p_3 = - 4.0 * Pi / M / k * 
	    (R_p_3 + C0_3 * R_C0_3 + C2_3 * R_C2_3)
	    / R_LO / R_LO / (1 + cot0*cot0);

	  d_p_3 = (180.0 / Pi) * d_p_3 ;

	  d_3P0_MW_LO[i][j] = d0;
	  d_3P0_MW_NLO[i][j] = d0 + d_p_2;
	  d_3P0_MW_N2LO[i][j] = d0 + d_p_3;

	  sigma_3P0_MW_LO[i][j] =
	    4.0*Pi * pow (sin(Pi*d0/180.0)/k_cm,2);
	  sigma_3P0_MW_NLO[i][j] =
	    4.0*Pi * pow (sin(Pi*(d0+d_p_2)/180.0)/k_cm,2);
	  sigma_3P0_MW_N2LO[i][j] = 
	    4.0*Pi * pow (sin(Pi*(d0+d_p_3)/180.0)/k_cm,2);
	  
	}
    }
  
  /* Finally, we check that the phase shifts make sense
     (for a given cutoff).
   */

  i = 8; /* This sets the cutoff to 600 MeV (i=8) */

  /* First, we calculate Weinberg:
   */
  out = fopen ("ps-3P0-W.plot", "w");
      
  for (j=0; j < N_PLOT; j++)
    {
      k_cm = k_bayes[j];
      d0 = d_3P0_W_LO[i][j];
      d1 = d_3P0_W_NLO[i][j];
      d2 = d_3P0_W_N2LO[i][j];
      
      fprintf (out, "%f\t%f\t%f\t%f\t%f\n", k_cm, d0, d1, d2, d_bayes_3P0[j]);
    }

  fclose (out);

  /* Then, modified Weinberg:
   */
  out = fopen ("ps-3P0-MW.plot", "w");
      
  for (j=0; j < N_PLOT; j++)
    {
      k_cm = k_bayes[j];
      d0 = d_3P0_MW_LO[i][j];
      d1 = d_3P0_MW_NLO[i][j];
      d2 = d_3P0_MW_N2LO[i][j];
      
      fprintf (out, "%f\t%f\t%f\t%f\t%f\n",
	       k_cm, d0, d1, d2, d_bayes_3P0[j]);
    }

  fclose (out);

  /* After this, the next step is to calculate likelihoods:
   */

  /* First, the model reference values:
   */
  
  for (i=0; i < N_CUTOFF; i++)
    {
      for (j=0; j < N_PLOT; j++)
	{
	  if (CROSS_SECTION)
	    {
	      sigma_ref = sigma_3P0_W_N2LO[i][j];

	      if (sigma_ref < sigma_min)
		sigma_ref = sigma_min;

	      Delta_3P0_W_LO[i][j] = pow (Q_3P0[j],2) *
		fmax(sigma_3P0_W_NLO[i][j], sigma_min);

	      Delta_3P0_W_NLO[i][j] = pow (Q_3P0[j],3) * sigma_ref;
	      Delta_3P0_W_N2LO[i][j] = pow (Q_3P0[j],4) * sigma_ref;

	      sigma_ref = sigma_3P0_MW_N2LO[i][j];	      

	      if (sigma_ref < sigma_min)
		sigma_ref = sigma_min;

	      Delta_3P0_MW_LO[i][j] = pow (Q_3P0[j],2) * 
		fmax(sigma_3P0_W_NLO[i][j], sigma_min);
	      
	      Delta_3P0_MW_NLO[i][j] = pow (Q_3P0[j],3) * sigma_ref;
	      Delta_3P0_MW_N2LO[i][j] = pow (Q_3P0[j],4) * sigma_ref;
	    }
	  else
	    {
	      d_ref = d_3P0_W_N2LO[i][j];
	      
	      Delta_3P0_W_LO[i][j] = pow (Q_3P0[j],2) * d_ref;
	      Delta_3P0_W_NLO[i][j] = pow (Q_3P0[j],3) * d_ref;
	      Delta_3P0_W_N2LO[i][j] = pow (Q_3P0[j],4) * d_ref;

	      d_ref = d_3P0_MW_N2LO[i][j];
	      
	      Delta_3P0_MW_LO[i][j] = pow (Q_3P0[j],2) * d_ref;
	      Delta_3P0_MW_NLO[i][j] = pow (Q_3P0[j],3) * d_ref;
	      Delta_3P0_MW_N2LO[i][j] = pow (Q_3P0[j],4) * d_ref;
	    }	      
	}
    }
  
  for (i=0; i < N_CUTOFF; i++)
    {
      /* Initialization of the chi's (unnecessary, as they were declared
	 as static; but it's a good idea to initialize just in case):
       */
      c2_3P0_W[i] = 0.0;
      c2_3P0_MW[i] = 0.0;

      c3_3P0_W[i] = 0.0;
      c3_3P0_MW[i] = 0.0;
      
      chi_3P0_W[i] = 0.0;
      chi_3P0_MW[i] = 0.0;

      Delta_log_prod_W_N2LO = 0.0;
      Delta_log_prod_MW_N2LO = 0.0;
      
      for (j=0; j < N_PLOT; j++)
	{
	  if (CROSS_SECTION)
	    {
	      c2_3P0_W[i] +=
		pow ( (sigma_3P0_W_NLO[i][j] - sigma_3P0_W_LO[i][j])/
		      Delta_3P0_W_LO[i][j], 2);

	      c2_3P0_MW[i] +=
		pow ( (sigma_3P0_MW_NLO[i][j] - sigma_3P0_MW_LO[i][j])/
		      Delta_3P0_MW_LO[i][j], 2);

	      c3_3P0_W[i] +=
		pow ( (sigma_3P0_W_N2LO[i][j] - sigma_3P0_W_NLO[i][j])/
		      Delta_3P0_W_NLO[i][j], 2);

	      c3_3P0_MW[i] +=
		pow ( (sigma_3P0_MW_N2LO[i][j] - sigma_3P0_MW_NLO[i][j])/
		      Delta_3P0_MW_NLO[i][j], 2);

	      chi_3P0_W[i] +=
		pow ( (sigma_3P0_W_N2LO[i][j] - sigma_bayes_3P0[j])/
		      Delta_3P0_W_N2LO[i][j], 2);

	      chi_3P0_MW[i] +=
		pow ( (sigma_3P0_MW_N2LO[i][j] - sigma_bayes_3P0[j])/
		      Delta_3P0_MW_N2LO[i][j], 2);
	      
	      Delta_log_prod_W_N2LO += log(fabs(Delta_3P0_W_N2LO[i][j]));
	      Delta_log_prod_MW_N2LO += log(fabs(Delta_3P0_MW_N2LO[i][j]));
	    }
	  else
	    {
	      c2_3P0_W[i] +=
		pow ( (d_3P0_W_NLO[i][j] - d_3P0_W_LO[i][j])/
		      Delta_3P0_W_LO[i][j], 2);

	      c2_3P0_MW[i] +=
		pow ( (d_3P0_MW_NLO[i][j] - d_3P0_MW_LO[i][j])/
		      Delta_3P0_MW_LO[i][j], 2);

	      c3_3P0_W[i] +=
		pow ( (d_3P0_W_N2LO[i][j] - d_3P0_W_NLO[i][j])/
		      Delta_3P0_W_NLO[i][j], 2);

	      c3_3P0_MW[i] +=
		pow ( (d_3P0_MW_N2LO[i][j] - d_3P0_MW_NLO[i][j])/
		      Delta_3P0_MW_NLO[i][j], 2);

	      chi_3P0_W[i] +=
		pow ( (d_3P0_W_N2LO[i][j] - d_bayes_3P0[j])/
		      Delta_3P0_W_N2LO[i][j], 2);

	      chi_3P0_MW[i] +=
		pow ( (d_3P0_MW_N2LO[i][j] - d_bayes_3P0[j])/
		      Delta_3P0_MW_N2LO[i][j], 2);
	      
	      Delta_log_prod_W_N2LO += log(fabs(Delta_3P0_W_N2LO[i][j]));
	      Delta_log_prod_MW_N2LO += log(fabs(Delta_3P0_MW_N2LO[i][j]));
	    }
	}
      
      LA_3P0_W[i] = L_integration_A
	(chi_3P0_W[i], c2_3P0_W[i], c3_3P0_W[i], N_PLOT)
	- Delta_log_prod_W_N2LO;
      LA_3P0_MW[i] = L_integration_A
	(chi_3P0_MW[i], c2_3P0_MW[i], c3_3P0_MW[i], N_PLOT)
	- Delta_log_prod_MW_N2LO;

      LB_3P0_W[i] = L_integration_B
	(chi_3P0_W[i], c3_3P0_W[i], N_PLOT)
	- Delta_log_prod_W_N2LO;
      LB_3P0_MW[i] = L_integration_B
	(chi_3P0_MW[i], c3_3P0_MW[i], N_PLOT)	
	- Delta_log_prod_MW_N2LO;

      LC_3P0_W[i] = L_integration_C
	(chi_3P0_W[i], N_PLOT)
	- Delta_log_prod_W_N2LO;
      LC_3P0_MW[i] = L_integration_C
	(chi_3P0_MW[i], N_PLOT)
	- Delta_log_prod_MW_N2LO;

      printf ("%d\t%f\t%f\t%f\n", i, LC_3P0_W[i], LC_3P0_MW[i],
	      Delta_log_prod_MW_N2LO);
    }

  /* And now we marginalize over the cutoff:
   */
  ZA_3P0_W = 0.0;
  ZA_3P0_MW = 0.0;

  ZB_3P0_W = 0.0;
  ZB_3P0_MW = 0.0;

  ZC_3P0_W = 0.0;
  ZC_3P0_MW = 0.0;

  out = fopen ("log-MW-over-W.plot", "w");
  
  for (i=0; i < N_CUTOFF; i++)
    {
      ZA_3P0_W += exp(LA_3P0_W[i]);
      ZA_3P0_MW += exp(LA_3P0_MW[i]);

      ZB_3P0_W += exp(LB_3P0_W[i]);
      ZB_3P0_MW += exp(LB_3P0_MW[i]);

      ZC_3P0_W += exp(LC_3P0_W[i]);
      ZC_3P0_MW += exp(LC_3P0_MW[i]);

      printf ("%f\t%f\t%f\t%f\n", L0_val[i],
	      log(ZA_3P0_MW/ZA_3P0_W),
	      log(ZB_3P0_MW/ZB_3P0_W),
	      log(ZC_3P0_MW/ZC_3P0_W));

      fprintf (out, "%f\t%f\t%f\t%f\n", L0_val[i],
	      log(ZA_3P0_MW/ZA_3P0_W),
	      log(ZB_3P0_MW/ZB_3P0_W),
	      log(ZC_3P0_MW/ZC_3P0_W));
    }

  fclose (out);
  
  return 0;
}
