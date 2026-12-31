/* Header for the lippmann-schwinger.c routine, which computes the R matrix
   by solving the Lippmann-Schwinger equation.

   In first place, we declare the functions which solve the Lippmann-Schwinger
   equation, for use in other program.

   Later, we declare the routine which computes the gauss points and 
   the routing which performs the matrix inversions.

   We also declare the potentials in different channels.
 */

/* Lippmann-Schwinger codes.
 */

#include "matrix.h"

#define NMAX 86

int
ls_sc_uncoupled (double *R, double k, double C0, double L0, int L,
		 double (*V)(double p1, double p2));

int
ls_gc_uncoupled (double *R, double k, double C0, double L0, int L,
		 double (*V)(double p1, double p2));

int
ls_gc_uncoupled_2s (double *R, double k, double C0, double C2, double L0, int L,
		    double (*V)(double p1, double p2));

int
ls_gc_uncoupled_2c (double *R, double k, double C0, double C2, double L0, int L,
		    double (*V)(double p1, double p2));

int
ls_gc_uncoupled_3c (double *R, double k, double C0, double C2, double C4,
		    double L0, int L, double (*V)(double p1, double p2));

int
ls_gc_uncoupled_4c (double *R, double k, double C0, double C2, double C4,
		    double C4p,
		    double L0, int L, double (*V)(double p1, double p2));

int
ls_sc_uncoupled_pert (double *R0, double *R1, 
		      double k, double C0, double L0, int L,
		      double (*V0)(double p1, double p2),
		      double (*V1)(double p1, double p2));

int
ls_gc_uncoupled_pert (double *R0, double *R1, 
		      double k, double C0, double L0, int L,
		      double (*V0)(double p1, double p2),
		      double (*V1)(double p1, double p2));

int
ls_sc_uncoupled_pert_2s (double *R0,
			 double *R1_V1, double *R1_C0, double *R1_C2, 
			 double k, double C0, double L0, int L,
			 double (*V0)(double p1, double p2),
			 double (*V1)(double p1, double p2));

int
ls_gc_uncoupled_pert_2s (double *R0,
			 double *R1_V1, double *R1_C0, double *R1_C2, 
			 double k, double C0, double L0, int L,
			 double (*V0)(double p1, double p2),
			 double (*V1)(double p1, double p2));

double      
fit_ps_pert_counterterms_gc_2s (double *C0_1, double *C2_1, 
				double k_data[], double d_data_1S0[], 
				int n_data, double C0_LO, double L0, int L, 
				double (*V0)(double p1, double p2),
				double (*V1)(double p1, double p2));

int      
solve_pert_counterterms_gc_2s (double *C0_1, double *C2_1,
			       double k_1, double k_2,
			       double R_NLO_1, double R_NLO_2,
			       double C0_LO, double LO, int L, 
			       double (*V0)(double p1, double p2),
			       double (*V1)(double p1, double p2));

int
ls_sc_uncoupled_pert_4s (double *R0,
			 double *R1_V1, double *R1_C0, double *R1_C2,
			 double *R1_C4, double *R1_C4p,
			 double k, double C0, double L0, int L,
			 double (*V0)(double p1, double p2),
			 double (*V1)(double p1, double p2));

int
ls_gc_uncoupled_pert_4s (double *R0,
			 double *R1_V1, double *R1_C0, double *R1_C2,
			 double *R1_C4, double *R1_C4p,
			 double k, double C0, double L0, int L,
			 double (*V0)(double p1, double p2),
			 double (*V1)(double p1, double p2));

int
ls_gc_uncoupled_pert_4s_alt (double *R0,
			     double *R1_V1, double *R1_C0, double *R1_C2,
			     double *R1_C4, double *R1_C4p,
			     double k, double C0, double C2, double L0, int L,
			     double (*V0)(double p1, double p2),
			     double (*V1)(double p1, double p2));

int
ls_gc_uncoupled_pert_7s (double *R0,
			 double *R1_V1, double *R1_C0, double *R1_C2,
			 double *R1_C4, double *R1_C4p,
			 double *R1_C6, double *R1_C6p, double *R1_C6pp,
			 double k, double C0, double L0, int L,
			 double (*V0)(double p1, double p2),
			 double (*V1)(double p1, double p2));

int      
solve_pert_counterterms_gc_3s (double *C0_1, double *C2_1, double *C4_1,
			       double k_1, double k_2, double k_3,
			       double R_NLO_1, double R_NLO_2, double R_NLO_3,
			       double C0_LO, double L0, int L, 
			       double (*V0)(double p1, double p2),
			       double (*V1)(double p1, double p2));

int      
solve_ps_pert_counterterms_gc_3s (double *C0_1, double *C2_1, double *C4_1,
				  double k_1, double k_2, double k_3,
				  double d_1, double d_2, double d_3,
				  double C0_LO, double L0, int L, 
				  double (*V0)(double p1, double p2),
				  double (*V1)(double p1, double p2));

int
solve_ps_pert_counterterms_gc_3s_p (double *C0_1, double *C2_1, double *C4p_1,
				    double k_1, double k_2, double k_3,
				    double d_1, double d_2, double d_3,
				    double C0_LO, double L0, int L, 
				    double (*V0)(double p1, double p2),
				    double (*V1)(double p1, double p2));

int      
solve_ps_pert_counterterms_gc_4s (double *C0_1, double *C2_1, 
				     double *C4_1, double *C4p_1,
				     double k_1, double k_2, 
				     double k_3, double k_4,
				     double d_1, double d_2, 
				     double d_3, double d_4,
				     double C0_LO, double L0, int L, 
				     double (*V0)(double p1, double p2),
				     double (*V1)(double p1, double p2));

double
C0_eq (double C0_i, double C0_f, double C0, double a0, double Lambda0);

double
C0_scan (double C0_i, double C0_f, double a0, double Lambda0);

double
counterterm_eq (double C0_i, double C0_f, double C0, double L0,
		double d_exp, double k, int L,
		double (*V)(double p, double k));

double
L0_eq (double L0_i, double L0_f, double L0, double d_exp, double k, int L,
       double (*V)(double p, double k));

/* Matrix inversion and gauss points routines.
 */
void 
gauss(int npts, int job, double a, double b, double x[], double w[]);

/* Potentials for each partial wave.
 */
double
V_1S0_LO (double p1, double p2);

double
V_1S0_NLO (double p1, double p2);

double
V_1S0_N2LO (double p1, double p2);

double
V_1S0_N2LO_M (double p1, double p2);

double WT_LO (double q);

double WC_NLO (double q);
double VT_NLO (double q);
double VS_NLO (double q);

double VC_N2LO (double q);
double WT_N2LO (double q);
double WS_N2LO (double q);

int      
solve_pert_counterterms_sc_3s (double *C0_1, double *C2_1, double *C4_1,
			       double k_1, double k_2, double k_3,
			       double R_NLO_1, double R_NLO_2, double R_NLO_3,
			       double C0_LO, double L0, int L, 
			       double (*V0)(double p1, double p2),
			       double (*V1)(double p1, double p2));

int      
solve_ps_pert_counterterms_sc_3s (double *C0_1, double *C2_1, double *C4_1,
				  double k_1, double k_2, double k_3,
				  double d_1, double d_2, double d_3,
				  double C0_LO, double L0, int L, 
				  double (*V0)(double p1, double p2),
				  double (*V1)(double p1, double p2));

int
solve_ps_pert_counterterms_sc_3s_p (double *C0_1, double *C2_1, double *C4p_1,
				    double k_1, double k_2, double k_3,
				    double d_1, double d_2, double d_3,
				    double C0_LO, double L0, int L, 
				    double (*V0)(double p1, double p2),
				    double (*V1)(double p1, double p2));

int      
solve_ps_pert_counterterms_sc_4s (double *C0_1, double *C2_1, 
				     double *C4_1, double *C4p_1,
				     double k_1, double k_2, 
				     double k_3, double k_4,
				     double d_1, double d_2, 
				     double d_3, double d_4,
				     double C0_LO, double L0, int L, 
				     double (*V0)(double p1, double p2),
				     double (*V1)(double p1, double p2));
