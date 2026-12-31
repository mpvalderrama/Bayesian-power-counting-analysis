/* Funciones y estructuras de datos necesarios para operar con matrices 2x2

   functions and necessary data structures to make computations 
   with 2x2 matrices.
 */

#include <math.h>

#include "matrix.h"

/* add (A,B) returns A+B
 */
matrix
add (matrix A, matrix B)
{
  A.m11 = A.m11 + B.m11;
  A.m12 = A.m12 + B.m12;
  A.m21 = A.m21 + B.m21;
  A.m22 = A.m22 + B.m22;
  
  return (A);
}

/* sub (A,B) returns A-B
 */
matrix
sub (matrix A, matrix B)
{
  A.m11 = A.m11 - B.m11;
  A.m12 = A.m12 - B.m12;
  A.m21 = A.m21 - B.m21;
  A.m22 = A.m22 - B.m22;
  
  return (A);
}

/* mul (A,B) returns A*B
 */ 
matrix
mul (matrix A, matrix B)
{
  matrix C;

  C.m11 = (A.m11)*(B.m11) + (A.m12)*(B.m21);
  C.m12 = (A.m11)*(B.m12) + (A.m12)*(B.m22);
  C.m21 = (A.m21)*(B.m11) + (A.m22)*(B.m21);
  C.m22 = (A.m21)*(B.m12) + (A.m22)*(B.m22);

  return (C);
}

/* scamul (A,B) returns b*A
 */
matrix
scamul (matrix A, double b)
{
  A.m11 = b*(A.m11);
  A.m12 = b*(A.m12);
  A.m21 = b*(A.m21);
  A.m22 = b*(A.m22);

  return (A);
}

/* det (A) returns the determinant
 */
double
det (matrix A)
{
  return (A.m11*A.m22 - A.m12*A.m21);
}

/* inv (A) returns the inverse of the matrix A
 */
matrix
inv (matrix A)
{
  double tmp;
  double a = det (A);

  tmp = A.m11;
  A.m11 = (A.m22)/a;
  A.m12 = -(A.m12)/a;
  A.m21 = -(A.m21)/a;
  A.m22 = tmp/a;

  return (A);
}

/* eigenvalues (A)
 */
void
eigenvalues (matrix A, double *a1, double *a2)
{
  double tr, d, disc;

  tr = A.m11 + A.m22;
  d = det (A);
  disc = tr*tr - 4.0*d;

  *a1 = 0.5*(tr + sqrt(disc));
  *a2 = 0.5*(tr - sqrt(disc));

  return;
}

/* Change of base.
 */
matrix
basechange (matrix A, matrix U)
{
  matrix B;

  B = mul (U, A);
  B = mul (B, inv (U));

  return B;
}

/* Display Matrix.
 */
void
display_matrix (FILE *file, matrix A, const char *comment)
{
  if (comment != NULL)
    fputs (comment, file);

  fprintf (file, "\t( (%4.8f) , (%4.8f) )\n", A.m11, A.m12);
  fprintf (file, "\t( (%4.8f) , (%4.8f) )\n", A.m21, A.m22);

  return;
}

/* Display Matrix Array.
void
display_matrix_array (FILE *file, matrix *A, int n, const char *comment)
{
  int i;

  if (comment != NULL)
    fputs (comment, file);
  
  for (i=0; i < n; i++)
    {
      display_matrix (file, A[i], NULL);
    }

  return;
}
*/
