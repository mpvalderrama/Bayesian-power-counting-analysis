/* Declaraciones necesarias para las funciones sobre matrices 2x2.

   Needed declarations for the 2x2-matrices functions. 
 */

#ifndef _MATRIX_H_
#define _MATRIX_H_

#include <stdio.h>

typedef struct
{
  double m11, m12, m21, m22;
} matrix;

/* add (A,B) returns A+B
 */
matrix
add (matrix A, matrix B);

/* sub (A,B) returns A-B
 */
matrix
sub (matrix A, matrix B);

/* mul (A,B) returns A*B
 */ 
matrix
mul (matrix A, matrix B);

/* scamul (A,B) returns b*A
 */
matrix
scamul (matrix A, double b);

/* det (A) returns the determinant
 */
double
det (matrix A);

/* inv (A) returns the inverse of the matrix A
 */
matrix
inv (matrix A);

/* basechange (A, M) computes the matrix M*A*M^(-1)
 */
matrix
basechange (matrix A, matrix M);

/* display_matrix
 */
void
display_matrix (FILE *file, matrix A, const char *comment);

/* display_matrix_array
void
display_matrix_array (FILE *file, matrix *A, int n, const char *comment);
 */
#endif

