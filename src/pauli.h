#ifndef PAULI_H
#define PAULI_H
#include <complex.h>

typedef struct {
  double complex c0;
  double complex c1;
} qubit;

typedef struct {
  double complex m[2][2];
} mat2;

/*
 * multiply 2x2 matrix with qubit vector
 * @param U matrix
 * @param q qubit vector
 */
qubit mat_mul_qubit(mat2 U, qubit q);

/*
 * rotation matrix for y-axis: Ry(theta) = cos(t/2)*I - i*sin(t/2)*sigma-y
 * @param theta rotation angle
 */
mat2 rot_y(double theta);

/*
 * rotation matrix for y-axis
 * Rz(theta) = cos(t/2)*I - I*sin(t/2)*sigma-z
 * @param theta rotation angle
 */
mat2 rot_z(double theta);

/*
 * calculate the bloch coordinate (x, y, z) using qubit complex via pauli
 * expectation value
 * sigma-x = 2 Re(c0 * c1)
 * sigma-y = 2 Im(c0 * c1)
 * sigma-z = |c0|^2 - |c1|^2
 * @param q qubit
 * @param x x-axis component
 * @param y y-axis component
 * @param z z-axis component
 */
void qubit_to_bloch(qubit q, double *x, double *y, double *z);

#endif
