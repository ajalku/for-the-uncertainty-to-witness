#include "pauli.h"
#include <math.h>
#include <stdio.h>

qubit mat_mul_qubit(mat2 U, qubit q) {
  qubit res;
  res.c0 = U.m[0][0] * q.c0 + U.m[0][1] * q.c1;
  res.c1 = U.m[1][0] * q.c0 + U.m[1][1] * q.c1;
  return res;
}

mat2 rot_y(double theta) {
  double c = cos(theta / 2);
  double s = sin(theta / 2);
  mat2 U = {{{c, -s}, {s, -c}}};
  return U;
}

mat2 rot_z(double theta) {
  double half = theta / 2;
  mat2 U = {{{cexp(-I * half), 0}, {0, cexp(I * half)}}};
  return U;
}

void qubit_to_bloch(qubit q, double *x, double *y, double *z) {
  double complex prod = conj(q.c0) * q.c1;
  *x = 2 * creal(prod);
  *y = 2 * cimag(prod);
  *z = creal(conj(q.c0) * q.c0 - conj(q.c1) * q.c1);
}
