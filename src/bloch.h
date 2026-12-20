#ifndef BLOCH_H
#define BLOCH_H
#include <complex.h>
#include <math.h>

#define pi 3.1415926535

/* basic geometry algebra routines */

typedef struct {
  double s;
  double e1, e2, e3;
  double e12, e23, e31;
  double e123;
} multivector;

/*
 * make all-zero multivector
 * @return {0, 0, ..., 0}
 */
multivector make_zero();

/*
 * multiply 2 multivector (ab)
 * ab = (a dot b) + (a wedge b)
 * @param a multivector
 * @param b another multivector
 */
multivector mult(multivector a, multivector b);

/*
 * make conjunction
 * @param a multivector
 */
multivector make_reverse(multivector a);

/*
 * make rotor
 * q = cos(theta/2) - I * sin(theta/2)
 */
multivector make_rotor(double b12, double b23, double b31, double theta);

/*
 * rotate the vector
 * @param a the vector you want to rotate
 * @param q your rotor
 */
multivector rotate(multivector q, multivector a);

/* PAULI COMPLEX MATRIX */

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
 * Rz(theta) = cos(t/2)*I - i*sin(t/2)*sigma-z
 * @param theta rotation angle
 */
mat2 rot_z(double theta);

/*
 * simulate the program (basically main program)
 */
void simulate(void);

#endif
