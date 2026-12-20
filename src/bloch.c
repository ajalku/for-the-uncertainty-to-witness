#include "bloch.h"
#include <math.h>
#include <stdio.h>

multivector make_zero() {
  multivector r = {0, 0, 0, 0, 0, 0, 0, 0};
  return r;
}

multivector mult(multivector a, multivector b) {
  multivector r = make_zero();

  // Grade-0 (Skalar)
  r.s = a.s * b.s + a.e1 * b.e1 + a.e2 * b.e2 + a.e3 * b.e3 - a.e12 * b.e12 -
        a.e23 * b.e23 - a.e31 * b.e31 - a.e123 * b.e123;

  // Grade-1 (Vektor)
  r.e1 = a.s * b.e1 + a.e1 * b.s - a.e2 * b.e12 + a.e12 * b.e2 + a.e3 * b.e31 -
         a.e31 * b.e3 - a.e23 * b.e123 - a.e123 * b.e23;

  r.e2 = a.s * b.e2 + a.e2 * b.s + a.e1 * b.e12 - a.e12 * b.e1 - a.e3 * b.e23 +
         a.e23 * b.e3 - a.e31 * b.e123 - a.e123 * b.e31;

  r.e3 = a.s * b.e3 + a.e3 * b.s + a.e2 * b.e23 - a.e23 * b.e2 - a.e1 * b.e31 +
         a.e31 * b.e1 - a.e12 * b.e123 - a.e123 * b.e12;

  // Grade-2 (Bivector)
  r.e12 = a.s * b.e12 + a.e12 * b.s + a.e1 * b.e2 - a.e2 * b.e1 -
          a.e23 * b.e31 + a.e31 * b.e23 + a.e3 * b.e123 + a.e123 * b.e3;

  r.e23 = a.s * b.e23 + a.e23 * b.s + a.e2 * b.e3 - a.e3 * b.e2 -
          a.e31 * b.e12 + a.e12 * b.e31 + a.e1 * b.e123 + a.e123 * b.e1;

  r.e31 = a.s * b.e31 + a.e31 * b.s + a.e3 * b.e1 - a.e1 * b.e3 -
          a.e12 * b.e23 + a.e23 * b.e12 + a.e2 * b.e123 + a.e123 * b.e2;

  // Grade-3 (Pseudoscalar)
  r.e123 = a.s * b.e123 + a.e123 * b.s + a.e1 * b.e23 + a.e23 * b.e1 +
           a.e2 * b.e31 + a.e31 * b.e2 + a.e3 * b.e12 + a.e12 * b.e3;

  return r;
}

multivector make_reverse(multivector a) {
  multivector r = a;
  r.e12 *= -1;
  r.e23 *= -1;
  r.e31 *= -1;
  r.e123 *= -1;
  return r;
}

multivector make_rotor(double b12, double b23, double b31, double theta) {
  multivector q = make_zero();
  double half = theta / 2.0;
  q.s = cos(half);
  q.e12 = -b12 * sin(half);
  q.e23 = -b23 * sin(half);
  q.e31 = -b31 * sin(half);
  return q;
}

multivector rotate(multivector q, multivector a) {
  return mult(mult(q, a), make_reverse(q));
}
