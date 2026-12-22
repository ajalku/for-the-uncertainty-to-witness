#include "simulation.h"

void simulate(void) {
  multivector v = make_zero();
  v.e3 = 1; // |0> on north pole

  qubit q = {1 + 0 * I, 0 + 0 * I};

  FILE *fp = fopen("result.csv", "w");
  if (!fp) {
    printf("failed to create result.csv!");
    return;
  }
  fprintf(fp,
          "state,step,x_ga,y_ga,z_ga,x_pauli,y_pauli,z_pauli,error,P0,P1\n");

  int steps = 30;
  int global_step = 0;

  double d_theta1 = (pi / 2) / steps;
  double d_theta2 = pi / steps;
  double d_theta3 = -(pi / 2) / steps;

  multivector dR1 = make_rotor(0, 0, 1, d_theta1);
  multivector dR2 = make_rotor(1, 0, 0, d_theta2);
  multivector dR3 = make_rotor(0, 0, 1, d_theta3);

  mat2 dU1 = rot_y(d_theta1);
  mat2 dU2 = rot_z(d_theta2);
  mat2 dU3 = rot_y(d_theta3);

  double bx, by, bz, err;

  /* state 1: to superposition (90 degree rotation on z-x plane [e31])
     |0> (e3) to |+> (e1) */
  for (int i = 0; i <= steps; i++) {
    qubit_to_bloch(q, &bx, &by, &bz);
    err = sqrt(pow(v.e1 - bx, 2) + pow(v.e2 - by, 2) + pow(v.e3 - bz, 2));
    fprintf(fp,
            "superposition,%d,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%.2e,%.6f,%.6f\n",
            global_step++, v.e1, v.e2, v.e3, bx, by, bz, err, (1 + v.e3) / 2,
            (1 - v.e3) / 2);
    if (i < steps) {
      v = rotate(dR1, v);
      q = mat_mul_qubit(dU1, q);
    }
  }

  // state 2: phase evolution on equator
  for (int i = 1; i <= steps; i++) {
    v = rotate(dR2, v);
    q = mat_mul_qubit(dU2, q);
    qubit_to_bloch(q, &bx, &by, &bz);
    err = sqrt(pow(v.e1 - bx, 2) + pow(v.e2 - by, 2) + pow(v.e3 - bz, 2));
    fprintf(fp, "PhaseShift,%d,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%.2e,%.6f,%.6f\n",
            global_step++, v.e1, v.e2, v.e3, bx, by, bz, err, (1 + v.e3) / 2,
            (1 - v.e3) / 2);
  }

  // state 3: pauli-x gate (90 degree rotation on z-x plane to south pole or
  // |1>)
  for (int i = 1; i <= steps; i++) {
    v = rotate(dR3, v);
    q = mat_mul_qubit(dU3, q);
    qubit_to_bloch(q, &bx, &by, &bz);
    err = sqrt(pow(v.e1 - bx, 2) + pow(v.e2 - by, 2) + pow(v.e3 - bz, 2));
    fprintf(fp, "PauliX,%d,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%.2e,%.6f,%.6f\n",
            global_step++, v.e1, v.e2, v.e3, bx, by, bz, err, (1 + v.e3) / 2,
            (1 - v.e3) / 2);
  }

  fclose(fp);

  printf("\n\nsimulation finished!\n");
  printf("final result:\n");
  printf("rotor          : (%.6f, %.6f, %.6f)\n", v.e1, v.e2, v.e3);
  printf("pauli matrix   : (%.6f, %.6f, %.6f)\n", bx, by, bz);
  printf("error          : %.2e\n\n", err);
  printf("orbit saved in result.csv!\n\n");
}

void benchmark(void) {
  const int N = 1000000;
  double tiny_angle = 0.001;

  // geometry algebra benchmark
  multivector v_bench = make_zero();
  v_bench.e3 = 1;
  multivector R_bench = make_rotor(0, 0, 1, tiny_angle);

  clock_t t1 = clock();
  for (int i = 0; i < N; i++) {
    v_bench = rotate(R_bench, v_bench);
  }

  clock_t t2 = clock();
  double time_ga_ms = ((double)(t2 - t1) / CLOCKS_PER_SEC) * 1000;
  double norm_ga =
      sqrt(pow(v_bench.e1, 2) + pow(v_bench.e2, 2) + pow(v_bench.e3, 2));

  // pauli matrix benchmark
  qubit q_bench = {1.0 + 0.0 * I, 0.0 + 0.0 * I};
  mat2 U_bench = rot_y(tiny_angle);
  double mx, my, mz;

  clock_t t3 = clock();
  for (int i = 0; i < N; i++) {
    q_bench = mat_mul_qubit(U_bench, q_bench);
  }

  qubit_to_bloch(q_bench, &mx, &my, &mz);
  clock_t t4 = clock();
  double time_mat_ms = ((double)(t4 - t3) / CLOCKS_PER_SEC) * 1000;
  double norm_mat = sqrt(mx * mx + my * my + mz * mz);

  printf("benchmark %d rotation\n", N);
  printf("| GA (rotor)   -> time: %.2f ms | final norm: %.12f | drift: %.2e\n",
         time_ga_ms, norm_ga, fabs(1.0 - norm_ga));
  printf("| pauli matrix -> time: %.2f ms | final norm: %.12f | drift: %.2e\n",
         time_mat_ms, norm_mat, fabs(1.0 - norm_mat));
}
