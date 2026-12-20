#ifndef SIMULATION_H
#define SIMULATION_H
#include "bloch.h"
#include "pauli.h"
#include <complex.h>
#include <math.h>
#include <stdio.h>
#include <time.h>

/*
 * simulate the program (basically main program)
 */
void simulate(void);

/*
 * compare two method (pauli and bloch)
 * runtime & norm drift
 */
void benchmark(void);

#endif
