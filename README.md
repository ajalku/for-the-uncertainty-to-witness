# Modeling Qubit Superposition on Bloch Sphere

This project visualize qubit on Bloch sphere for three phase (Superposition, Phase Shift, and Pauli-X)

## How to run
Make sure you have `gcc` installed and several python libraries `pandas`, `numpy`, and `matplotlib`
```
make          # includes all the other commands
make run      # run executable file
make build    # build executable file
make plot     # run python script
make clean    # delete executable file
```


## Repository Structure
```
docs/
  assets/
  docs.tex
src/
  main.c
  bloch.c
  pauli.c
  simulation.c
  bloch.h 
  pauli.h
  simulation.h
  plot_bloch.py
Makefile
```
