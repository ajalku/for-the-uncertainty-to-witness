CC = gcc
CFLAGS = -O2 -Wall -Isrc
LDFLAGS = -lm

TARGET = bloch_benchmark
SRCS = src/main.c src/bloch.c src/pauli.c src/simulation.c
HEADERS = src/bloch.h src/pauli.h src/simulation.h
CSV = src/result.csv
PY_SCRIPT = plot_bloch.py

.PHONY: all build run plot clean

all: build run plot

build: $(SRCS) $(HEADERS)
	$(CC) $(CFLAGS) $(SRCS) -o $(TARGET) $(LDFLAGS)

run: build
	cd src && ../$(TARGET)

plot:
	python3 src/$(PY_SCRIPT)

clean:
	rm -f $(TARGET) $(CSV)
