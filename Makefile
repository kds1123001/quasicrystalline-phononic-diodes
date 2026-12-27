CC = gcc
CFLAGS = -std=c11 -O2 -Wall -Wextra -Iinclude
LDFLAGS = -lm
SRC = src/tiling.c src/dynamics.c src/localizer.c src/main.c
OUT = build/qpd_solver

all: $(OUT)

$(OUT): $(SRC)
	$(CC) $(CFLAGS) $(SRC) -o $(OUT) $(LDFLAGS)

clean:
	del /Q build\*