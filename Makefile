# NGM re-creation - build the model
CC      ?= cc
CFLAGS  ?= -O3 -march=native -fno-math-errno -std=gnu11
SRC     = src/ngm_core.c src/ngm_lw.c src/ngm_init.c src/ngm_phys.c src/ngm_diag.c

all: ngm

ngm: $(SRC) src/main.c src/ngm.h
	$(CC) $(CFLAGS) -o $@ $(SRC) src/main.c -lm

# same model using all cores
omp: $(SRC) src/main.c src/ngm.h
	$(CC) $(CFLAGS) -fopenmp -o ngm $(SRC) src/main.c -lm

# WebAssembly build of the core, for running in a browser
wasm: $(SRC) src/ngm_wasm.c src/ngm.h
	clang --target=wasm32 -O3 -DNGM_WASM -nostdlib -ffreestanding -fno-math-errno \
	  -Wl,--no-entry -Wl,--allow-undefined -Wl,--export-dynamic -Wl,-z,stack-size=1048576 \
	  -o web/ngm.wasm $(SRC) src/ngm_wasm.c

clean:
	rm -f ngm web/ngm.wasm

.PHONY: all omp wasm clean
