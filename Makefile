# NGM re-creation - build the model
CC      ?= cc
CFLAGS  ?= -O3 -march=native -fno-math-errno -std=gnu11
SRC     = src/ngm_core.c src/ngm_rk.c src/ngm_lw.c src/ngm_init.c src/ngm_phys.c src/ngm_moist.c src/ngm_phys86.c \
          src/ngm_rad.c src/ngm_ptype.c src/ngm_diag.c src/ngm_terrain.c

all: ngm

ngm: $(SRC) src/main.c src/ngm.h src/ngm_rows.h
	$(CC) $(CFLAGS) -o $@ $(SRC) src/main.c -lm

# same model using all cores
omp: $(SRC) src/main.c src/ngm.h src/ngm_rows.h
	$(CC) $(CFLAGS) -fopenmp -o ngm $(SRC) src/main.c -lm

# WebAssembly build of the core, for running in a browser.  With SIMD instructions, which browsers have had
# since 2021 (Chrome 91, Firefox 89) or 2023 (Safari 16.4), it runs about twice as fast.
wasm: $(SRC) src/ngm_wasm.c src/ngm.h src/ngm_rows.h
	clang --target=wasm32 -msimd128 -mbulk-memory -O3 -DNGM_WASM -nostdlib -ffreestanding -fno-math-errno \
	  -Wl,--no-entry -Wl,--allow-undefined -Wl,--export-dynamic -Wl,-z,stack-size=1048576 \
	  -o web/ngm.wasm $(SRC) src/ngm_wasm.c

# the original physics against published tables, the modern rain and snow, the precipitation types and the terrain
check: $(SRC) tests/check_physics.c tests/radiation_tables.h src/ngm.h src/ngm_rows.h
	$(CC) $(CFLAGS) -Isrc -o check_physics $(SRC) tests/check_physics.c -lm
	./check_physics

clean:
	rm -f ngm check_physics web/ngm.wasm

.PHONY: all omp wasm check clean
