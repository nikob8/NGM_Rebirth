# NGM re-creation - build the model
CC      ?= cc
CFLAGS  ?= -O3 -march=native -fno-math-errno -std=gnu11
SRC     = src/ngm_core.c src/ngm_rk.c src/ngm_lw.c src/ngm_init.c src/ngm_phys.c src/ngm_moist.c src/ngm_drag.c src/ngm_ground.c src/ngm_edge.c src/ngm_learn.c src/ngm_learned.c \
          src/ngm_phys86.c src/ngm_rad.c src/ngm_ptype.c src/ngm_diag.c src/ngm_assim.c src/ngm_quiet.c src/ngm_terrain.c

all: ngm

ngm: $(SRC) src/main.c src/ngm.h src/ngm_rows.h
	$(CC) $(CFLAGS) -o $@ $(SRC) src/main.c -lm

# same model using all cores
omp: $(SRC) src/main.c src/ngm.h src/ngm_rows.h
	$(CC) $(CFLAGS) -fopenmp -o ngm $(SRC) src/main.c -lm

# WebAssembly builds of the core, for running in a browser: one for a single processor core and one for several,
# which needs memory that threads can share (web/sw.js).  With SIMD instructions, which browsers have had since
# 2021 (Chrome 91, Firefox 89) or 2023 (Safari 16.4), they run about twice as fast.
WASM    = clang --target=wasm32 -msimd128 -mbulk-memory -O3 -DNGM_WASM -nostdlib -ffreestanding -fno-math-errno \
          -Wl,--no-entry -Wl,--allow-undefined -Wl,--export-dynamic -Wl,-z,stack-size=1048576
THREADS = -matomics -fopenmp -Wl,--shared-memory -Wl,--import-memory -Wl,--initial-memory=33554432 \
          -Wl,--max-memory=1073741824 -Wl,--export=__stack_pointer

wasm: $(SRC) src/ngm_wasm.c src/ngm_threads.c src/ngm.h src/ngm_rows.h
	$(WASM) -o web/ngm.wasm $(SRC) src/ngm_wasm.c
	$(WASM) $(THREADS) -o web/ngm-threads.wasm $(SRC) src/ngm_wasm.c src/ngm_threads.c

# the original physics against published tables, the modern rain and snow, the precipitation types and the terrain
check: $(SRC) tests/check_physics.c tests/radiation_tables.h src/ngm.h src/ngm_rows.h
	$(CC) $(CFLAGS) -Isrc -o check_physics $(SRC) tests/check_physics.c -lm
	./check_physics

clean:
	rm -f ngm check_physics web/ngm.wasm web/ngm-threads.wasm

.PHONY: all omp wasm check clean
