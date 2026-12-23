# The C interface of CONTACT-rs as other programs take it: its header and its shared library below
# a prefix.
#
#   make install PREFIX=/where/to [CPU=native] [CUDA=1]
#   make installcheck PREFIX=/where/to [CUDA=1]
#
# CPU names a processor as rustc's -C target-cpu does. The library is then built for it and runs
# on no processor that lacks its instructions; `native` is the processor of this machine. Without
# CPU the library runs on every processor of this machine's platform, whatever the environment
# says of compiler flags.
#
# CUDA=1 builds the library with its CUDA device, which takes nvcc and cuFFT. NVCC, CUDAFLAGS and
# CUDA_HOME reach the build as ../cuda/build.rs reads them: CUDAFLAGS="-arch=sm_89 -ccbin g++-11"
# is what one machine asks of nvcc. That library is built apart from the one without CUDA and
# asks for the CUDA libraries where it is loaded.
#
# installcheck builds examples/wheel_on_rail.c on the installed header and library alone, and runs
# it. With CUDA=1 the example solves on the device as well.

PREFIX ?= /usr/local
TARGET_DIR ?= $(or $(CARGO_TARGET_DIR),../target)
WITH_CUDA := $(filter 1,$(CUDA))
BUILD_DIR := $(TARGET_DIR)/ffi/$(or $(CPU),default)$(if $(WITH_CUDA),-cuda)
# The platform of this machine. Building for it by name fixes where cargo leaves the library.
HOST := $(shell rustc -vV | sed -n 's/^host: //p')

# cargo would take these before the RUSTFLAGS given below.
unexport CARGO_ENCODED_RUSTFLAGS

.PHONY: install installcheck

install:
	RUSTFLAGS="$(if $(CPU),-C target-cpu=$(CPU))" cargo build --release \
	    $(if $(WITH_CUDA),--features cuda) --target "$(HOST)" --target-dir "$(BUILD_DIR)"
	install -D -m 644 include/contact_rs.h "$(PREFIX)/include/contact_rs.h"
	install -D -m 755 "$(BUILD_DIR)/$(HOST)/release/libcontact_rs_c.so" \
	    "$(PREFIX)/lib/libcontact_rs_c.so"

# The library has no soname, so the program asks for it by the path it was linked with.
installcheck:
	mkdir -p "$(BUILD_DIR)"
	$(CC) -std=c99 -Wall -Wextra -Werror -I"$(PREFIX)/include" examples/wheel_on_rail.c \
	    "$(PREFIX)/lib/libcontact_rs_c.so" -lm -o "$(BUILD_DIR)/wheel_on_rail"
	"$(BUILD_DIR)/wheel_on_rail" $(if $(WITH_CUDA),device)
