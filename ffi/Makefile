# The C interface of CONTACT-rs as other programs take it: its header and its shared library below
# a prefix.
#
#   make install PREFIX=/where/to [CPU=native]
#   make installcheck PREFIX=/where/to
#
# CPU names a processor as rustc's -C target-cpu does. The library is then built for it and runs
# on no processor that lacks its instructions; `native` is the processor of this machine. Without
# CPU the library runs on every processor of this machine's platform, whatever the environment
# says of compiler flags.
#
# installcheck builds examples/wheel_on_rail.c on the installed header and library alone, and runs
# it.

PREFIX ?= /usr/local
TARGET_DIR ?= $(or $(CARGO_TARGET_DIR),../target)
BUILD_DIR := $(TARGET_DIR)/ffi/$(or $(CPU),default)
# The platform of this machine. Building for it by name fixes where cargo leaves the library.
HOST := $(shell rustc -vV | sed -n 's/^host: //p')

# cargo would take these before the RUSTFLAGS given below.
unexport CARGO_ENCODED_RUSTFLAGS

.PHONY: install installcheck

install:
	RUSTFLAGS="$(if $(CPU),-C target-cpu=$(CPU))" cargo build --release --target "$(HOST)" \
	    --target-dir "$(BUILD_DIR)"
	install -D -m 644 include/contact_rs.h "$(PREFIX)/include/contact_rs.h"
	install -D -m 755 "$(BUILD_DIR)/$(HOST)/release/libcontact_rs_c.so" \
	    "$(PREFIX)/lib/libcontact_rs_c.so"

# The library has no soname, so the program asks for it by the path it was linked with.
installcheck:
	mkdir -p "$(BUILD_DIR)"
	$(CC) -std=c99 -Wall -Wextra -Werror -I"$(PREFIX)/include" examples/wheel_on_rail.c \
	    "$(PREFIX)/lib/libcontact_rs_c.so" -lm -o "$(BUILD_DIR)/wheel_on_rail"
	"$(BUILD_DIR)/wheel_on_rail"
