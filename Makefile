ODIN ?= odin
SOURCES := $(wildcard src/*.odin src/*/*.odin)

.PHONY: all build run check test test-release examples verify clean help

all: build

build: odin-cas

odin-cas: $(SOURCES) Makefile
	$(ODIN) build src -out:$@ -o:speed -microarch:native -lto:thin

# Pass the whole expression as one argument, including spaces and operators.
run: build
	@./odin-cas $${ARGS:+"$$ARGS"}

check:
	$(ODIN) check src -vet -warnings-as-errors

test:
	$(ODIN) test tests -all-packages

test-release:
	$(ODIN) test tests -all-packages -o:speed -warnings-as-errors -out:tests-release.bin

examples:
	$(ODIN) run examples

verify: build check test test-release examples

clean:
	$(RM) odin-cas tests.bin tests-release.bin examples.bin

help:
	@printf '%s\n' \
		'make              Build the optimized odin-cas executable' \
		'make run          Start the interactive calculator' \
		"make run ARGS='factor(x^4 - 1)'  Evaluate one expression" \
		'make check        Check the source with strict warnings' \
		'make test         Run all tests' \
		'make test-release Run all tests with optimization' \
		'make examples     Run the Odin library demo' \
		'make verify       Build, check, run both test modes and the demo' \
		'make clean        Remove generated executables'
