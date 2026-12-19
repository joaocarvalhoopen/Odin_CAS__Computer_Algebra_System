package tests

import "core:mem"
import "core:testing"

Harness :: struct {
	track: mem.Tracking_Allocator,
	arena: mem.Dynamic_Arena,
	seed:  u64,
}

begin :: proc(h: ^Harness) -> mem.Allocator {
	mem.tracking_allocator_init(&h.track, context.allocator)
	h.track.bad_free_callback = mem.tracking_allocator_bad_free_callback_add_to_array
	a := mem.tracking_allocator(&h.track)
	mem.dynamic_arena_init(&h.arena, a, a)
	h.seed = 0x9fe5da84612
	return mem.dynamic_arena_allocator(&h.arena)
}

finish :: proc(t: ^testing.T, h: ^Harness) {
	mem.dynamic_arena_destroy(&h.arena)
	testing.expect_value(t, len(h.track.allocation_map), 0)
	testing.expect_value(t, len(h.track.bad_free_array), 0)
	mem.tracking_allocator_destroy(&h.track)
}

// Reproducible SplitMix64 sequence.
random :: proc(h: ^Harness) -> u64 {
	h.seed += 0x9e3779b97f4a7c15
	z := h.seed
	z = (z ~ (z >> 30)) * 0xbf58476d1ce4e5b9
	z = (z ~ (z >> 27)) * 0x94d049bb133111eb
	return z ~ (z >> 31)
}
mem_reset :: proc(h: ^Harness) {mem.dynamic_arena_reset(&h.arena)}
