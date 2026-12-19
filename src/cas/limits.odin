package cas

import "core:fmt"
import "core:strconv"
import "core:strings"

// A zero entry selects the standard value. Limits belong to the session,
// so changing a large computation does not change any other calculator.
Limit :: enum {
	steps,
	degree,
	prime,
	recombine,
	subsets,
	matrix_size,
	variables,
	basis,
	reductions,
	tower,
	field_degree,
	field_steps,
	algebraic_terms,
	gruntz_terms,
	gruntz_depth,
	series,
	root_degree,
	root_digits,
	digits,
	panels,
	quad_digits,
	sieve,
	prime_list,
	factorial,
	finite_terms,
	derivatives,
}
Work_Limits :: [Limit]int
@(private = "file")
limit_defaults := Work_Limits {
	.steps           = 1000000,
	.degree          = 1024,
	.prime           = 65521,
	.recombine       = 100000,
	.subsets         = 20000,
	.matrix_size     = 256,
	.variables       = 16,
	.basis           = 128,
	.reductions      = 200000,
	.tower           = 16,
	.field_degree    = 256,
	.field_steps     = 200000,
	.algebraic_terms = 128,
	.gruntz_terms    = 64,
	.gruntz_depth    = 96,
	.series          = 80,
	.root_degree     = 80,
	.root_digits     = 500,
	.digits          = 1000,
	.panels          = 256,
	.quad_digits     = 60,
	.sieve           = 100000000,
	.prime_list      = 1000000,
	.factorial       = 20000,
	.finite_terms    = 20000,
	.derivatives     = 256,
}
@(private = "file")
limit_maximum := Work_Limits {
	.steps           = 100000000,
	.degree          = 16384,
	.prime           = 2147483647,
	.recombine       = 10000000,
	.subsets         = 1000000,
	.matrix_size     = 1024,
	.variables       = 32,
	.basis           = 2048,
	.reductions      = 10000000,
	.tower           = 32,
	.field_degree    = 4096,
	.field_steps     = 10000000,
	.algebraic_terms = 2048,
	.gruntz_terms    = 1024,
	.gruntz_depth    = 256,
	.series          = 512,
	.root_degree     = 1024,
	.root_digits     = 5000,
	.digits          = 5000,
	.panels          = 65536,
	.quad_digits     = 500,
	.sieve           = 1000000000,
	.prime_list      = 2000000,
	.factorial       = 100000,
	.finite_terms    = 1000000,
	.derivatives     = 4096,
}

// work_limit reads one validated budget from the active request.
//
// Mathematical definition:
//   A zero override selects the project default.
//
// Input parameters:
//   - key: Resource setting.
//
// Output parameters:
//   None.
//
// Return values:
//   The effective budget for the named resource.
work_limit :: proc(key: Limit) -> int {
	v := engine().limits[key]
	if v == 0 { return limit_defaults[key] }
	return v
}

// exceeded records an exhausted resource independently of a mathematical failure.
//
// Mathematical definition:
//   A budget failure takes precedence over a mathematical decision.
//
// Input parameters:
//   - key: Resource setting.
//
// Output parameters:
//   The active engine records the first resource failure.
//
// Return values:
//   None.
exceeded :: proc(key: Limit) {
	s := engine()
	if s.exhausted == "" { s.exhausted = fmt.aprintf("%v limit %d exceeded (see :limits)", key, work_limit(key)) }
}

// valid_limit checks the safe range for the selected algorithm.
//
// Mathematical definition:
//   The proposed value must lie within the supported range for the selected algorithm.
//
// Input parameters:
//   - key: Resource setting.
//   - value: Proposed session budget.
//
// Output parameters:
//   None.
//
// Return values:
//   True if the stated condition holds, false otherwise.
valid_limit :: proc(key: Limit, value: int) -> bool {
	if value < 1 || value > limit_maximum[key] { return false }
	if key == .steps { return value >= 1000 }
	if key == .prime || key == .tower || key == .gruntz_terms { return value >= 2 }
	return true
}

// limits_command lists effective settings or updates one validated session value.
//
// Mathematical definition:
//   A change of work limits leaves mathematical bindings untouched.
//
// Input parameters:
//   - session: Persistent calculator state.
//   - line: One input line.
//
// Output parameters:
//   The selected session budget is updated for valid assignments.
//
// Return values:
//   A response containing the effective settings or a validation error.
limits_command :: proc(session: ^Session, line: string) -> Result {
	args := strings.fields(line)
	if len(args) == 2 && args[1] == "reset" {
		session.limits = {}
		if session.precision > limit_defaults[.digits] { session.precision = 0 }
		return {"limits reset", true}
	}
	if len(args) == 1 {
		b := strings.builder_make()
		fmt.sbprintf(&b, "setting  current  maximum")
		for id in Limit {
			value := session.limits[id]
			if value == 0 { value = limit_defaults[id] }
			fmt.sbprintf(&b, "\n%v  %d  %d", id, value, limit_maximum[id])
		}
		return {strings.to_string(b), true}
	}
	if len(args) == 3 {
		for id in Limit {
			if args[1] != fmt.aprintf("%v", id) { continue }
			v, ok := strconv.parse_int(args[2], 10)
			if !ok || !valid_limit(id, v) { return {"value outside the supported range (see :limits)", false} }
			session.limits[id] = v
			if id == .digits && session.precision > v { session.precision = v }
			return {fmt.aprintf("%v %d", id, v), true}
		}
	}
	return {"expected :limits, :limit name value or :limits reset", false}
}
