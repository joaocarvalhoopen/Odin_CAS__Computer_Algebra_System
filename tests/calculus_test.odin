package tests

import "../src/cas"
import "core:fmt"
import "core:testing"

@(test)
calculus :: proc(t: ^testing.T) {
	check(
		t,
		{
			{"diff(x^x,x)", "x^x * (ln(x) + 1)"},
			{"diff(sin(x^2),x)", "2 * x * cos(x^2)"},
			{"diff(x^7,x,3)", "210 * x^4"},
			{"implicit_diff(x^2+y^2=1,x,y)", "-x / y"},
			{"grad(x^2*y,[x,y])", "[2 * x * y, x^2]"},
			{"hessian(x^2*y,[x,y])", "[[2 * y, 2 * x], [2 * x, 0]]"},
			{"curl([-y,x,0],[x,y,z])", "[0, 0, 2]"},
			{"laplacian(x^2+y^2,[x,y])", "4"},
			{"series(sin(x),x,0,5)", "x^5 / 120 - x^3 / 6 + x"},
			{"series(1/(1-x),x,0,4)", "x^4 + x^3 + x^2 + x + 1"},
			{"series(exp(x)/x^2,x,0,1)", "x / 6 + 1/2 + 1 / x + 1 / x^2"},
			{"limit(sin(x)/x,x,0)", "1"},
			{"limit((1-cos(x))/x^2,x,0)", "1/2"},
			{"limit((x^2-1)/(x-1),x,1)", "2"},
			{"limit(1/x,x,0)", "undefined"},
			{"limit(1/x,x,0,left)", "-infinity"},
			{"limit(1/x^2,x,0)", "infinity"},
			{"limit((1+1/x)^x,x,infinity)", "e"},
			{"limit(ln(x)/x,x,infinity)", "0"},
			{"sum(k^2,k,1,100)", "338350"},
			{"product(k,k,1,10)", "3628800"},
		},
	)
}

@(test)
integration :: proc(t: ^testing.T) {
	check(
		t,
		{
			{"integrate(1/x,x)", "ln(abs(x))"},
			{"integrate(1/(x^2+1),x)", "atan(x)"},
			{"integrate(2x*exp(x^2),x)", "exp(x^2)"},
			{"integrate(sin(x),x,0,pi)", "2"},
			{"integrate(x^2,x,1,0)", "-1/3"},
			{"integrate(sqrt(x),x,0,4)", "16/3"},
			{"integrate(1/x^2,x,-1,1)", "divergent"},
			{"integrate(1/(x^2-2),x,0,2)", "divergent"},
			{"integrate(1/(x-3),x,1,3)", "divergent"},
			{"integrate(1/(1+x^2),x,-infinity,infinity)", "pi"},
			{"integrate(exp(-x^2),x)", "integrate(exp(-x^2), x)"},
		},
	)
}

@(test)
roundtrip_integrals :: proc(t: ^testing.T) {
	h: Harness
	context.allocator = begin(&h)
	defer finish(t, &h)
	for f in ([]string{"3x^4+1", "cos(2*x)", "sin(3*x)", "x^2*exp(x)", "exp(x)*sin(x)", "exp(2x)*cos(3x)", "1/x", "1/(x^2+1)", "1/(x^2+1)^2", "(2x+3)/(x^2-1)", "x*exp(x^2)", "ln(x)", "x^(-3)"}) {
		mem_reset(&h)
		r := cas.calculate(fmt.aprintf("simplify(diff(integrate(%s,x),x)-(%s))", f, f))
		testing.expectf(t, r.ok && r.text == "0", "round trip %s produced %s", f, r.text)
		for _ in 0 ..< 5 {
			point := random(&h) % 19 + 3
			line := fmt.aprintf("N(subs(diff(integrate(%s,x),x)-(%s),x,%d/2),50)", f, f, point)
			v := cas.calculate(line)
			testing.expectf(
				t,
				v.ok && v.text == "0.00000000000000000000000000000000000000000000000000",
				"%s gave %s",
				line,
				v.text,
			)
		}
	}
}

@(test)
equations :: proc(t: ^testing.T) {
	check(
		t,
		{
			{"solve(x^2-5x+6=0,x)", "[2, 3]"},
			{"solve(x^2+1,x)", "[-i, i]"},
			{"solve(x^2-2,x)", "[-sqrt(2), sqrt(2)]"},
			{"solve(sqrt(x)=-2,x)", "[]"},
			{"solve(exp(x)=3,x)", "[ln(3)]"},
			{"solve(x*exp(x)=5,x)", "[lambert_w(5)]"},
			{"solve(1/x<1,x)", "[open(-infinity, 0), open(1, infinity)]"},
			{"root_count((x-2)^3*(x+1)*(x^2+1),x,-1,2)", "2"},
			{"root_count(x^5-x-1,x,-10,10)", "1"},
			{"isolate(x^3-x,x,4)", "[[-1, -1], [0, 0], [1, 1]]"},
			{"p:=x^5-x-1", "x^5 - x - 1"},
			{"b:=isolate(p,x)", "[[612003/524288, 1224007/1048576]]"},
			{"root_count(p,x,get(b,1,1),get(b,1,2))", "1"},
		},
	)
}

@(test)
solver_substitution :: proc(t: ^testing.T) {
	h: Harness
	context.allocator = begin(&h)
	defer finish(t, &h)
	for i in 0 ..< 300 {
		mem_reset(&h)
		f := fmt.aprintf("x^2 + %d*x + %d", int(random(&h) % 21) - 10, int(random(&h) % 51) - 25)
		for j in 1 ..= 2 {
			line := fmt.aprintf("simplify(subs(%s,x,get(solve(%s,x),%d)))", f, f, j)
			if j == 2 {
				a := cas.calculate(fmt.aprintf("discriminant(%s)", f))
				if a.text == "0" {break}
			}
			r := cas.calculate(line)
			testing.expectf(t, r.ok && r.text == "0", "%s gave %s", line, r.text)
		}
	}
}
