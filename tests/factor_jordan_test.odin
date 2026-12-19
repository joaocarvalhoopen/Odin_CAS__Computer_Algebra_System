package tests

import "../src/cas"
import "core:fmt"
import "core:testing"

@(test)
modular_factorization :: proc(t: ^testing.T) {
	check(
		t,
		{
			{"factor(x^6+3*x^4+2*x^3+2*x^2+3*x+1)", "(x^3 + x + 1) * (x^3 + 2 * x + 1)"},
			{"factor((3x^2+89x+7)*(17x^2+31x+4))", "51 * (x^2 + 31 * x / 17 + 4/17) * (x^2 + 89 * x / 3 + 7/3)"},
			{"factor((2x+300000001)*(3x-8000000001))", "6 * (x - 2666666667) * (x + 300000001/2)"},
			{"factor_mod(x^4-1,x,5)", "(x + 1) * (x + 2) * (x + 3) * (x + 4)"},
			{"factor_mod(x^4-1,x,2)", "(x + 1)^4"},
			{"factor_mod(x^6+x^5+x^4+x^3+x^2+x+1,x,2)", "(x^3 + x + 1) * (x^3 + x^2 + 1)"},
			{"factor_mod(x^6+x^3+1,x,3)", "(x + 2)^6"},
			{"irreducible(x^4+1,x)", "true"},
			{"irreducible(x^6-1,x)", "false"},
			{"factor(x^4-y^4)", "(x + y) * (x - y) * (x^2 + y^2)"},
			{"factor(x^2+2x*y+y^2)", "(x + y)^2"},
			{"factor(x*y+x+y+1)", "(x + 1) * (y + 1)"},
			{"factor(expand((x+y+z)*(x-y+2*z)))", "(x + y + z) * (x - y + 2 * z)"},
			{"factor(x+y+1)", "x + y + 1"},
		},
	)
}

@(test)
hensel_products :: proc(t: ^testing.T) {
	h: Harness
	context.allocator = begin(&h)
	defer finish(t, &h)
	for i in 0 ..< 90 {
		mem_reset(&h)
		// Eisenstein at 2 makes each monic input irreducible. Check both reconstruction and actual splitting.
		a := fmt.aprintf("(x^3+%d*x+%d)", 2 * (random(&h) % 60), 4 * (random(&h) % 40) + 2)
		b := fmt.aprintf("(x^4+%d*x^2+%d)", 2 * (random(&h) % 45), 4 * (random(&h) % 20) + 2)
		product := fmt.aprintf("%s*%s", a, b)
		r := cas.calculate(fmt.aprintf("factor(expand(%s),x)", product))
		expected := cas.calculate(product)
		testing.expectf(t, r.ok && r.text == expected.text, "%s yielded %s", product, r.text)
		verify := cas.calculate(fmt.aprintf("expand((%s)-(%s))", r.text, product))
		testing.expect_value(t, verify.text, "0")
	}
}

@(test)
jordan_invariants :: proc(t: ^testing.T) {
	check(
		t,
		{
			{"jordan([[2,0],[1,2]])", "[[2, 1], [0, 2]]"},
			{"jordan([[a,2],[0,a]])", "[[a, 1], [0, a]]"},
			{"minpoly([[2,1,0],[0,2,0],[0,0,2]],t)", "t^2 - 4 * t + 4"},
			{"minpoly([[0,-1,1,0],[1,0,0,1],[0,0,0,-1],[0,0,1,0]])", "x^4 + 2 * x^2 + 1"},
			{"jordan([[0,-1],[1,0]])", "[[-i, 0], [0, i]]"},
			{"jordan([])", "[]"},
			{"minpoly([])", "1"},
		},
	)
	h: Harness
	context.allocator = begin(&h)
	defer finish(t, &h)
	for a in ([]string{"[[3,2,1],[0,3,7],[0,0,3]]", "[[1,4,0],[0,2,1],[0,0,2]]", "[[0,0,0,0],[1,0,0,0],[0,0,0,0],[0,0,1,0]]", "[[2,1,0,0],[0,2,0,0],[0,0,2,0],[0,0,0,2]]", "[[2,2],[1,3]]", "[[0,1,0,0],[0,0,1,0],[0,0,0,1],[-1,0,-2,0]]"}) {
		mem_reset(&h)
		s: cas.Session
		defer cas.reset(&s)
		for line in ([]string{fmt.aprintf("A:=%s", a), "D:=jordan_decomposition(A)", "P:=get(D,1)", "J:=get(D,2)"}) {
			v := cas.execute(&s, line)
			testing.expectf(t, v.ok, "%s gave %s", line, v.text)
		}
		x := cas.execute(&s, "A*P")
		y := cas.execute(&s, "P*J")
		testing.expectf(t, x.ok && y.ok && x.text == y.text, "A=%s gave %s versus %s", a, x.text, y.text)
		det := cas.execute(&s, "det(P)")
		testing.expect(t, det.ok && det.text != "0")
	}
}

@(test)
symbolic_jordan :: proc(t: ^testing.T) {
	check(
		t,
		{
			{"jordan([[a,1],[0,b]])", "[[a, 0], [0, b]]"},
			{"jordan([[a,b],[0,a]],transform)", "[[[b, 0], [0, 1]], [[a, 1], [0, a]]]"},
			{"jordan([[1,i],[i,-1]])", "[[0, 1], [0, 0]]"},
			{"jordan([[a,1,1],[0,a,2],[0,0,b]])", "[[a, 1, 0], [0, a, 0], [0, 0, b]]"},
			{"rootof([-1,-1,0,0,0,1],1)^5", "rootof([-1, -1, 0, 0, 0, 1], 1) + 1"},
			{"factor(4*x^2+4*x*y+y^2)", "(y + 2 * x)^2"},
		},
	)
	h: Harness
	context.allocator = begin(&h)
	defer finish(t, &h)
	for a in ([]string{"[[1,1],[1,0]]", "[[0,1,0,0,0],[0,0,1,0,0],[0,0,0,1,0],[0,0,0,0,1],[1,1,0,0,0]]"}) {
		mem_reset(&h)
		s: cas.Session
		defer cas.reset(&s)
		for line in ([]string{fmt.aprintf("A:=%s", a), "D:=jordan_decomposition(A)", "P:=get(D,1)", "J:=get(D,2)"}) {
			v := cas.execute(&s, line)
			testing.expect(t, v.ok)
		}
		v := cas.execute(&s, "rank(simplify(A*P-P*J))")
		testing.expect_value(t, v.text, "0")
	}
	for line in ([]string{"jordan([[1,2]])", "diagonalize([[1,1],[0,1]])", "factor_mod(x+1,x,4)", "factor_mod(x/3+1,x,3)"}) {
		r := cas.calculate(line)
		testing.expectf(t, !r.ok, "expected failure for %s", line)
	}
}
