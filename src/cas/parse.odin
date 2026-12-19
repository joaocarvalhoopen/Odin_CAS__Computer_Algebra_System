package cas

import n "../num"
import "core:fmt"
import "core:strings"

Parser :: struct {
	source, token:     string,
	start, pos, depth: int,
}

// syntax reports the offending line with a one-based byte column and caret.
//
// Mathematical definition:
//   The reported line and byte column are one-based.
//
// Input parameters:
//   - p: Current lexer and parser state.
//   - msg: Plain text.
//
// Output parameters:
//   The engine retains the first diagnostic.
//
// Return values:
//   The resulting expression in the active arena.
syntax :: proc(p: ^Parser, msg: string) -> E {
	line, lo, hi := 1, 0, len(p.source)
	for i in 0 ..< p.start {
		if p.source[i] == '\n' {
			line += 1
			lo = i + 1
		}
	}
	for i in p.start ..< hi {
		if p.source[i] == '\n' {
			hi = i
			break
		}
	}
	col := p.start - lo
	return fail(
		fmt.aprintf(
			"line %d, column %d: %s\n%s\n%s^",
			line,
			col + 1,
			msg,
			p.source[lo:hi],
			strings.repeat(" ", col),
		),
	)
}

// digit recognizes a decimal byte.
//
// Mathematical definition:
//   True for ASCII digits 0 through 9.
//
// Input parameters:
//   - c: Input byte.
//
// Output parameters:
//   None.
//
// Return values:
//   True if the stated condition holds, false otherwise.
digit :: proc(c: byte) -> bool { return c >= '0' && c <= '9' }

// letter accepts identifier starts, including UTF-8 bytes.
//
// Mathematical definition:
//   An identifier starts with a letter, underscore or non-ASCII byte.
//
// Input parameters:
//   - c: Input byte.
//
// Output parameters:
//   None.
//
// Return values:
//   True if the stated condition holds, false otherwise.
letter :: proc(c: byte) -> bool {
	return c == '_' || c >= 'a' && c <= 'z' || c >= 'A' && c <= 'Z' || c >= 128}

// advance consumes whitespace and scans one token, leaving operators as plain strings.
//
// Mathematical definition:
//   The next token spans source[start:pos].
//
// Input parameters:
//   - p: Current lexer and parser state.
//
// Output parameters:
//   p advances to the next unconsumed token.
//
// Return values:
//   None.
advance :: proc(p: ^Parser) {
	s := p.source
	for p.pos < len(s) && s[p.pos] <= ' ' { p.pos += 1 }
	p.start = p.pos
	if p.pos == len(s) || s[p.pos] == '#' {
		p.token = ""
		return
	}
	c := s[p.pos]
	p.pos += 1
	if letter(c) {
		for p.pos < len(s) && (letter(s[p.pos]) || digit(s[p.pos])) { p.pos += 1 }
	} else if c == '0' && p.pos < len(s) && (s[p.pos] == 'x' || s[p.pos] == 'X') {
		p.pos += 1
		for p.pos < len(s) &&
		    (digit(s[p.pos]) ||
				    s[p.pos] >= 'a' && s[p.pos] <= 'f' ||
				    s[p.pos] >= 'A' && s[p.pos] <= 'F') { p.pos += 1 }
	} else if digit(c) || c == '.' {
		for p.pos < len(s) && digit(s[p.pos]) { p.pos += 1 }
		if c != '.' && p.pos < len(s) && s[p.pos] == '.' {
			p.pos += 1
			for p.pos < len(s) && digit(s[p.pos]) { p.pos += 1 }
		}
		if p.pos < len(s) && (s[p.pos] == 'e' || s[p.pos] == 'E') {
			i := p.pos + 1
			if i < len(s) && (s[i] == '+' || s[i] == '-') { i += 1 }
			if i < len(s) && digit(s[i]) {
				p.pos = i
				for p.pos < len(s) && digit(s[p.pos]) { p.pos += 1 }
			}
		}
	} else if p.pos < len(s) &&
	   s[p.pos] == '=' &&
	   (c == '!' || c == '<' || c == '>' || c == ':' || c == '=') { p.pos += 1 }
	p.token = s[p.start:p.pos]
}

// precedence assigns binding strengths shared by the parser and renderer.
//
// Mathematical definition:
//   A larger binding power groups before a smaller one.
//
// Input parameters:
//   - op: Plain text.
//
// Output parameters:
//   None.
//
// Return values:
//   The specified integer value.
precedence :: proc(op: string) -> int {
	switch op {
	case ":=":
		return 1
	case "=", "==", "!=", "<", ">", "<=", ">=":
		return 2
	case "+", "-":
		return 3
	case "*", "/", "%":
		return 4
	case "^":
		return 6
	case "!":
		return 7
	}
	return 0
}

// sequence parses function arguments or list elements through the matching closer.
//
// Mathematical definition:
//   A comma-separated argument list terminates at the given closing token.
//
// Input parameters:
//   - p: Current lexer and parser state.
//   - end: Plain text.
//
// Output parameters:
//   p advances to the next unconsumed token.
//
// Return values:
//   Ordered result expressions.
sequence :: proc(p: ^Parser, end: string) -> []E {
	advance(p)
	v: [dynamic]E
	if p.token != end {
		for {
			append(&v, parse_expression(p, 1))
			if engine().err != "" { return nil }
			if p.token != "," { break }
			advance(p)
		}
	}
	if p.token != end {
		syntax(p, strings.concatenate({"expected ", end}))
		return nil
	}
	advance(p)
	return v[:]
}

// parse_expression uses Pratt binding powers. Unary signs bind below exponentiation.
//
// Mathematical definition:
//   Only operators of binding power >= minimum extend the current expression.
//
// Input parameters:
//   - p: Current lexer and parser state.
//   - minimum: Smallest accepted binding power.
//
// Output parameters:
//   p advances to the next unconsumed token.
//
// Return values:
//   The resulting expression in the active arena.
parse_expression :: proc(p: ^Parser, minimum: int) -> E {
	if p.depth >= 180 { return syntax(p, "too many nested expressions") }
	p.depth += 1
	defer p.depth -= 1
	t := p.token
	lhs: E
	if t == "" { return syntax(p, "expected expression") }
	if t == "(" {
		advance(p)
		lhs = parse_expression(p, 1)
		if p.token != ")" { return syntax(p, "expected )") }
		advance(p)
	} else if t == "[" {
		lhs = list(sequence(p, "]"))
	} else if t == "-" || t == "+" {
		advance(p)
		lhs = parse_expression(p, 5)
		if t == "-" { lhs = call("negate", lhs) }
	} else if letter(t[0]) {
		advance(p)
		if p.token == "(" {
			lhs = intern(.Call, t, sequence(p, ")"))
		} else {
			lhs = sym("pi" if t == "π" else t)
		}
	} else if digit(t[0]) || t[0] == '.' {
		if len(t) > 10000 { return syntax(p, "literal too long") }
		q, ok := n.parse(t)
		if !ok { return syntax(p, "invalid number") }
		lhs = number(q)
		advance(p)
	} else { return syntax(p, "expected a number, symbol, list or parenthesis") }
	for engine().err == "" && p.token != "" {
		op := p.token
		implicit := op == "(" || letter(op[0])
		if implicit { op = "*" }
		bp := precedence(op)
		if bp < minimum { break }
		if !implicit { advance(p) }
		if op == "!" {
			lhs = call("factorial", lhs)
			continue
		}
		if op == "==" { op = "=" }
		rhs := parse_expression(p, bp if op == "^" else bp + 1)
		if bp == 2 { lhs = intern(.Relation, op, {lhs, rhs}) } else { lhs = call(op, lhs, rhs) }
	}
	return lhs
}

// parse builds syntax before evaluation so function parameters and assignments stay scoped.
//
// Mathematical definition:
//   A successful parse consumes the entire non-comment input.
//
// Input parameters:
//   - source: Input text.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
parse :: proc(source: string) -> E {
	p := Parser {
		source = source,
	}
	advance(&p)
	a := parse_expression(&p, 1)
	if p.token != "" { return syntax(&p, "unexpected token") }
	return a
}
