"""Exact quadratic arithmetic in the sphericality proof.

Write E=(a+b*sqrt(c))/2, with c a positive fundamental discriminant.
The manuscript proves E<9. Orthogonality gives c|a; algebraic integrality
and the d-number condition give a=c*b (mod 2) and N(E)|a^2.

For G=(h+j*sqrt(c))/2, only the following conditions are used:
    m=N(G) divides n=N(E), h/m=1-a/n, h^2-4*m=c*j^2, j>0.
The mixed Fourier bound, with D irrational, then forces
    (1/E-1/E')^2+(1/G-1/G')^2 < 4/c.

Finally, for D=(A+B*sqrt(c))/2, use only:
    ell=N(D) divides n, 0<A<ell, c|A, A^2-4*ell=c*B^2, B>0, D>E.
The strict trace bound A<ell follows from Tr(1/D)<1 because two
other positive ordinary formal codegrees remain. No trace-divisibility
conditions for dimension ratios, order-discriminant tests, or separate
ordinary-sector Fourier estimate are needed in this finite calculation.
"""
from fractions import Fraction
from math import isqrt


def positive(a, b, c):
    """Sign of a + b sqrt(c), for positive nonsquare c."""
    if b < 0:
        return a > 0 and a*a > c*b*b
    if b > 0:
        return a >= 0 or a*a < c*b*b
    return a > 0


def norm(c, a, b):
    """Return N(E) if its coordinates meet the initial codegree conditions."""
    if a % c or (a - c*b) % 2 or not positive(a-2, -b, c):
        return 0
    n = (a*a - c*b*b)//4
    return n if a*a % n == 0 else 0


def radical(c, a, n):
    """Recover b>0 from a proposed trace and norm, or return 0."""
    difference = a*a-4*n
    if difference <= 0 or difference % c:
        return 0
    b = isqrt(difference//c)
    return b if difference == c*b*b else 0


def divisors(n):
    return [x for x in range(1, n+1) if n % x == 0]


def search():
    initial, signed, triples = [], [], []
    for c in (5, 8, 12, 13, 17):
        for a in range(c, 18, c):
            for b in range(isqrt(a*a//c)+1):
                n = norm(c,a,b)
                if not n or not positive(18-a,-b,c):
                    continue
                initial.append((c,a,b))
                ve = Fraction(c*b*b,n*n)
                for m in divisors(n):
                    h = (1-Fraction(a,n))*m
                    if h <= 0 or h.denominator != 1:
                        continue
                    h = int(h)
                    j = radical(c,h,m)
                    if not j:
                        continue
                    signed.append((c,(a,b),(h,j)))
                    vg = Fraction(c*j*j,m*m)
                    # D is irrational, so its nontrivial Fourier coefficient
                    # is nonzero. The mixed bound therefore forces ve+vg<4/c.
                    if ve+vg >= Fraction(4,c):
                        continue
                    for l in divisors(n):
                        # The two complementary ordinary rows have positive
                        # reciprocal codegrees, hence Tr(1/D)=A/l<1.
                        for A in range(c, l, c):
                            B = radical(c,A,l)
                            if not B:
                                continue
                            if not positive(A-a,B-b,c):
                                continue
                            triples.append((c,(a,b),(h,j),(A,B)))
    return initial, signed, triples


def main():
    initial, signed, triples = search()
    expected_signed = [
        (5,(10,0),(15,5)), (5,(10,2),(10,2)),
        (8,(16,0),(48,16)), (12,(12,0),(24,6))
    ]
    if len(initial)!=7 or signed!=expected_signed or triples!=[(5,(10,0),(15,5),(15,5))]:
        raise ArithmeticError((initial,signed,triples))
    print("Quadratic descent: seven E, four signed profiles, one dimension tuple.")
    print(triples[0])


if __name__ == "__main__":
    main()
