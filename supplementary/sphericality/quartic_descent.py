"""Exact quartic arithmetic for the rank-four sphericality proof.

The input consists solely of the necessary inequalities proved in the
manuscript. No fusion-ring census or list of number fields is imported.
For P = X^4-A X^3+B X^2-C X+H we use:

* 5 <= A <= 13 and the elementary-symmetric mean bounds on B,C,H;
* H is a square and H|A^4, H^2|B^4, H^3|C^4 (the d-number test);
* P is irreducible with four positive roots, including one below 1;
* the cubic resolvent has an integer root (necessary for an abelian
  quartic field). We deliberately retain any nonabelian fields that
  pass this weaker test, since over-enumeration is harmless;
* m_0=m_1=1, 2 <= m_2 < A and m_2^2 <= m_3 < A*m_2;
* r=Res(P,W) is a positive square, n=disc(P)/r is integral,
  and H divides n, where W is given in the manuscript. The square
  condition is the index identity r=[T:Z[alpha]]^2;
* q=W/P' is positive at all embeddings and has its minimum at the
  least root of P. Since alpha is positive and minimal there, the
  corresponding condition on p=alpha*q is automatic.

Real-root isolation and interval arithmetic use rational numbers only.
Interval filters reject a tuple only when a necessary inequality fails
throughout its certified enclosure. Thus unresolved cases are retained.
For each retained tuple Tr(q^2) is computed exactly in Q[X]/(P).
All must violate the signed Fourier bound Tr(q^2) <= 5/8.

Requires Python 3.10 or later and SymPy. Run this file directly.
"""
from collections import Counter
from fractions import Fraction
from math import isqrt

from sympy import Poly, Symbol, Rational


X = Symbol("x")


def ratio_polynomials():
    for A in range(5, 14):
        for index in range(1, isqrt(A**4//256)+1):
            H = index**2
            if A**4 % H:
                continue
            for B in range(1, 6*A*A//16+1):
                if B**4 % H**2:
                    continue
                for C in range(1, 4*A**3//64+1):
                    if C**4 % H**3:
                        continue
                    # Shifting by one leaves at least one negative real root.
                    if min(A-4, B-3*A+6, C-2*B+3*A-4, H-C+B-A+1) >= 0:
                        continue
                    i = B*B - 3*A*C + 12*H
                    j = 72*B*H + 9*A*B*C - 27*C*C - 27*A*A*H - 2*B**3
                    disc = (4*i**3-j*j)//27
                    if disc <= 0:
                        continue
                    # The abelian quartic Galois group fixes some partition
                    # into two pairs. The corresponding resolvent root is a
                    # positive integer no greater than B.
                    for z in range(1, B+1):
                        if ((z-B)*z+A*C-4*H)*z + 4*B*H-A*A*H-C*C:
                            continue
                        break
                    else:
                        continue
                    P = Poly.from_list([1,-A,B,-C,H], X)
                    if P.is_irreducible and P.count_roots(0,A) == 4:
                        yield A,B,C,H,P


def enclose(polynomial, interval):
    lo, hi = interval
    a = b = Fraction(0)
    for coefficient in polynomial.all_coeffs():
        values = (a*lo,a*hi,b*lo,b*hi)
        a, b = min(values)+int(coefficient), max(values)+int(coefficient)
    return a,b


def compatible_embeddings(P, intervals, W):
    values = []
    for interval in intervals:
        numerator = enclose(W, interval)
        denominator = enclose(P.diff(), interval)
        if denominator[0]*denominator[1] <= 0:
            raise ArithmeticError("refine the derivative enclosure")
        q = [v/w for v in numerator for w in denominator]
        if max(q) <= 0:
            return False
        values.append((min(q),max(q)))
    # The smallest root of P is the distinguished embedding, where q
    # is minimal. Reject only strictly separated rational enclosures.
    return all(values[0][0] <= other[1] for other in values[1:])


def count():
    counts = Counter()
    profiles = []
    for A,B,C,H,P in ratio_polynomials():
        counts["polynomials"] += 1
        discriminant = int(P.discriminant())
        isolating = P.intervals(eps=Rational(1,10**18))
        intervals = [tuple(Fraction(v) for v in r) for r, _ in isolating]
        for m2 in range(2, A):
            for m3 in range(m2*m2, A*m2):
                W = Poly.from_list([1,1-A,B-A+m2,m3-A*m2+B-C], X)
                norm_W = int(P.resultant(W))
                if norm_W <= 0 or discriminant % norm_W:
                    continue
                # disc(P)=disc(T)*[T:Z[alpha]]^2 and disc(T)=N(E).
                # Since N(E)=disc(P)/Res(P,W), the resultant is a square.
                if isqrt(norm_W)**2 != norm_W:
                    continue
                norm_E = discriminant//norm_W
                if norm_E % H:
                    continue
                counts["norm"] += 1
                if not compatible_embeddings(P, intervals, W):
                    continue
                counts["minimum"] += 1
                q = (W * P.diff().invert(P)).rem(P)
                # Newton's identities give Tr(1),...,Tr(alpha^3).
                traces = (4, A, A*A-2*B, A*A*A-3*A*B+3*C)
                q_squared = (q*q).rem(P)
                trace_q_squared = sum(Fraction(q_squared.nth(i))*traces[i]
                                      for i in range(4))
                profiles.append({
                    "A": A, "B": B, "C": C, "H": H,
                    "m2": m2, "m3": m3,
                    "trace_q_squared": str(trace_q_squared),
                })
                if trace_q_squared <= Fraction(5,8):
                    raise ArithmeticError(
                        "Signed-Fourier-compatible quartic profile", profiles[-1])
    expected_counts = {"polynomials": 131, "norm": 433, "minimum": 6}
    if counts != expected_counts:
        raise ArithmeticError("Unexpected enumeration counts", dict(counts))
    minimum = min(Fraction(row["trace_q_squared"]) for row in profiles)
    if minimum != Fraction(69, 109):
        raise ArithmeticError("Unexpected minimum trace of q squared", minimum)
    print("Quartic ratio polynomials:", counts["polynomials"])
    print("Reciprocal norm candidates:", counts["norm"])
    print("Minimum-at-least-root candidates:", counts["minimum"])
    for row in profiles:
        print("  (A,B,C,H;m2,m3) =", tuple(row[k] for k in
              ("A", "B", "C", "H", "m2", "m3")),
              "; Tr(q^2) =", row["trace_q_squared"])
    print("Minimum Tr(q^2):", minimum, ">", Fraction(5, 8))
    print("Every quartic candidate violates the signed Fourier bound.")
    return profiles


if __name__ == "__main__":
    count()
