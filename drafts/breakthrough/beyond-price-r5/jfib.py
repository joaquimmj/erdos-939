from sage.all import QQ, PolynomialRing, EllipticCurve, FractionField
R = PolynomialRing(QQ,'b'); b = R.gen()
E = EllipticCurve(FractionField(R), [1-b, -b, -b, 0, 0]); j = E.j_invariant()
print((j.numerator() + QQ(25)/2*j.denominator()).factor())
from sage.all import EllipticCurve as EC
E0 = EC(j=QQ(-25)/2).minimal_model(); print(E0, E0.conductor(), E0.torsion_order())
for d in [1,-1,5,-5,2,-2,10,-10,-15,3,-3,15]:
    Ed = E0.quadratic_twist(d).minimal_model(); print(d, Ed.cremona_label() if Ed.conductor()<500000 else Ed.conductor(), 'rank', Ed.rank(only_use_mwrank=False), 'tors', Ed.torsion_order(), 'isog5', 5 in Ed.isogeny_class().matrix().list() if Ed.conductor()<500000 else '?')
