"""Scalar estimates for the stability extension, all rational."""
from fractions import Fraction as Q
if not __debug__: raise RuntimeError("Enable assertions")
L=Q(132269528,10**9)
e=Q(1,5000)
loss=Q(5,10**9)
cut=Q(13226940,10**8)
# Pair separation and determinant signs before averaging.
assert (L-loss)/2>4*e
assert L-loss-6*e-3*e**2>0
delta=loss+3*e**2
assert L-delta>cut
assert delta==Q(125,10**9)
# Normalization and sharpness.
r=Q(1,2048)
assert Q(1,400)-4*r>Q(1,2000)
assert 8*r+4*r*r<Q(13,100)
c=Q(201,10**6)
assert c<r and delta/(Q(1,400)-4*c)<Q(74,10**6)
assert delta/L<Q(1,10**6)
# Last gauge rotation.
u=Q(201,10**6)
assert e/(1-u)<u and 1-u**2>Q(9999,10000)**2
assert 2*u*u/(1+Q(9999,10000))<Q(202,10**6)**2
assert e+Q(1+74+202,10**6)<r
print("OK: epsilon=1/5000, doubled-area deficit <= 5e-9, final distance < 1/2048")

