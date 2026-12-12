"""Small worked example with four integer affine functions and a rational enclosure."""
from fractions import Fraction
from affine import DEN, enclosure, score

if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    assert 2*5**2>7**2
    rows=[tuple(7*x//DEN for x in h[:3])+(5,) if i<12 else h
          for i,h in enumerate(enclosure(0))]
    functions=[[0,0,4,0],[0,0,-4,0],[-4,-8,0,-1],[-8,4,0,-1]]
    values=score(rows,functions)
    assert values==[Fraction(251,256),Fraction(251,256),Fraction(1741,1792),Fraction(2993,3136)]
    print('PASS. Squared cell diameters:',*[str(v) for v in values])
