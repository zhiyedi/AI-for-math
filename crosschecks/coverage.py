"""Exhaustion of the order cells allowed by the stated necessary conditions.
This tests the implication from the outer proposition to coverage only.
It does not prove the necessary conditions in that proposition.
"""
from itertools import combinations_with_replacement
from fractions import Fraction
if not __debug__:
    raise SystemExit("Run without -O.")
boxes=[(50,85,50,70,0,40),(50,85,50,70,40,70),(70,90,70,80,0,55),
       (55,85,35,50,0,25),(55,85,35,50,25,50),(75,85,20,35,0,35),
       (85,90,20,30,0,30),(85,95,30,45,0,45),(85,95,45,65,0,65),(85,97,65,74,0,74)]
# Units: hundredths. All cut points are included individually.
def allowed(s,t,r):
    if s>=100: return False
    if s<=90:
        if s<=55 or not 20<t<80:return False
        if t<=35 and s<=75:return False
        if t>=70 and not 20<r<55:return False
    if s>=90:
        if not 30<t<74:return False
        if t<=65 and s>=95:return False
        if t>=65 and s>=97:return False
    return True
cuts=sorted({0,20,30,35,55,65,70,74,75,80,90,95,97,100}.union(*map(set,boxes)))
# Each predicate for one ordered triple depends only on which open
# intervals or endpoints contain the coordinates. For three coordinates
# in a common interval, equality vs strict order cannot alter it.
values=sorted(cuts+[Fraction(a+b,2) for a,b in zip(cuts,cuts[1:])])
tried=kept=0
for r,t,s in combinations_with_replacement(values,3):
    tried+=1
    if allowed(s,t,r):
        kept+=1
        assert any(a<=s<=b and c<=t<=d and e<=r<=f for a,b,c,d,e,f in boxes),(s,t,r)
print(tried,'ordered cells,',kept,'allowed by the proposition, 0 not covered')
