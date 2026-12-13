"""Additional scalar checks for (U7), using the multipliers from sharp8.json."""
from fractions import Fraction as R
from pathlib import Path
import json

def verify():
    rec,=json.loads(Path(__file__).with_name('sharp8.json').read_text())
    den=rec['den']
    low=max(x for row in rec['low'] for x in row['massN'])
    k=rec['keys'].index('massN')
    high=[max(a[k] for a in rec['high'][j::5]) for j in range(5)]
    if den!=10**6 or low!=1295132 or high!=[388969,447351,601488,1592441,2795895]:
        raise ValueError('inconsistent multiplier table')
    for j,y in enumerate(high):
        cap=R('2.8')*(1+R(j,2)+R(j*(j-1),12))/4
        if R(y,den)>=cap:
            raise ValueError('coefficient bound')
    H,J=R('.75')**2,R('.35')**2
    P=R('.2625')
    theta=J*(2*H+J)/(H+2*J)
    def deficit(z):
        return P**2+2*P*(z-theta)-theta*z
    if not (J<theta<2*P and deficit(J)<R('.01068') and deficit(R('.09'))<=0):
        raise ValueError('deficit upper bounds')
    if R('.04')-R('2.8')*R('.01068')<=R('.01'):
        raise ValueError('remaining margin')
    print('U7 scalar checks OK')

if __name__=='__main__':
    verify()
