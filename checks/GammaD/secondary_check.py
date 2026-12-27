"""Independent numerical audit of the seven displayed rows, not part of the proof.

Direct Decimal evaluations at 50 digits.  No dependency on check_gamma.py.
The proof uses inequalities, not these decimal approximations.
"""
from decimal import Decimal as D, getcontext
from pathlib import Path

getcontext().prec = 50
pi = D('3.1415926535897932384626433832795028841971693993751')
one = D(1)
half = one/2
zero = D(0)


def atan(z):
    # Three positive half-angle steps, then a backwards series.
    for _ in range(3):
        z = z/(one+(one+z*z).sqrt())
    b = zero
    for k in reversed(range(48)):
        b = one/(2*k+1)-z*z*b
    return 8*z*b


def tan(z):
    # Continued fraction z/(1-z^2/(3-z^2/(5-...))).
    b = zero
    for k in reversed(range(36)):
        b = z*z/(2*k+1-b)
    return b/z


def sigmoid(z):
    return one/(one+(-z).exp())


def U(v):
    return D('1.553')+(one+v).ln()


def audit(text):
    intervals = [[D(v.strip()) for v in row.strip('|').split('|')]
                 for row in text.splitlines() if row.startswith('|') and row[1].isdigit()]
    assert len(intervals)==14
    total = zero
    print('For comparison only. Values rounded to 9 decimal places.')
    print('A, Cauchy branch, radial branch, smallest margin in first four checks')
    for A,B,x,r,Y,d,Q,cap in intervals[:7]:
        P = sigmoid(x)
        u = one+1/(A-D('1.5'))
        # arctan((2u+1)/sqrt(3)) - pi/6 = arctan(sqrt(3)*u/(u+2)).
        C = ((1+u+u*u)/(1-u)**2).ln()/2-D(3).sqrt()*atan(D(3).sqrt()*u/(u+2))
        xmargin = A-u*(P*(x+C)+D('.91'))
        b = P*(x*x+9*pi*pi).sqrt()
        rmargin = b-r-U(r)
        l = D('1.5') if A<4 else D(2) if A<6 else D(3)
        theta = atan(pi/(x+1+x.exp()))
        def L(v):
            return l*tan((pi/A+theta)/2)+(v/l).ln()+D('.28')/(l*l)
        ymargin = pi*(3*P-1)+atan(Y/(B+L(Y)))-Y
        hyp = ((B+d)**2+Y*Y).sqrt()
        dmargin = sigmoid(A+2-U(A+2))*min(D(2).ln(),(hyp/B).ln())-(U(A+Y)-A-Y).exp()-d
        margin = min(xmargin,rmargin,ymargin,dmargin)
        assert margin > D('.0001') and d>0
        S = L(Y)/Y
        f = Q*B*(1/(B+r)+S/(4*Y*(1-S*S)))
        assert 4*f<A
        # L_u part at a=4, written as powers and exponentials.
        UC = D('1.024')*B*(B/hyp)**3*(d*(4*f/B-1)).exp()/pi
        UR = D('1.16')*(B/r)**4*(-4*Q).exp()*max(one,B/r)/(2*pi).sqrt()
        m = 4*(1+Q)
        if A<4:
            UC *= 2/Y
            UR *= 2*(m+1).sqrt()
            average = one
        else:
            k = ((half/Y+S/(A+r))**2+1/(A+r)**2).sqrt()
            # Maximizer of (v+1)/(v^2+Y^2).
            v = (1+Y*Y).sqrt()-1
            H4 = (1+4*(v+1)/(v*v+Y*Y)).sqrt()+2/Y+4*Q*k
            UC *= 2*pi/(1+x.exp())*H4/(Y-half)
            UR *= 2*pi/(1+x.exp())*((m+1).sqrt()+(m+1)*(m+2).sqrt()/r)
            s = (D('.48') if A<6 else D('.66'))*(B-A)
            average = (s.exp()-1)/(s*s.exp())
            assert P/u/(1+(-x).exp()*(x+C-1)) > s/(B-A)
            assert x+C > 2
        mult = average*(B-A)/B
        if A<8:
            mult *= (A+B)/(2*B)
        UC *= mult
        UR *= mult
        print(f'{A}, {UC:.9f}, {UR:.9f}, {margin:.9f}')
        assert cap>max(UC,UR)
        total += max(UC,UR)
    def moment(k):
        return D(1) if k==0 else D(12)**k + k*moment(k-1)
    far = D('10.4')*pi*(moment(4)/1000+D('.30')*18*moment(2)/125)/D(12).exp()
    assert total<D('.075') and far<D('.008')
    print(f'middle raw {total:.9f} / far {far:.9f}')
    print('PASS')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    audit(Path(__file__).with_name('tables.txt').read_text(encoding='utf-8-sig'))
