"""Optional arithmetic audit of the geometric margins in Gamma, Appendices A/B."""
from fractions import Fraction as Q
from math import factorial
def check(label,*items):
    for i,ok in enumerate(items,1):
        if not ok: raise ArithmeticError((label,i))
    print(label,'PASS',len(items))
def exp(x,n=16):
    if not 0<=x<n+2: raise ValueError(x)
    x=Q(x)
    lo=sum(x**j/factorial(j) for j in range(n+1))
    return lo,lo+x**(n+1)/factorial(n+1)/(1-x/(n+2))
def atan_inv(d):
    terms=[Q((-1)**k,(2*k+1)*d**(2*k+1)) for k in range(8)]
    return sum(terms),sum(terms[:-1])
def main():
    a,b=atan_inv(5)
    c,d=atan_inv(239)
    l,h=Q('3.14159'),Q('3.14160')
    s,t=Q('1.73205'),Q('1.73206')
    check('constants',l<16*a-4*d,16*b-4*c<h,s*s<3<t*t)
    c=Q('1.37')
    check('g Taylor',4*c<(2-c)*l*l,8*c>h*h,10*c+2*(c-2)>h*h,16*c>h*h+6)
    def neg(k,p):
        return (c-1)*(k*(k-1)+p*p)+c*(1-2*k+(-1)**k)
    check('H Taylor',4*c>(c-1)*h*h,2+2*c>(c-1)*(h*h+2),
           all(neg(i,h)<0 for i in (3,4,5)),all(neg(i,l)>0 for i in (6,7)),
           (c-1)*(4*6+2)>4*c)
    x,y=Q('.4'),Q('.41')
    al,ah=Q('1.4918'),Q('1.4919')
    bl,bh=Q('1.5068'),Q('1.5069')
    aa,ab=exp(x,8)
    ba,bb=exp(y,8)
    check('exponential',al<aa<ab<ah,bl<ba<bb<bh)
    def mix(x,e1,e2,p):
        return c*(1+e1)*(1+e1+2*x)-(x*x+p*p)*(1+e2-c)
    v=x/h
    z=1+y+bh
    u=(l-z)/(l+z)
    check('positive minimum',mix(x,ah,al,l)<Q('-.01'),mix(y,bl,bh,h)>Q('.01'),
          c*(l/2+v-v**3/3)>Q('2.325'),u>0,3*h/4-u+u**3/3<Q('2.320'))
    def xi_lower(u,d):
        return exp(2*d)[1]*(1+1/exp(u)[0])**2<4*(1+(u/h)**2)
    v,w=1/h,Q('1.8')/h
    check('arc comparison',v-v**3/3>h/12,w-w**3/3>h/10,Q('1.8')<l/t<h/s<2,
          (Q('3.2')-l)/(Q('3.2')+l)<l*(Q(10,13)-Q(3,4)),
          xi_lower(Q('1.8'),Q('.65')),xi_lower(Q('3.2'),1))
    check('two bank constants',exp(Q('1.91')-h/s)[0]>Q(100,91),
          exp(l/t-Q('.714'))[0]>3)
    c=Q('1.553')
    x=Q(12)
    U=Q('.92')*x-Q('3.2')
    L=Q('.674')*x+Q('2.78')
    check('far bank',U>Q('7.8'),exp(x-U-c)[0]>13,
          exp(L-Q('.6')*x-c)[0]>Q('8.2'),
          Q(12,13)>Q('.92'),Q('.6')*(1+Q(5,41))<Q('.674'),
          exp(Q('7.8'))[0]>999,3*l*Q('.999')>Q('9.4'))
    a=Q('.92')**2-Q('.674')**2
    b=-2*(Q('.92')*Q('3.2')+Q('.674')*Q('2.78'))
    c=Q('3.2')**2+Q('9.4')**2-Q('2.78')**2
    check('quadratic',a>0,b*b-4*a*c<-49)
if __name__=='__main__': main()
