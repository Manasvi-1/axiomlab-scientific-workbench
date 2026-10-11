"""Bounded binary64 Student-t inversion for the proper NIG laboratory.

Integrates the symmetric density with adaptive Simpson quadrature. The
quadrature estimate is numerical evidence, not a rigorous arithmetic bound.
"""
import math
from functools import lru_cache
from .core import InputError
from .gw import scalar


def student_t_cdf(x, df):
    x=scalar(x,'Student-t x',-8,8)
    df=scalar(df,'Student-t degrees of freedom',36,2000512)
    if x==0:return .5
    if df<128:
        log_norm=math.lgamma((df+1)/2)-math.lgamma(df/2)-.5*math.log(df*math.pi)
    else:
        log_norm=-.5*math.log(2*math.pi)-1/(4*df)+1/(24*df**3)-1/(20*df**5)+17/(112*df**7)
    def density(t):return math.exp(log_norm-(df+1)/2*math.log1p(t*t/df))
    budget=[0]
    def integrate(a,b,fa,fm,fb,whole,tolerance,depth):
        budget[0]+=2
        if budget[0]>4096:raise InputError('Student-t quadrature budget exceeded.')
        m=(a+b)/2;fl=density((a+m)/2);fr=density((m+b)/2)
        left=(m-a)*(fa+4*fl+fm)/6;right=(b-m)*(fm+4*fr+fb)/6
        error=left+right-whole
        if abs(error)<=15*tolerance:return left+right+error/15
        if depth==0:raise InputError('Student-t quadrature did not converge.')
        return integrate(a,m,fa,fl,fm,left,tolerance/2,depth-1)+integrate(m,b,fm,fr,fb,right,tolerance/2,depth-1)
    end=abs(x);fa=density(0);fm=density(end/2);fb=density(end)
    mass=integrate(0,end,fa,fm,fb,end*(fa+4*fm+fb)/6,1e-12,18)
    return .5+math.copysign(mass,x)


def student_t_quantile(p,df):
    p=scalar(p,'Student-t probability',.005,.995)
    df=scalar(df,'Student-t degrees of freedom',36,2000512)
    return _quantile(p,df)


@lru_cache(maxsize=256)
def _quantile(p,df):
    if p==.5:return 0.0
    target=max(p,1-p);lo=0.0;hi=8.0
    if student_t_cdf(hi,df)<target:raise InputError('Student-t quantile bracket exceeded.')
    for _ in range(44):
        mid=(lo+hi)/2
        if student_t_cdf(mid,df)<target:lo=mid
        else:hi=mid
    return math.copysign((lo+hi)/2,p-.5)
