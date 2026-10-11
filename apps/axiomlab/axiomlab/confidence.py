"""Exact binomial lower confidence bounds for declared fixed-trial evidence."""
import math
import re
from .core import InputError, check, required
from .gw import integer, scalar

CONFIDENCE_POLICY={'version':1,'method':'one-sided Clopper-Pearson lower bound; Bonferroni across declared groups',
    'maximum_groups':8,'maximum_trials_per_group':8192,'maximum_total_trials':32768,
    'scope':'Conditional on authentic counts and independent, identically distributed fixed trials within each group. No universal scientific confidence score.'}
FIELDS={'tool','groups','family_confidence_level','minimum_coverage','evidence_source','trial_assumption','scope'}


def binomial_upper_tail(k,n,p):
    if k==0:return 1.0
    if p<=0:return 0.0
    if p>=1:return 1.0
    lp=math.log(p);lq=math.log1p(-p)
    logs=[];term=math.lgamma(n+1)-math.lgamma(k+1)-math.lgamma(n-k+1)+k*lp+(n-k)*lq
    for j in range(k,n+1):
        logs.append(term)
        if j<n:term+=math.log(n-j)-math.log(j+1)+lp-lq
    peak=max(logs)
    return min(1.0,math.exp(peak)*math.fsum(math.exp(x-peak) for x in logs))


def exact_lower(k,n,alpha):
    if k==0:return 0.0
    if k==n:return math.exp(math.log(alpha)/n)
    lo=0.0;hi=k/n
    for _ in range(60):
        mid=(lo+hi)/2
        if binomial_upper_tail(k,n,mid)<alpha:lo=mid
        else:hi=mid
    # Return the lower bracket, preserving a conservative direction.
    return lo


def calibration_bound(spec):
    groups=required(spec,'groups')
    if not isinstance(groups,list) or not 1<=len(groups)<=8:raise InputError('Require 1..8 declared evidence groups.')
    confidence=scalar(spec.get('family_confidence_level',.99),'family_confidence_level',.98,.999)
    threshold=scalar(spec.get('minimum_coverage',.98),'minimum_coverage',.5,.999)
    if required(spec,'trial_assumption')!='independent_fixed_trials_per_group':raise InputError('Declare independent_fixed_trials_per_group; adaptively stopped or dependent trials are unsupported.')
    source=required(spec,'evidence_source');scope=required(spec,'scope')
    if not isinstance(source,str) or not re.fullmatch(r'[A-Za-z0-9_.:-]{1,64}',source):raise InputError('Require a source identifier.')
    if not isinstance(scope,str) or not scope.strip() or len(scope)>1000:raise InputError('Declare a nonempty bounded scientific scope.')
    names=set();validated=[];total=0
    for group in groups:
        if not isinstance(group,dict) or set(group)!={'id','successes','trials'}:raise InputError('Each group requires exactly id, successes and trials.')
        name=group['id']
        if not isinstance(name,str) or not re.fullmatch(r'[A-Za-z0-9_.:-]{1,64}',name) or name in names:raise InputError('Group identifiers must be valid and unique.')
        names.add(name);n=integer(group['trials'],'trials',1,8192);k=integer(group['successes'],'successes',0,n)
        total+=n;validated.append((name,k,n))
    if total>32768:raise InputError('Total declared trials exceed 32768.')
    alpha=(1-confidence)/len(groups);rows=[];checks=[]
    for name,k,n in validated:
        lower=exact_lower(k,n,alpha)
        rows.append({'id':name,'successes':k,'trials':n,'observed_coverage':k/n,'lower_confidence_bound':lower})
        checks.append(check(name+'_coverage_evidence',lower>threshold,{'lower_bound':lower,'required_strictly_above':threshold}))
    return {'groups':rows,'family_confidence_level':confidence,'per_group_alpha':alpha,'minimum_coverage':threshold,
        'evidence_source':source,'declared_scope':scope,'policy':CONFIDENCE_POLICY,
        'universal_confidence_score':None},checks,{'arithmetic':'IEEE-754 binary64; log-domain binomial tail and bounded bisection',
        'claim':'Declared fixed-trial coverage counts support the specified lower bound under the stated statistical assumptions.',
        'limits':['Counts, preregistration and independence are declarations, not externally authenticated evidence.',
            'A credible level, a confidence-bound coverage guarantee and scientific correctness are different quantities.',
            'Bonferroni controls simultaneous lower bounds; it does not validate unspecified populations, models or adaptive trial selection.',
            'A failed or insufficient lower bound is REJECTED, never replaced by the requested confidence percentage.']}
