"""Original finite-chain diagnostics; formulas documented in INFERENCE.md."""
import math
from statistics import NormalDist, mean, median, variance
from .core import InputError
from .gw import fft


def quantile(values, probability):
    ordered=sorted(values); position=(len(ordered)-1)*probability
    lo=int(position); hi=min(lo+1,len(ordered)-1)
    return ordered[lo]+(position-lo)*(ordered[hi]-ordered[lo])


def split(chains):
    half=len(chains[0])//2
    return [part for chain in chains for part in (chain[:half],chain[-half:])]


def normal_scores(chains):
    width=len(chains[0]); flat=[x for c in chains for x in c]
    ordering=sorted(range(len(flat)),key=flat.__getitem__); scores=[0.0]*len(flat)
    start=0; normal=NormalDist()
    while start<len(flat):
        end=start+1
        while end<len(flat) and flat[ordering[end]]==flat[ordering[start]]:end+=1
        rank=(start+1+end)/2
        score=normal.inv_cdf((rank-.375)/(len(flat)+.25))
        for index in ordering[start:end]:scores[index]=score
        start=end
    return [scores[k:k+width] for k in range(0,len(scores),width)]


def rhat(chains):
    n=len(chains[0]); within=mean(variance(c) for c in chains)
    if within<=0:return None
    return math.sqrt(((n-1)*within/n+variance(mean(c) for c in chains))/within)


def autocovariance(values):
    n=len(values); center=mean(values); size=1<<(2*n-1).bit_length()
    spectrum=fft([x-center for x in values]+[0.0]*(size-n))
    return [x.real/n for x in fft([abs(z)**2 for z in spectrum],inverse=True)[:n]]


def ess(chains):
    n=len(chains[0]); total=n*len(chains)
    cov=[autocovariance(c) for c in chains]
    within=mean(c[0] for c in cov)*n/(n-1)
    pooled=(n-1)*within/n+variance(mean(c) for c in chains)
    if pooled<=0:return 0.0
    rho=[1.0]+[1-(within-mean(c[k] for c in cov))/pooled for k in range(1,n)]
    # Geyer initial positive, monotone paired sequence, including the final
    # positive even lag used by the reference estimator for antithetic draws.
    pairs=[rho[0]+rho[1]]; terminal=0.0
    if pairs[0]<=0:
        pairs=[]; terminal=1.0
    else:
        for k in range(2,n-2,2):
            pair=rho[k]+rho[k+1]
            terminal=max(rho[k],0.0)
            if pair<0:break
            if k==n-4:break
            pairs.append(min(pair,pairs[-1]))
    tau=max(-1+2*math.fsum(pairs)+terminal,1/math.log10(total))
    return total/tau


def diagnose(chains):
    if (not isinstance(chains,list) or not 2<=len(chains)<=8 or
        any(not isinstance(c,list) or not 64<=len(c)<=8192 or len(c)!=len(chains[0]) for c in chains) or
        any(isinstance(x,bool) or not isinstance(x,(int,float)) or not math.isfinite(x) or abs(x)>1e100 for c in chains for x in c)):
        raise InputError('Require 2..8 equal finite chains with 64..8192 draws.')
    segments=split(chains); flat=[x for c in chains for x in c]
    ordinary=rhat(segments)
    if ordinary is None:raise InputError('Chains have zero within-chain variation.')
    rank_rhat=rhat(normal_scores(segments)); midpoint=median([x for c in segments for x in c])
    folded_rhat=rhat(normal_scores([[abs(x-midpoint) for x in c] for c in segments]))
    if rank_rhat is None or folded_rhat is None:raise InputError('Rank diagnostics are degenerate.')
    tail=[]
    for probability in (.05,.95):
        bound=quantile(flat,probability)
        tail.append(ess(split([[float(x<=bound) for x in c] for c in chains])))
    size=len(chains[0])//32
    batches=[mean(c[k*size:(k+1)*size]) for c in chains for k in range(32)]
    return {'split_rhat':ordinary,'rank_normalized_rhat':max(rank_rhat,folded_rhat),
            'rank_split_rhat':rank_rhat,'folded_split_rhat':folded_rhat,
            'ess_bulk':ess(normal_scores(segments)),'ess_tail':min(tail),
            'mean_mcse_batch':math.sqrt(variance(batches)/len(batches)),
            'mean':mean(flat),'sigma':math.sqrt(variance(flat)),
            'batch_size':size,'batch_count':len(batches)}
