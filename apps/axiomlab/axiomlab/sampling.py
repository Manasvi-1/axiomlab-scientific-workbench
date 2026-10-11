"""Four-chain, fixed-template amplitude sampler with an analytic reference.

This bounded laboratory is not a general-purpose GW parameter sampler.
"""
import math
import random
from statistics import mean, variance

from .core import InputError, check, digest
from .gw import COMMON_FIELDS, amplitude_posterior, gw_amplitude, integer, prepare, scalar

SAMPLER_POLICY = {'version':1,'chains':4,'target':'one signed amplitude; proper normal prior',
    'sampler':'random-walk Metropolis with fixed proposal after initialization',
    'diagnostic':'ordinary split R-hat and batch-means mean MCSE; not rank-normalized R-hat or tail ESS',
    'split_rhat_limit':1.05,'moment_sigma_tolerance':0.08}


def diagnose(chains):
    if len(chains) < 2 or any(len(c) != len(chains[0]) for c in chains) or len(chains[0]) < 64:
        raise InputError('Equal chains with at least 64 draws are required.')
    half=len(chains[0])//2
    split=[part for c in chains for part in (c[:half],c[half:2*half])]
    within=mean(variance(c) for c in split)
    if within <= 0:
        raise InputError('Chains have zero within-chain variation.')
    between=half*variance(mean(c) for c in split)
    rhat=math.sqrt(((half-1)*within/half+between/half)/within)
    # Thirty-two contiguous batches per chain. This estimates the uncertainty
    # of the mean; it is deliberately not labelled bulk/tail ESS.
    size=len(chains[0])//32
    batches=[mean(c[k*size:(k+1)*size]) for c in chains for k in range(32)]
    all_draws=[x for c in chains for x in c]
    return {'split_rhat':rhat,'mean_mcse_batch':math.sqrt(variance(batches)/len(batches)),
            'mean':mean(all_draws),'sigma':math.sqrt(variance(all_draws)),
            'batch_size':size,'batch_count':len(batches)}


def gw_sampler(spec):
    seed=integer(spec.get('seed',2026),'seed',0,2**32-1)
    draws=integer(spec.get('draws',4096),'draws',512,8192)
    warmup=integer(spec.get('warmup',1024),'warmup',256,4096)
    proposal=scalar(spec.get('proposal_scale',2.4),'proposal_scale',0.001,100)
    if draws%64:
        raise InputError('draws must be a multiple of 64.')
    base={k:v for k,v in spec.items() if k not in {'seed','draws','warmup','proposal_scale'}}
    base['tool']='gw_amplitude'
    reference, reference_checks, contract=gw_amplitude(base)
    p=prepare(base)
    hh=p['hh']
    dh=4*p['df']*math.fsum((p['d'][k]*p['h'][k].conjugate()).real/p['psd'][k] for k in p['bins'])
    mu=scalar(base['prior_mean'],'prior_mean',-1e6,1e6)
    prior=scalar(base['prior_sigma'],'prior_sigma',1e-6,1e6)
    center,width,_=amplitude_posterior(hh,dh,mu,prior)
    # Density evaluated through likelihood and prior, not Normal draws.
    def target(z):
        a=center+width*z
        return -.5*hh*(a-dh/hh)**2-.5*((a-mu)/prior)**2
    chains=[];acceptance=[]
    for chain,start in enumerate((-6,-2,2,6)):
        rng=random.Random((seed+7919*chain)%(2**32))
        z=float(start);lp=target(z);values=[];accepted=0
        for iteration in range(warmup+draws):
            candidate=z+rng.gauss(0,proposal);new=target(candidate)
            moved=math.log(max(rng.random(),1e-300)) < new-lp
            if moved:z,lp=candidate,new
            if iteration>=warmup:
                values.append(center+width*z);accepted+=moved
        chains.append(values);acceptance.append(accepted/draws)
    diagnostic=diagnose(chains)
    direct_rng=random.Random(seed^0x5A17)
    direct=[direct_rng.gauss(center,width) for _ in range(4*draws)]
    direct_mean=mean(direct);direct_sigma=math.sqrt(variance(direct))
    mcse=max(diagnostic['mean_mcse_batch'],width/math.sqrt(4*draws))
    checks=reference_checks+[
        check('split_chain_agreement',diagnostic['split_rhat'] < 1.05,diagnostic),
        check('mean_matches_analytic',abs(diagnostic['mean']-center) <= 6*mcse,{'difference':diagnostic['mean']-center,'six_mcse':6*mcse}),
        check('width_matches_analytic',abs(diagnostic['sigma']/width-1) <= .08,{'ratio':diagnostic['sigma']/width}),
        check('direct_sampler_agreement',abs(diagnostic['mean']-direct_mean) <= 6*math.hypot(mcse,width/math.sqrt(4*draws)),{'direct_mean':direct_mean,'direct_sigma':direct_sigma}),
        check('chains_move',all(.05 < a < .95 for a in acceptance),{'acceptance_fraction':acceptance}),
    ]
    return {'analytic':reference,'sampling':diagnostic,'seed':seed,'draws_per_chain':draws,
        'warmup_per_chain':warmup,'acceptance_fraction':acceptance,
        'draws_sha256':digest(chains),'independent_normal_draw_mean':direct_mean,
        'sampler_policy':SAMPLER_POLICY,'detection_claim':None},checks,{
            **contract,'claim':'Sampler agreement for the declared fixed-template, one-amplitude Gaussian model.',
            'limits':contract['limits']+['Diagnostics do not prove convergence in general models.',
                'Batch MCSE and ordinary split R-hat are finite-draw diagnostics; no tail ESS claim.',
                'Mass, distance, time, spin, waveform and PSD parameters are not sampled.']}


SAMPLER_TOOLS={'gw_sampler':gw_sampler}
SAMPLER_FIELDS={'gw_sampler':COMMON_FIELDS|{'prior_mean','prior_sigma','credible_level','seed','draws','warmup','proposal_scale'}}
