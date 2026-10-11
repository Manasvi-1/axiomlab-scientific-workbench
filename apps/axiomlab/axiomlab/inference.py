"""Bounded time-domain Normal-Inverse-Gamma laboratory, not astrophysical inference."""
import math
import random
from statistics import mean, variance
from .core import InputError, check, digest, required, enforce_provenance
from .diagnostics import diagnose, quantile
from .gw import scalar, integer
from .student_t import student_t_quantile

INFERENCE_POLICY={'version':3,'model':'white or declared stationary AR(1) Gaussian time-domain noise; unknown marginal variance',
    'prior':'proper Normal-Inverse-Gamma; shape > 2', 'chains':4,
    'diagnostics':'rank folded split R-hat < 1.01; bulk/tail ESS >= 400',
    'credible_intervals':'empirical equal-tail quantiles plus numerically evaluated analytic Student-t amplitude and predictive intervals'}
FIELDS={'tool','data','template','data_source','prior_source','parents','noise_model',
    'prior_mean','prior_precision','prior_shape','prior_scale','seed','draws','warmup','credible_level','probe_template','noise_correlation','correlation_source','prediction_mode'}


def prepare(spec):
    data=required(spec,'data'); template=required(spec,'template')
    if not isinstance(data,list) or not isinstance(template,list) or not 32<=len(data)<=512 or len(template)!=len(data):
        raise InputError('Require equal data/template arrays with 32..512 samples.')
    data=[scalar(x,'data',-1e6,1e6) for x in data];template=[scalar(x,'template',-1e6,1e6) for x in template]
    model=required(spec,'noise_model')
    sources=[required(spec,k) for k in ('data_source','prior_source')]
    if model=='stationary_gaussian_ar1_unknown_variance':
        rho=scalar(required(spec,'noise_correlation'),'noise_correlation',-.95,.95)
        correlation_source=required(spec,'correlation_source')
        sources.append(correlation_source)
        denominator=math.sqrt(1-rho*rho)
        data=[data[0]]+[(data[i]-rho*data[i-1])/denominator for i in range(1,len(data))]
        template=[template[0]]+[(template[i]-rho*template[i-1])/denominator for i in range(1,len(template))]
    elif model=='white_gaussian_unknown_variance':
        if 'noise_correlation' in spec or 'correlation_source' in spec:
            raise InputError('Correlation fields require the declared AR(1) model.')
    else:raise InputError('Declare white_gaussian_unknown_variance or stationary_gaussian_ar1_unknown_variance; tapered or arbitrary covariance is unsupported.')
    if any(not isinstance(x,str) or not x.strip() or len(x)>64 for x in sources):raise InputError('Declare bounded nonempty source identifiers.')
    lineage=enforce_provenance(sources[1:],[sources[0]],spec.get('parents',{}))
    mu=scalar(required(spec,'prior_mean'),'prior_mean',-1e6,1e6)
    k=scalar(required(spec,'prior_precision'),'prior_precision',1e-6,1e6)
    shape=scalar(required(spec,'prior_shape'),'prior_shape',2.000001,1e6)
    scale=scalar(required(spec,'prior_scale'),'prior_scale',1e-12,1e12)
    hh=math.fsum(x*x for x in template)
    if hh<=1e-24:raise InputError('Template norm must be positive and resolved.')
    precision=k+hh; center=(k*mu+math.fsum(x*y for x,y in zip(template,data)))/precision
    posterior_shape=shape+len(data)/2
    posterior_scale=scale+.5*(math.fsum((d-center*h)**2 for d,h in zip(data,template))+k*(center-mu)**2)
    return data,template,mu,k,shape,scale,center,precision,posterior_shape,posterior_scale,lineage


def predictive_parameters(spec,center,precision,an,bn,probe,level):
    mode=spec.get('prediction_mode','independent_probe')
    if mode not in ('independent_probe','ar1_next_sample'):raise InputError('Declare independent_probe or ar1_next_sample prediction_mode.')
    if mode=='ar1_next_sample' and spec['noise_model']!='stationary_gaussian_ar1_unknown_variance':
        raise InputError('One-step forecasting requires the declared AR(1) model.')
    rho=spec.get('noise_correlation',0) if mode=='ar1_next_sample' else 0
    effective_probe=probe-rho*spec['template'][-1]
    offset=rho*spec['data'][-1]
    noise_factor=1-rho*rho
    predictive_mean=offset+center*effective_probe
    predictive_factor=noise_factor+effective_probe*effective_probe/precision
    critical=student_t_quantile((1+level)/2,2*an)
    amplitude_scale=math.sqrt(bn/(an*precision))
    predictive_scale=math.sqrt(bn/an*predictive_factor)
    return mode,effective_probe,offset,noise_factor,predictive_mean,predictive_factor,critical,amplitude_scale,predictive_scale


def gw_joint_inference(spec):
    d,h,mu,k,alpha,beta,center,precision,an,bn,lineage=prepare(spec)
    seed=integer(spec.get('seed',2026),'seed',0,2**32-1)
    draws=integer(spec.get('draws',2048),'draws',512,8192);warmup=integer(spec.get('warmup',512),'warmup',256,4096)
    if draws%64:raise InputError('draws must be a multiple of 64.')
    level=scalar(spec.get('credible_level',.9),'credible_level',.5,.99)
    probe=scalar(spec.get('probe_template',1),'probe_template',-1e6,1e6)
    mode,effective_probe,offset,noise_factor,predictive_mean,predictive_factor,critical,amplitude_scale,predictive_scale=predictive_parameters(spec,center,precision,an,bn,probe,level)
    expected_v=bn/(an-1);var_v=bn*bn/((an-1)**2*(an-2));var_a=expected_v/precision
    amplitude=[];noise=[]
    for index,start in enumerate((-6,-2,2,6)):
        rng=random.Random((seed+7919*index)%2**32);a=center+start*math.sqrt(var_a);v=expected_v*(index+1)
        aa=[];vv=[]
        for step in range(warmup+draws):
            a=rng.gauss(center,math.sqrt(v/precision))
            conditional_scale=beta+.5*(math.fsum((x-a*y)**2 for x,y in zip(d,h))+k*(a-mu)**2)
            v=conditional_scale/rng.gammavariate(alpha+(len(d)+1)/2,1)
            if step>=warmup:aa.append(a);vv.append(v)
        amplitude.append(aa);noise.append(vv)
    summaries={'amplitude':diagnose(amplitude),'noise_variance':diagnose(noise)}
    direct_rng=random.Random(seed^0x5A17);direct_a=[];direct_v=[];predictive=[]
    for _ in range(4*draws):
        v=bn/direct_rng.gammavariate(an,1);a=direct_rng.gauss(center,math.sqrt(v/precision))
        direct_a.append(a);direct_v.append(v)
    predictive_rng=random.Random(seed^0xA317)
    for ac,vc in zip(amplitude,noise):
        predictive.extend(predictive_rng.gauss(offset+a*effective_probe,math.sqrt(v*noise_factor)) for a,v in zip(ac,vc))
    checks=[]
    for name,expected,spread,direct in [('amplitude',center,math.sqrt(var_a),direct_a),('noise_variance',expected_v,math.sqrt(var_v),direct_v)]:
        summary=summaries[name];mcse=max(summary['mean_mcse_batch'],spread/math.sqrt(4*draws))
        checks.extend([check(name+'_chains',summary['rank_normalized_rhat']<1.01 and min(summary['ess_bulk'],summary['ess_tail'])>=400,summary),
            check(name+'_mean',abs(summary['mean']-expected)<=6*mcse,{'expected':expected,'six_mcse':6*mcse}),
            check(name+'_width',abs(summary['sigma']/spread-1)<=.12,{'sigma_ratio':summary['sigma']/spread}),
            check(name+'_direct',abs(summary['mean']-mean(direct))<=6*math.hypot(mcse,spread/math.sqrt(4*draws)),{'independent_mean':mean(direct)})])
        flat=[x for c in (amplitude if name=='amplitude' else noise) for x in c]
        summaries[name]['credible_interval']=[quantile(flat,(1-level)/2),quantile(flat,(1+level)/2)]
    summaries['amplitude']['analytic_credible_interval']=[center-critical*amplitude_scale,center+critical*amplitude_scale]
    predictive_variance=expected_v*predictive_factor
    batch_size=len(predictive)//128
    predictive_batches=[mean(predictive[i:i+batch_size]) for i in range(0,len(predictive),batch_size)]
    predictive_mcse=max(math.sqrt(variance(predictive_batches)/len(predictive_batches)),math.sqrt(predictive_variance/(4*draws)))
    checks.append(check('predictive_moments',abs(mean(predictive)-predictive_mean)<=6*predictive_mcse and abs(variance(predictive)/predictive_variance-1)<=.12,{'analytic_mean':predictive_mean,'analytic_variance':predictive_variance,'draw_mean':mean(predictive),'draw_variance':variance(predictive)}))
    return {'analytic':{'amplitude_mean':center,'amplitude_variance':var_a,'noise_variance_mean':expected_v,'noise_variance_variance':var_v,
        'posterior_precision':precision,'posterior_shape':an,'posterior_scale':bn,'amplitude_student_t_df':2*an,
        'amplitude_student_t_scale':math.sqrt(bn/(an*precision))},'sampling':summaries,'credible_level':level,
        'predictive':{'mode':mode,'probe_template':probe,'effective_probe_template':effective_probe,'conditional_offset':offset,
            'analytic_mean':predictive_mean,'analytic_variance':predictive_variance,'student_t_df':2*an,'student_t_scale':predictive_scale,
            'analytic_credible_interval':[predictive_mean-critical*predictive_scale,predictive_mean+critical*predictive_scale],
            'credible_interval':[quantile(predictive,(1-level)/2),quantile(predictive,(1+level)/2)]},
        'draws_per_chain':draws,'seed':seed,'warmup_per_chain':warmup,'draws_sha256':digest([amplitude,noise]),
        'noise_contract':{'model':spec['noise_model'],'known_correlation':spec.get('noise_correlation',0),
            'variance_parameter':'original stationary marginal variance; not AR innovation variance',
            'predictive_scope':('one next sample conditioned on the last observation in the declared stationary AR(1) process' if mode=='ar1_next_sample' else 'independent new noise realization at the declared template probe; not continuation of the observed time series')},
        'policy':INFERENCE_POLICY,'lineage':lineage,'detection_claim':None},checks,{
        'arithmetic':'IEEE-754 binary64; seeded finite Monte Carlo',
        'claim':'Gibbs posterior agreement for one fixed amplitude and unknown Gaussian marginal variance and the declared white/AR(1) covariance.',
        'limits':['credible_interval remains an empirical finite-draw interval; analytic_credible_interval uses bounded binary64 Student-t quadrature and inversion. Noise-variance intervals remain empirical.','The declared model and source ancestry are assumptions, not observational authentication.',
        'Tapered, arbitrary colored, nonstationary and astrophysical waveform-parameter inference are unsupported. Known AR(1) correlation is not estimated from these data.','Finite-chain diagnostics do not prove convergence.']}
