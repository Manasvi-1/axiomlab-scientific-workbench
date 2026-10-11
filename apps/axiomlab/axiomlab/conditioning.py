"""Explicit taper and linear-correlation checks, with covariance-aware projection."""
import math
from .core import InputError, check, required, enforce_provenance
from .gw import scalar, fft

FIELDS={'tool','data','template','taper_alpha','noise_variance','noise_model','data_source','noise_correlation','noise_covariance_lags','correlation_source','parents'}


def tukey(n,alpha):
    if alpha==0:return [1.0]*n
    result=[]
    for i in range(n):
        position=i/(n-1)
        if position<alpha/2:value=.5*(1+math.cos(math.pi*(2*position/alpha-1)))
        elif position>1-alpha/2:value=.5*(1+math.cos(math.pi*(2*position/alpha-2/alpha+1)))
        else:value=1.0
        result.append(value)
    return result


def ar1_quadratic(weights,rho):
    """Positive innovation-factor evaluation of b' R b, R[i,j]=rho**|i-j|."""
    tail=0.0;terms=[]
    for index in range(len(weights)-1,-1,-1):
        tail=weights[index]+rho*tail
        terms.append(tail*tail*(1 if index==0 else 1-rho*rho))
    return math.fsum(terms)


def stationary_covariance_cholesky(correlations):
    """Validate and factor a bounded stationary Toeplitz correlation matrix."""
    n=len(correlations);factor=[[0.0]*n for _ in range(n)]
    for i in range(n):
        for j in range(i+1):
            value=correlations[i-j]-math.fsum(factor[i][k]*factor[j][k] for k in range(j))
            if i==j:
                if not math.isfinite(value) or value<=1e-12:
                    raise InputError('Declared covariance must be strictly positive definite.')
                factor[i][j]=math.sqrt(value)
            else:factor[i][j]=value/factor[j][j]
    return factor


def gw_conditioning(spec):
    data=required(spec,'data');template=required(spec,'template')
    if not isinstance(data,list) or not isinstance(template,list) or not 32<=len(data)<=512 or len(data)!=len(template):
        raise InputError('Require equal data/template arrays with 32..512 samples.')
    d=[scalar(x,'data',-1e6,1e6) for x in data];h=[scalar(x,'template',-1e6,1e6) for x in template]
    source=required(spec,'data_source')
    if not isinstance(source,str) or not source.strip() or len(source)>256:raise InputError('Declare a nonempty data_source.')
    model=required(spec,'noise_model');rho=0.0;lineage=None;covariance_lags=None;covariance_factor=None
    if model=='stationary_gaussian_ar1_known_variance':
        if 'noise_covariance_lags' in spec:raise InputError('Use noise_covariance_lags only with the declared stationary known covariance model.')
        rho=scalar(required(spec,'noise_correlation'),'noise_correlation',-.95,.95)
        covariance_source=required(spec,'correlation_source')
        if not isinstance(covariance_source,str) or not covariance_source.strip() or len(covariance_source)>256:raise InputError('Declare a bounded correlation_source.')
        lineage=enforce_provenance([covariance_source],[source],spec.get('parents',{}))
    elif model=='stationary_gaussian_known_covariance':
        if 'noise_correlation' in spec:raise InputError('Use noise_correlation only with the declared AR(1) model.')
        if len(d)>128:raise InputError('The general stationary covariance model is bounded to 128 samples per request.')
        raw=required(spec,'noise_covariance_lags')
        if not isinstance(raw,list) or len(raw)!=len(d):raise InputError('Declare one stationary correlation per lag, including lag zero, matching the sample count.')
        covariance_lags=[scalar(x,'noise_covariance_lags',-1,1) for x in raw]
        if not math.isclose(covariance_lags[0],1.0,rel_tol=0,abs_tol=1e-12):raise InputError('The lag-zero covariance correlation must equal one.')
        covariance_source=required(spec,'correlation_source')
        if not isinstance(covariance_source,str) or not covariance_source.strip() or len(covariance_source)>256:raise InputError('Declare a bounded correlation_source.')
        lineage=enforce_provenance([covariance_source],[source],spec.get('parents',{}))
        covariance_factor=stationary_covariance_cholesky(covariance_lags)
    elif model=='white_gaussian_known_variance':
        if any(key in spec for key in ('noise_correlation','noise_covariance_lags','correlation_source','parents')):raise InputError('Correlation fields require a declared correlated covariance model.')
    else:raise InputError('Declare white_gaussian_known_variance or stationary_gaussian_ar1_known_variance for the original samples.')
    noise=scalar(required(spec,'noise_variance'),'noise_variance',1e-12,1e12)
    alpha=scalar(spec.get('taper_alpha',.25),'taper_alpha',0,1);n=len(d);w=tukey(n,alpha)
    wd=[a*b for a,b in zip(w,d)];wh=[a*b for a,b in zip(w,h)]
    size=1<<(2*n-1).bit_length()
    ds=fft(wd+[0]*(size-n));hs=fft(wh+[0]*(size-n))
    circular=fft([a*b.conjugate() for a,b in zip(ds,hs)],inverse=True)
    lags=list(range(1-n,n));correlation=[circular[lag%size].real for lag in lags]
    direct=[math.fsum(wd[j+lag]*wh[j] for j in range(max(0,-lag),min(n,n-lag))) for lag in lags]
    norm=math.fsum(x*x for x in wh);original_norm=math.fsum(x*x for x in h)
    if norm<=1e-24 or original_norm<=1e-24:raise InputError('The original and tapered template norms must be resolved.')
    estimate=math.fsum(a*b for a,b in zip(wd,wh))/norm
    weights=[wi*wi*hi for wi,hi in zip(w,h)]
    if covariance_lags is None:
        quadratic=ar1_quadratic(weights,rho)
        direct_quadratic=math.fsum([x*x for x in weights]+[2*weights[i]*weights[j]*rho**(j-i) for i in range(n) for j in range(i+1,n)])
    else:
        quadratic=math.fsum(math.fsum(covariance_factor[i][k]*weights[i] for i in range(k,n))**2 for k in range(n))
        direct_quadratic=math.fsum(weights[i]*weights[j]*covariance_lags[abs(i-j)] for i in range(n) for j in range(n))
        if not math.isfinite(quadratic) or quadratic<=0:raise InputError('Declared covariance gives an unresolved projection variance.')
    actual_variance=noise*quadratic/norm**2
    white_taper_variance=noise*math.fsum(x*x for x in weights)/norm**2
    error=max(abs(a-b) for a,b in zip(correlation,direct));scale=max(max(abs(x) for x in direct),1e-24)
    return {'window':w,'tapered_data':wd,'tapered_template':wh,'lags_samples':lags,'linear_correlation':correlation,
        'fft_length':size,'maximum_direct_error':error,'projection_amplitude':estimate,
        'projection_variance_covariance_aware':actual_variance,'projection_variance_if_covariance_ignored':noise/norm,
        'projection_variance_if_correlations_ignored':white_taper_variance,
        'noise_contract':{'model':model,'known_correlation':rho if covariance_lags is None else None,'known_covariance_lags':covariance_lags,'variance_parameter':'original stationary marginal variance','correlation_source':spec.get('correlation_source'),'lineage':lineage},
        'template_norm_fraction':norm/original_norm,'equivalent_noise_bandwidth_bins':n*math.fsum(x*x for x in w)/math.fsum(w)**2,
        'detection_claim':None},[check('all_linear_lags_match_direct',error<=1e-9*scale,{'absolute_error':error,'scale':scale}),
        check('projection_covariance_matches_direct',abs(quadratic-direct_quadratic)<=1e-9*quadratic and quadratic>0,{'innovation_quadratic':quadratic,'direct_quadratic':direct_quadratic}),
        check('padding_prevents_wrap',size>=2*n-1,{'fft_length':size,'required':2*n-1})],{
        'arithmetic':'IEEE-754 binary64; independent compensated direct sums',
        'claim':'Symmetric Tukey taper and zero-padded linear correlation agree with direct sums; zero-lag projection variance accounts for taper covariance.',
        'limits':['Correlation is unnormalized and is not a detection statistic.','Tapered samples have heteroscedastic noise and must not enter the iid unknown-variance model.',
            'Known variance and white, AR(1), or declared stationary Toeplitz covariance apply to original samples. Covariance and source ancestry are declared, not estimated or authenticated; nonstationary covariance and PSD whitening remain unsupported.','Window endpoints discard information; tapering can change amplitude precision.']}
