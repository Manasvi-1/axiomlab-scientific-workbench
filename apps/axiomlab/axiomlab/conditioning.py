"""Explicit taper and linear-correlation checks, with covariance-aware projection."""
import math
from .core import InputError, check, required
from .gw import scalar, fft

FIELDS={'tool','data','template','taper_alpha','noise_variance','noise_model','data_source'}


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


def gw_conditioning(spec):
    data=required(spec,'data');template=required(spec,'template')
    if not isinstance(data,list) or not isinstance(template,list) or not 32<=len(data)<=512 or len(data)!=len(template):
        raise InputError('Require equal data/template arrays with 32..512 samples.')
    d=[scalar(x,'data',-1e6,1e6) for x in data];h=[scalar(x,'template',-1e6,1e6) for x in template]
    source=required(spec,'data_source')
    if not isinstance(source,str) or not source.strip() or len(source)>256:raise InputError('Declare a nonempty data_source.')
    if required(spec,'noise_model')!='white_gaussian_known_variance':raise InputError('Declare white_gaussian_known_variance for the original, untapered samples.')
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
    actual_variance=noise*math.fsum(wi**4*hi**2 for wi,hi in zip(w,h))/norm**2
    error=max(abs(a-b) for a,b in zip(correlation,direct));scale=max(max(abs(x) for x in direct),1e-24)
    return {'window':w,'tapered_data':wd,'tapered_template':wh,'lags_samples':lags,'linear_correlation':correlation,
        'fft_length':size,'maximum_direct_error':error,'projection_amplitude':estimate,
        'projection_variance_covariance_aware':actual_variance,'projection_variance_if_covariance_ignored':noise/norm,
        'template_norm_fraction':norm/original_norm,'equivalent_noise_bandwidth_bins':n*math.fsum(x*x for x in w)/math.fsum(w)**2,
        'detection_claim':None},[check('all_linear_lags_match_direct',error<=1e-9*scale,{'absolute_error':error,'scale':scale}),
        check('padding_prevents_wrap',size>=2*n-1,{'fft_length':size,'required':2*n-1})],{
        'arithmetic':'IEEE-754 binary64; independent compensated direct sums',
        'claim':'Symmetric Tukey taper and zero-padded linear correlation agree with direct sums; zero-lag projection variance accounts for taper covariance.',
        'limits':['Correlation is unnormalized and is not a detection statistic.','Tapered samples have heteroscedastic noise and must not enter the iid unknown-variance model.',
            'Known white-noise variance applies to original samples; no PSD whitening or colored-noise claim.','Window endpoints discard information; tapering can change amplitude precision.']}
