'use strict';
const TOKEN=document.querySelector('meta[name=axiom-token]').content;const $=id=>document.getElementById(id);let current=null,active=null;
const samples={tool:'fit_polynomial',degree:1,train:[{source:'fit-a',x:'0',y:'3'},{source:'fit-b',x:'1',y:'5'}],heldout:[{source:'check-a',x:'2',y:'7'},{source:'check-b',x:'3',y:'9'}],parents:{}};
const examples={integral:{tool:'integrate_polynomial',coefficients:[{re:'1',im:'2'},'3'],lower:'0',upper:'1'},linear:{tool:'solve_linear',matrix:[['2','1'],['1','-1']],rhs:['1','2']},fit:samples,root:{tool:'root_bracket',coefficients:['-2','0','1'],lower:'1',upper:'2',steps:40},reject:{tool:'integrate_polynomial',coefficients:[{re:'1',im:'2'},'3'],lower:'0',upper:'1',candidate:{re:'5/2',im:'3'}},leak:{...samples,parents:{'fit-a':['shared-data'],'check-a':['shared-data']}}};
async function loadExample(){const key=$('preset').value;$('error').hidden=true;$('run').disabled=true;try{const spec=(key.startsWith('gw_')||key.startsWith('calibration_'))?await api('/api/examples/'+key):examples[key];if($('preset').value===key)$('spec').value=JSON.stringify(spec,null,2)}catch(e){showError(e)}finally{if(!active && $('preset').value===key)$('run').disabled=false}}
async function api(path,body,raw=false){const response=await fetch(path,body?{method:'POST',headers:{'Content-Type':'application/json','X-Axiom-Token':TOKEN},body:raw?body:JSON.stringify(body)}:{});const data=await response.json();if(!response.ok)throw Error(data.error||'Request failed.');return data}
function badge(node,status){node.textContent=status;node.className='badge '+status}
function showError(error){$('error').textContent=error.message||String(error);$('error').hidden=false}
function render(row){current=row;$('empty').hidden=true;$('evidence').hidden=false;badge($('status'),row.status);const report=row.report;renderSensitivity(report?.result);renderObservation(report?.result);renderCoverage(report?.result);renderPrediction(report?.result);renderConditioning(report?.result);$('checks').replaceChildren();$('feedback').textContent='';$('download').disabled=!report;$('replay').disabled=!report;
if(!report){$('claim').textContent=row.status==='QUEUED'?'Waiting for an execution slot.':'Calculating and checking…';$('result').textContent='Scientific calculation worker';$('limits').textContent='The verification policy was recorded before calculation.';$('meta').textContent='Run '+row.id;$('raw').textContent='';return}
$('claim').textContent=report.contract?.claim||report.error?.message||row.status;$('result').textContent=JSON.stringify(report.result||report.error,null,2);
for(const c of report.checks||[])$('checks').append(checkItem(c));
$('limits').textContent=(report.contract?.limits||['This run did not produce a verified scientific result.']).join(' ') + (report.contract?.shared?' Shared foundations: '+report.contract.shared.join(', ')+'.':'');$('meta').textContent='Run '+row.id+'\n'+(report.runtime?.elapsed_ms??'—')+' ms · Python '+(report.runtime?.python||'—')+'\nInput SHA-256 '+(report.input_sha256||'not available');$('raw').textContent=JSON.stringify(report,null,2)}
async function history(){const {runs}=await api('/api/runs');$('verified').textContent=runs.filter(r=>r.status==='VERIFIED').length;$('rejected').textContent=runs.filter(r=>!['VERIFIED','QUEUED','RUNNING'].includes(r.status)).length;const body=$('history');body.replaceChildren();if(!runs.length){const tr=document.createElement('tr'),td=document.createElement('td');td.colSpan=4;td.className='small';td.textContent='No experiments yet.';tr.append(td);body.append(tr)}for(const r of runs){const tr=document.createElement('tr'),id=document.createElement('td'),tool=document.createElement('td'),state=document.createElement('td'),time=document.createElement('td'),button=document.createElement('button'),pill=document.createElement('span');button.className='open-run';button.textContent=r.id.slice(0,8);button.onclick=async()=>{try{render(await api('/api/runs/'+r.id))}catch(e){showError(e)}};id.append(button);tool.textContent=r.tool.replaceAll('_',' ');badge(pill,r.status);state.append(pill);time.textContent=new Date(r.created).toLocaleTimeString([],{hour:'2-digit',minute:'2-digit'});tr.append(id,tool,state,time);body.append(tr)}}
async function audit(){const a=await api('/api/audit');$('audit-state').textContent=a.ok?'Consistent':'Mismatch';$('audit-state').style.color=a.ok?'var(--green)':'var(--red)';return a}
async function poll(id){try{const row=await api('/api/runs/'+id);render(row);await history();if(['QUEUED','RUNNING'].includes(row.status)){setTimeout(()=>poll(id),350);return}active=null;$('run').disabled=false;await audit()}catch(e){showError(e);active=null;$('run').disabled=false}}
$('preset').onchange=loadExample;$('run').onclick=async()=>{if(active)return;$('error').hidden=true;try{const input=$('spec').value;JSON.parse(input);$('run').disabled=true;const run=await api('/api/runs',input,true);active=run.id;await poll(run.id)}catch(e){showError(e);$('run').disabled=false}};
$('download').onclick=()=>{if(!current?.report)return;const blob=new Blob([JSON.stringify(current,null,2)],{type:'application/json'}),url=URL.createObjectURL(blob),a=document.createElement('a');a.href=url;a.download='axiomlab-'+current.id+'.json';a.click();setTimeout(()=>URL.revokeObjectURL(url),1000)};
$('replay').onclick=async()=>{if(!current?.report)return;$('replay').disabled=true;$('feedback').textContent='Recomputing with the recorded input…';try{const result=await api('/api/replay',current);$('feedback').textContent=(result.reproduced?'Reproduced. ':'Not reproduced. ')+result.reason}catch(e){$('feedback').textContent=e.message}finally{$('replay').disabled=false}};
$('audit').onclick=async()=>{try{const a=await audit();$('feedback').textContent=a.ok?'Local chain and stored runs agree across '+a.events+' events. '+a.limit:'Integrity mismatch: '+a.problems.join('; ')}catch(e){$('feedback').textContent=e.message}};
async function research(){const data=await api('/api/research');for(const paper of data.papers){const li=document.createElement('li'),link=document.createElement('a'),note=document.createElement('p');link.href=paper.url;link.target='_blank';link.rel='noopener';link.textContent=paper.date+' · '+paper.title;note.className='hint';note.textContent=paper.relevance;li.append(link,note);$('research-list').append(li)}}
loadExample();Promise.all([history(),audit(),research()]).catch(showError);

function renderSensitivity(result){
 const rows=result?.scenarios;
 $('sensitivity').hidden=!Array.isArray(rows);
 $('sensitivity-rows').replaceChildren();$('sensitivity-plot').replaceChildren();
 if(!Array.isArray(rows))return;
 const ns='http://www.w3.org/2000/svg',svg=document.createElementNS(ns,'svg');
 svg.setAttribute('viewBox','0 0 520 '+(rows.length*42+42));
 svg.setAttribute('role','img');svg.setAttribute('aria-label','Conditional amplitude intervals by assumed noise PSD scale');
 const lo=Math.min(...rows.map(r=>r.credible_interval[0])),hi=Math.max(...rows.map(r=>r.credible_interval[1]));
 const x=value=>100+380*(value-lo)/Math.max(hi-lo,Number.EPSILON);
 rows.forEach((row,index)=>{
  const y=28+42*index;
  const line=document.createElementNS(ns,'line');line.setAttribute('x1',x(row.credible_interval[0]));line.setAttribute('x2',x(row.credible_interval[1]));line.setAttribute('y1',y);line.setAttribute('y2',y);line.setAttribute('stroke','#1e644f');line.setAttribute('stroke-width','4');
  const dot=document.createElementNS(ns,'circle');dot.setAttribute('cx',x(row.posterior_mean));dot.setAttribute('cy',y);dot.setAttribute('r','5');dot.setAttribute('fill','#172a26');
  const label=document.createElementNS(ns,'text');label.setAttribute('x','8');label.setAttribute('y',y+4);label.textContent=row.psd_scale+'× PSD';svg.append(label,line,dot);
  const tr=document.createElement('tr');for(const value of [row.psd_scale+'×',row.posterior_mean.toPrecision(5),row.credible_interval.map(v=>v.toPrecision(5)).join(' to ')]){const td=document.createElement('td');td.textContent=value;tr.append(td)}$('sensitivity-rows').append(tr);
 });
 $('sensitivity-plot').append(svg);
}

function checkItem(check){
 const li=document.createElement('li'),mark=document.createElement('span'),body=document.createElement('div'),name=document.createElement('strong');
 mark.className=check.passed?'checkmark':'failmark';mark.textContent=check.passed?'✓':'×';body.className='checkbody';name.textContent=String(check.name).replaceAll('_',' ');body.append(name);
 if(Array.isArray(check.detail) && check.detail.every(c=>c && typeof c.name==='string' && typeof c.passed==='boolean')){
  const details=document.createElement('details'),summary=document.createElement('summary'),list=document.createElement('ul');
  summary.textContent=check.detail.filter(c=>c.passed).length+' of '+check.detail.length+' checks passed';list.className='checks nested-checks';
  for(const item of check.detail)list.append(checkItem(item));details.append(summary,list);body.append(details);
 }else{const detail=document.createElement('small');detail.textContent=typeof check.detail==='string'?check.detail:JSON.stringify(check.detail);body.append(detail)}
 li.append(mark,body);return li;
}
$('request-file').onchange=async event=>{
 const file=event.target.files[0];if(!file)return;
 try{if(file.size>65536)throw Error('Request JSON must be at most 64 KiB.');if(active)throw Error('Wait for the current calculation to finish.');const text=await file.text();const parsed=JSON.parse(text);if(!parsed || Array.isArray(parsed) || typeof parsed.tool!=='string')throw Error('Choose a calculation request JSON with a tool field.');$('spec').value=text;$('error').hidden=true;$('feedback').textContent='Request loaded. Run verification to inspect it.'}catch(e){showError(e)}finally{event.target.value=''}
};
function renderObservation(result){
 const preview=result?.preview;
 $('observation').hidden=!preview;$('observation-plot').replaceChildren();$('observation-source').replaceChildren();
 if(!preview)return;
 $('observation-summary').textContent=result.detector+' · '+result.sample_count+' samples at '+result.sample_rate_hz+' Hz · GPS ['+result.gps_start+', '+result.gps_end_exclusive+') · '+(result.quality_passed?'All required flags pass.':'Quality policy failed.');
 const ns='http://www.w3.org/2000/svg',svg=document.createElementNS(ns,'svg'),samples=preview.strain,times=preview.seconds_from_start;
 svg.setAttribute('viewBox','0 0 540 260');svg.setAttribute('role','img');svg.setAttribute('aria-label','Raw dimensionless strain against seconds from the window start');
 const lo=Math.min(...samples),hi=Math.max(...samples),span=hi-lo || Math.abs(hi) || 1;
 const x=i=>84+436*i/(samples.length-1),y=v=>214-180*(v-lo)/span;
 for(const [value,position] of [[hi,34],[lo,214]]){const t=document.createElementNS(ns,'text');t.setAttribute('x',4);t.setAttribute('y',position);t.textContent=value.toExponential(2);svg.append(t)}
 const trace=document.createElementNS(ns,'polyline');trace.setAttribute('points',samples.map((v,i)=>x(i)+','+y(v)).join(' '));trace.setAttribute('fill','none');trace.setAttribute('stroke',result.quality_passed?'#1e644f':'#a34034');trace.setAttribute('stroke-width','1.5');svg.append(trace);
 for(const [label,position] of [['0 s',84],[times.at(-1).toFixed(5)+' s',450]]){const t=document.createElementNS(ns,'text');t.setAttribute('x',position);t.setAttribute('y',244);t.textContent=label;svg.append(t)}
 $('observation-plot').append(svg);
 const link=document.createElement('a');link.href=result.source.url;link.textContent='Original GWOSC HDF5 source';link.target='_blank';link.rel='noopener';
 const provenance=document.createElement('p');provenance.textContent=result.origin_status+'. Source SHA-256: '+result.source.sha256;
 $('observation-source').append(link,provenance);
}

function renderCoverage(result){
 const groups=result?.groups;
 $('coverage-evidence').hidden=!Array.isArray(groups);$('coverage-rows').replaceChildren();
 if(!Array.isArray(groups))return;
 $('coverage-summary').textContent=(100*result.family_confidence_level).toFixed(2)+'% simultaneous confidence procedure. Required lower bound: strictly above '+(100*result.minimum_coverage).toFixed(2)+'%. Counts and trial assumptions remain declarations.';
 $('coverage-scope').textContent=result.declared_scope;
 for(const group of groups){const row=document.createElement('tr');for(const value of [group.id,(100*group.observed_coverage).toFixed(2)+'% ('+group.successes+'/'+group.trials+')',(100*group.lower_confidence_bound).toFixed(3)+'%']){const cell=document.createElement('td');cell.textContent=value;row.append(cell)}$('coverage-rows').append(row)}
}

function renderPrediction(result){
 const prediction=result?.predictive;
 $('prediction-evidence').hidden=!prediction?.analytic_credible_interval;$('prediction-rows').replaceChildren();
 if(!prediction?.analytic_credible_interval)return;
 $('prediction-scope').textContent=(100*result.credible_level).toFixed(2)+'% equal-tail intervals. '+result.noise_contract.predictive_scope+'.';
 for(const [name,row] of [['Amplitude',result.sampling.amplitude],[prediction.mode==='ar1_next_sample'?'Next sample':'Independent probe',prediction]]){
  const tr=document.createElement('tr');for(const value of [name,...[row.analytic_credible_interval,row.credible_interval].map(interval=>interval.map(v=>v.toPrecision(6)).join(' to '))]){const td=document.createElement('td');td.textContent=value;tr.append(td)}$('prediction-rows').append(tr);
 }
}

function renderConditioning(result){
 const known=result?.projection_variance_covariance_aware;
 $('conditioning-evidence').hidden=!Number.isFinite(known);$('conditioning-rows').replaceChildren();
 if(!Number.isFinite(known))return;
 const contract=result.noise_contract;const covariance=contract.known_covariance_lags?'declared stationary covariance ('+contract.known_covariance_lags.length+' lags)':'declared correlation '+contract.known_correlation;$('conditioning-scope').textContent=contract.model+'; '+covariance+'. Variance refers to the original stationary samples.';
 for(const [label,value] of [['Declared covariance and taper',known],['Ignore correlation; retain taper',result.projection_variance_if_correlations_ignored],['Ignore correlation and taper covariance',result.projection_variance_if_covariance_ignored]]){
  const tr=document.createElement('tr');for(const text of [label,value.toPrecision(6),(value/known).toPrecision(5)]){const td=document.createElement('td');td.textContent=text;tr.append(td)}$('conditioning-rows').append(tr);
 }
}
