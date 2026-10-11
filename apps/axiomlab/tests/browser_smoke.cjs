/* Optional UI test. Requires Playwright and Chromium, not application dependencies. */
const {chromium}=require('playwright');
const fs=require('fs');
(async()=>{
 const launch={headless:true,args:['--no-sandbox']};
 if(process.env.AXIOMLAB_CHROMIUM_PATH)launch.executablePath=process.env.AXIOMLAB_CHROMIUM_PATH;
 const browser=await chromium.launch(launch);
 const page=await browser.newPage({viewport:{width:1440,height:1150}});
 const errors=[];page.on('pageerror',e=>errors.push(e.message));
 const response=await page.goto(process.env.AXIOMLAB_URL||'http://127.0.0.1:8765');
 const policy=response.headers()['content-security-policy'];
 if(!policy || policy.includes('unsafe-inline'))throw Error('Strict CSP missing');
 await page.locator('#audit-state').filter({hasText:'Consistent'}).waitFor();
 const results=[];
 for(const [preset,status] of [['gw_correlated_conditioning','VERIFIED'],['gw_general_covariance','VERIFIED'],['gw_forecast','VERIFIED'],['gw_correlated_inference','VERIFIED'],['calibration_bound','VERIFIED'],['calibration_reject','REJECTED'],['gw_joint_inference','VERIFIED'],['gw_conditioning','VERIFIED'],['gw_sampler','VERIFIED'],['gw_strain_check','VERIFIED'],['gw_sensitivity','VERIFIED'],['gw_inspiral','VERIFIED'],['gw_waveform','VERIFIED'],['gw_matched_filter','VERIFIED'],['gw_amplitude','VERIFIED'],['integral','VERIFIED'],['linear','VERIFIED'],['fit','VERIFIED'],['root','VERIFIED'],['reject','REJECTED'],['leak','PROVENANCE_ERROR']]){
  await page.selectOption('#preset',preset);await page.waitForFunction(key=>JSON.parse(document.querySelector('#spec').value).tool===({'gw_correlated_conditioning':'gw_conditioning','gw_general_covariance':'gw_conditioning','gw_forecast':'gw_joint_inference','gw_correlated_inference':'gw_joint_inference','calibration_reject':'calibration_bound'}[key]||key) || !(key.startsWith('gw_')||key.startsWith('calibration_')),preset);await page.click('#run');
  await page.waitForFunction(()=>!document.querySelector('#run').disabled);
  const actual=await page.locator('#status').innerText();
  if(actual!==status)throw Error(preset+': '+actual+' != '+status);
  if(preset==='gw_correlated_conditioning'){if(await page.locator('#conditioning-rows tr').count()!==3)throw Error('Conditioning variance rows missing');if(!(await page.locator('#conditioning-scope').innerText()).includes('0.8'))throw Error('Correlation scope missing')}
  if(preset==='gw_general_covariance'){if(await page.locator('#conditioning-rows tr').count()!==3)throw Error('General covariance variance rows missing');if(!(await page.locator('#conditioning-scope').innerText()).includes('64 lags'))throw Error('General covariance scope missing')}
  if(preset==='gw_forecast'){if(await page.locator('#prediction-rows tr').count()!==2)throw Error('Forecast intervals missing');if(!(await page.locator('#prediction-scope').innerText()).includes('one next sample'))throw Error('Forecast scope missing')}
  if(preset==='calibration_bound'){if(await page.locator('#coverage-rows tr').count()!==6)throw Error('Coverage evidence rows missing');if(!(await page.locator('#coverage-summary').innerText()).includes('99.00%'))throw Error('Confidence procedure label missing')}
  if(preset==='calibration_reject'){if((await page.locator('#coverage-rows tr').count())!==1)throw Error('Rejected evidence row missing')}
  if(preset==='gw_sensitivity'){if(await page.locator('#sensitivity-rows tr').count()!==4)throw Error('Sensitivity rows missing');if(!await page.locator('#sensitivity svg').isVisible())throw Error('Sensitivity plot missing')}
  if(preset==='gw_strain_check'){if(!await page.locator('#observation svg').isVisible())throw Error('Strain plot missing');if((await page.locator('#observation polyline').getAttribute('points')).split(' ').length!==512)throw Error('Strain samples missing');if(!(await page.locator('#observation-source').innerText()).includes('matches bundled'))throw Error('Pinned provenance missing')}
  results.push({preset,status:actual});
 }
 await page.selectOption('#preset','integral');await page.click('#run');
 await page.waitForFunction(()=>!document.querySelector('#run').disabled);
 await page.click('#replay');await page.waitForFunction(()=>document.querySelector('#feedback').textContent.startsWith('Reproduced.'));
 const dl=page.waitForEvent('download');await page.click('#download');const download=await dl;
 if(!download.suggestedFilename().endsWith('.json'))throw Error('Receipt download failed');
 await page.click('#audit');await page.waitForFunction(()=>document.querySelector('#feedback').textContent.startsWith('Local chain'));
 await page.fill('#spec','{"tool":"root_bracket","tool":"integrate_polynomial"}');await page.click('#run');
 await page.waitForFunction(()=>document.querySelector('#error').textContent.includes('Duplicate JSON key'));
 await page.setInputFiles('#request-file','examples/gw_strain_check.json');
 await page.waitForFunction(()=>JSON.parse(document.querySelector('#spec').value).tool==='gw_strain_check');await page.click('#run');
 await page.waitForFunction(()=>!document.querySelector('#run').disabled);
 if(await page.locator('#status').innerText()!=='VERIFIED')throw Error('Loaded JSON request failed');
 await page.click('#replay');await page.waitForFunction(()=>document.querySelector('#feedback').textContent.startsWith('Reproduced.'));
 await page.screenshot({path:'docs/dashboard-desktop.png',fullPage:true});
 await page.setViewportSize({width:390,height:844});
 if(await page.evaluate(()=>document.documentElement.scrollWidth>innerWidth))throw Error('Mobile horizontal overflow');
 await page.screenshot({path:'docs/dashboard-mobile.png',fullPage:true});
 const blocked=await page.evaluate(()=>new Promise(resolve=>{document.addEventListener('securitypolicyviolation',()=>resolve(window.axiomInjected===undefined),{once:true});const script=document.createElement('script');script.textContent='window.axiomInjected=true';document.body.append(script);setTimeout(()=>resolve(false),2000)}));
 if(!blocked)throw Error('Inline script injection was not blocked');
 if(errors.length)throw Error(errors.join('\n'));
 fs.writeFileSync('docs/browser-results.json',JSON.stringify({preset_results:results,replay:true,download:true,audit:true,duplicate_keys_refused:true,json_file_import:true,public_window_replay:true,csp_blocks_inline_script:true,mobile_overflow:false,page_errors:errors},null,2));
 console.log('Browser checks passed: twenty presets, replay, download, audit, mobile layout.');
 await browser.close();
})().catch(e=>{console.error(e);process.exit(1)});
