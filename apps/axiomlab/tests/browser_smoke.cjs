/* Optional UI test. Requires Playwright and Chromium, not application dependencies. */
const {chromium}=require('playwright');
const fs=require('fs');
(async()=>{
 const launch={headless:true,args:['--no-sandbox']};
 if(process.env.AXIOMLAB_CHROMIUM_PATH)launch.executablePath=process.env.AXIOMLAB_CHROMIUM_PATH;
 const browser=await chromium.launch(launch);
 const page=await browser.newPage({viewport:{width:1440,height:1150}});
 const errors=[];page.on('pageerror',e=>errors.push(e.message));
 await page.goto(process.env.AXIOMLAB_URL||'http://127.0.0.1:8765');
 await page.locator('#audit-state').filter({hasText:'Consistent'}).waitFor();
 const results=[];
 for(const [preset,status] of [['gw_inspiral','VERIFIED'],['gw_waveform','VERIFIED'],['gw_matched_filter','VERIFIED'],['gw_amplitude','VERIFIED'],['integral','VERIFIED'],['linear','VERIFIED'],['fit','VERIFIED'],['root','VERIFIED'],['reject','REJECTED'],['leak','PROVENANCE_ERROR']]){
  await page.selectOption('#preset',preset);await page.waitForFunction(key=>JSON.parse(document.querySelector('#spec').value).tool===key || !key.startsWith('gw_'),preset);await page.click('#run');
  await page.waitForFunction(()=>!document.querySelector('#run').disabled);
  const actual=await page.locator('#status').innerText();
  if(actual!==status)throw Error(preset+': '+actual+' != '+status);
  results.push({preset,status:actual});
 }
 await page.selectOption('#preset','integral');await page.click('#run');
 await page.waitForFunction(()=>!document.querySelector('#run').disabled);
 await page.click('#replay');await page.waitForFunction(()=>document.querySelector('#feedback').textContent.startsWith('Reproduced.'));
 const dl=page.waitForEvent('download');await page.click('#download');const download=await dl;
 if(!download.suggestedFilename().endsWith('.json'))throw Error('Receipt download failed');
 await page.click('#audit');await page.waitForFunction(()=>document.querySelector('#feedback').textContent.startsWith('Local chain'));
 await page.screenshot({path:'docs/dashboard-desktop.png',fullPage:true});
 await page.setViewportSize({width:390,height:844});
 if(await page.evaluate(()=>document.documentElement.scrollWidth>innerWidth))throw Error('Mobile horizontal overflow');
 await page.screenshot({path:'docs/dashboard-mobile.png',fullPage:true});
 if(errors.length)throw Error(errors.join('\n'));
 fs.writeFileSync('docs/browser-results.json',JSON.stringify({preset_results:results,replay:true,download:true,audit:true,mobile_overflow:false,page_errors:errors},null,2));
 console.log('Browser checks passed: ten presets, replay, download, audit, mobile layout.');
 await browser.close();
})().catch(e=>{console.error(e);process.exit(1)});
