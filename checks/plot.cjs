// Optional local UI check. No server, no account, no external requests.
const {chromium} = require('playwright');
const assert = require('node:assert/strict');
const {pathToFileURL} = require('node:url');
const path = require('node:path');
const fs = require('node:fs');
const {execFileSync} = require('node:child_process');
const html = path.join(__dirname,'..','profile.html');
const url = pathToFileURL(html).href;
const capture = process.argv[2];
const python = process.env.PYTHON || 'python3';
(async()=>{
 const browser = await chromium.launch({headless:true,
   ...(process.env.CHROME_BIN ? {executablePath:process.env.CHROME_BIN} : {})});
 try {
  const context=await browser.newContext({offline:true,viewport:{width:1140,height:1040}});
  const page=await context.newPage(), issues=[];
  page.on('pageerror',err=>issues.push(err.message));
  page.on('request',req=>{if(req.url()!==url) issues.push(req.url())});
  await page.goto(url);
  assert.deepEqual(issues,[]);
  const actual=await page.evaluate(()=>Array.from({length:1601},(_,i)=>[probabilityAt((i-400)/100,24),probabilityAt((i-400)/100,6)]));
  const values=JSON.parse(execFileSync(python,['-IB','-c',
   'import math,json; print(json.dumps([[math.erfc(math.sqrt(c*2**((400-i)/100)/8))/2 for c in (24,6)]for i in range(1601)]))'],{encoding:'utf8'}));
  let max=0;
  for(let i=0;i<actual.length;i++){
    for(let j=0;j<2;j++){
      max=Math.max(max,Math.abs(actual[i][j]/values[i][j]-1));
      if(i)assert.ok(actual[i][j]>actual[i-1][j]);
    }
    if(i>=200)assert.ok(Math.abs(actual[i][0]-actual[i-200][1])<1e-14);
  }
  assert.ok(max<3e-12, String(max));
  assert.match(await page.locator('#lc').innerText(),/11\.03/);
  if(capture){
    fs.mkdirSync(capture,{recursive:true});
    await page.screenshot({path:path.join(capture,'graph-desktop.png')});
  }
  await page.locator('#more').click();
  assert.equal(await page.locator('#shift').inputValue(),'3');
  await page.locator('#less').click();
  await page.locator('#overlap').click();
  assert.match(await page.locator('#lc').innerText(),/22\.07/);
  await page.locator('[data-d="4"]').click();
  assert.match(await page.locator('#lc').innerText(),/54\.03/);
  await page.locator('#probability').click();
  await page.locator('#shift').press('Home');
  assert.equal(await page.locator('#shift').inputValue(),'-4');
  assert.ok(await page.locator('#less').isDisabled());
  await page.locator('#shift').press('End');
  assert.equal(await page.locator('#shift').inputValue(),'12');
  assert.ok(await page.locator('#more').isDisabled());
  await page.locator('[data-d="3.721"]').click();
  assert.match(await page.locator('#lc').innerText(),/25\.00/);
  assert.equal(await page.locator('#shift').inputValue(),'3.721');
  await page.locator('#overlap').click();
  assert.match(await page.locator('#lc').innerText(),/50\.00/);
  await page.locator('#probability').click();
  assert.equal(await page.locator('#weights').innerText().then(t=>t.replace(/\s/g,'')),'884211');
  assert.match(await page.locator('#reach').innerText(),/16 of 24/);
  await page.locator('#h').press('Home');
  for(let h=0;h<=5;h++){
    assert.equal(await page.locator('#h').inputValue(),String(h));
    assert.equal(await page.locator('#weights .part:not(.fade)').count(),h+1);
    assert.ok((await page.locator('#reach').innerText()).startsWith(String([8,16,20,22,23,24][h])+' of 24'));
    assert.equal(await page.locator('#maxH').innerText(),h===5?'All spans':'h ≤ '+h);
    const colors=await page.locator('#weights .part').evaluateAll(parts=>parts.map(el=>[getComputedStyle(el).color,getComputedStyle(el).backgroundColor]));
    colors.forEach(([fg,bg],i)=>{
      assert.equal(bg==='rgb(226, 234, 237)',i>h);
      assert.equal(fg==='rgb(255, 255, 255)',i<=h);
    });
    if(h<5)await page.locator('#h').press('ArrowRight');
  }
  await page.locator('#h').press('Home');
  await page.locator('#h').press('ArrowRight');
  await page.locator('#shift').press('Home');
  await page.locator('[data-d="2"]').click();
  if(capture)await page.screenshot({path:path.join(capture,'graph-all.png'),fullPage:true});
  for(const width of [768,414,375,320]){
    await page.setViewportSize({width,height:980});
    await page.waitForFunction(()=>Math.abs(document.querySelector('svg').viewBox.baseVal.width-document.querySelector('svg').getBoundingClientRect().width)<1);
    assert.equal(await page.evaluate(()=>document.body.scrollWidth<=innerWidth),true);
    if(width===375 && capture)await page.screenshot({path:path.join(capture,'graph-mobile.png'),fullPage:true});
  }
  assert.deepEqual(issues,[]);
  console.log(JSON.stringify({profile_points:actual.length*2,max_relative_error:max,span_positions:6,widths:5,external_requests:0}));
 }finally{await browser.close();}
})().catch(e=>{console.error(e.message);process.exitCode=1});
