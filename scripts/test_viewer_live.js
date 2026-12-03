// Regression test of the viewer's live fibre simulation (headless Chrome through CDP; needs Google Chrome, no server).
// Checks: (1) a cathode fires fibres, a different contact fires different ones; (2) anodes on the muscle side block muscle and keep the
// brain side, weak anodes do not block, anodes on the brain side block the brain side; (3) a pulse train gives more APs than one pulse.
// Run: node scripts/test_viewer_live.js     (about 5 min; exit code 1 if a check fails)
const { spawn, execSync } = require('child_process');
const path = require('path');
const CH = '/Applications/Google Chrome.app/Contents/MacOS/Google Chrome';
const url = 'file://' + path.resolve(__dirname, '..', 'viewer', 'index.html');
const port = 9333 + Math.floor(Math.random() * 500), prof = '/tmp/cdp_prof_' + port;
const p = spawn(CH, ['--headless=new', '--use-angle=swiftshader', '--enable-unsafe-swiftshader', `--remote-debugging-port=${port}`, '--user-data-dir=' + prof, 'about:blank'], { stdio: 'ignore' });
const sleep = (ms) => new Promise((r) => setTimeout(r, ms));
const PAGE = `(async()=>{
 const w=async()=>{await new Promise(r=>setTimeout(r,1500));for(let i=0;i<150&&LIVE.busy;i++)await new Promise(r=>setTimeout(r,1000));};
 const G=(id)=>document.getElementById(id);
 await selectSite(20);await w();
 const run=async(A,B,n,tA)=>{G('liveA').value=A;G('liveB').value=B;G('liveAn').value=n||1;G('liveAr').value=500;G('liveAt').value=tA||'1.2';G('liveBmode').value='dc';G('liveBt').value='0.2';G('liveBr').value='0.3';G('liveBd').value='2';await runLive();await w();
  const rows=[...document.querySelectorAll('#volleyInfo tr')].map(r=>r.textContent.replace(/\\s+/g,' '));
  const blk=(f)=>{const r=rows.find(t=>t.startsWith('F'+f+'A alone'));if(!r)return null;const m=r.match(/muscle (\\d+)with B (\\d+)blocked (\\d+)%.*brain (\\d+)→(\\d+)/);return m?{mus:+m[1],musB:+m[2],brain:+m[4],brainB:+m[5]}:null};
  return {fibres:new Set(VOL.cur.events.f).size,events:VOL.cur.events.f.length,f2:blk(2),f7:blk(7)}};
 const R={};
 R.c20=await run('20:-70','');R.c2=await run('2:-70','');
 const ring=(ids,I)=>ids.map(i=>i+':'+I).join(',');
 const mus=[31,32,33,34,35,36],bra=[13,14,15,16,17,18];
 R.weak=await run('20:-70',ring(mus,30),1,'1.8');R.strong=await run('20:-70',ring(mus,60),1,'1.8');R.brainSide=await run('20:-70',ring(bra,80),1,'1.8');
 R.t1=await run('2:-70','');R.t3=await run('2:-70','',3);
 return JSON.stringify(R)})()`;
(async () => {
  let tabs; for (let i = 0; i < 50; i++) { try { tabs = await (await fetch(`http://127.0.0.1:${port}/json`)).json(); if (tabs.length) break; } catch (e) {} await sleep(300); }
  const ws = new WebSocket(tabs.find((t) => t.type === 'page').webSocketDebuggerUrl); await new Promise((r) => (ws.onopen = r));
  let id = 0; const pend = {}; ws.onmessage = (m) => { const d = JSON.parse(m.data); if (d.id && pend[d.id]) pend[d.id](d.result || d.error); };
  const send = (method, params = {}) => new Promise((r) => { const i = ++id; pend[i] = r; ws.send(JSON.stringify({ id: i, method, params })); });
  await send('Runtime.enable'); await send('Page.navigate', { url });
  for (let t = 0; t < 200; t++) { await sleep(1000); const r = await send('Runtime.evaluate', { expression: "typeof LIVE!=='undefined'&&LIVE.ready===true", returnByValue: true }); if (r.result && r.result.value) break; }
  const r = await send('Runtime.evaluate', { expression: PAGE, awaitPromise: true, returnByValue: true });
  ws.close(); p.kill(); setTimeout(() => { try { execSync('rm -rf ' + prof); } catch (e) {} }, 1500);
  if (!r.result || !r.result.value) { console.log('FAIL: page error', JSON.stringify(r).slice(0, 400)); process.exit(1); }
  const R = JSON.parse(r.result.value); console.log(JSON.stringify(R));
  const T = [];
  const chk = (name, ok) => { T.push(ok); console.log((ok ? 'PASS ' : 'FAIL ') + name); };
  chk('contact 20 fires fibres', R.c20.fibres > 0);
  chk('contact 2 and 20 fire different numbers of fibres', R.c2.fibres !== R.c20.fibres);
  chk('weak muscle-side anodes (30 uA) do not block F7 to the muscle', R.weak.f7 && R.weak.f7.musB === R.weak.f7.mus);
  chk('strong muscle-side anodes (60 uA) block F7 to the muscle', R.strong.f7 && R.strong.f7.musB === 0 && R.strong.f7.mus > 0);
  chk('strong muscle-side anodes keep the brain side of F7', R.strong.f7 && R.strong.f7.brainB === R.strong.f7.brain);
  chk('brain-side anodes block the brain side of F7', R.brainSide.f7 && R.brainSide.f7.brainB === 0 && R.brainSide.f7.brain > 0);
  chk('a 3-pulse train gives more events than one pulse', R.t3.events > R.t1.events);
  process.exit(T.every(Boolean) ? 0 : 1);
})();
