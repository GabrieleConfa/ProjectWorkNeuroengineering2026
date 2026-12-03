// Regression test of the viewer's live fibre simulation (headless Chrome through CDP; needs Google Chrome, no server).
// Checks: (1) a cathode fires fibres, a different contact fires different ones; (2) anodes on the muscle side block muscle and keep the
// brain side, weak anodes do not block, anodes on the brain side block the brain side; (3) a pulse train gives more APs than one pulse.
// Acts like a user: top panel and the Stimulate button.
// Run: node scripts/test_viewer_live.js     (about 10 min; exit code 1 if a check fails)
const { spawn, execSync } = require('child_process');
const path = require('path');
const CH = '/Applications/Google Chrome.app/Contents/MacOS/Google Chrome';
const url = 'file://' + path.resolve(__dirname, '..', 'viewer', 'index.html');
const port = 9333 + Math.floor(Math.random() * 500), prof = '/tmp/cdp_prof_' + port;
const p = spawn(CH, ['--headless=new', '--use-angle=swiftshader', '--enable-unsafe-swiftshader', `--remote-debugging-port=${port}`, '--user-data-dir=' + prof, 'about:blank'], { stdio: 'ignore' });
const sleep = (ms) => new Promise((r) => setTimeout(r, ms));
const PAGE = `(async()=>{
 // acts like a user: top panel (contact list, pattern table, mode buttons, stimulus options) and the Stimulate button
 const G=(id)=>document.getElementById(id), sleep=(ms)=>new Promise(r=>setTimeout(r,ms));
 const done=async()=>{await sleep(1500);for(let i=0;i<300&&(LIVE.busy||LIVE.pending);i++)await sleep(1000);await sleep(300);};
 const set=(el,v)=>{el.value=v;el.dispatchEvent(new Event('change',{bubbles:true}));};
 const mode=async(m)=>{document.querySelector('button[data-m="'+m+'"]').click();await sleep(800);};
 const single=async(id,I)=>{await mode('single');set(G('selSite'),String(id));await sleep(800);G('inI').value=I;G('inI').dispatchEvent(new Event('input',{bubbles:true}));G('inI').dispatchEvent(new Event('change',{bubbles:true}));await sleep(300);};
 const pattern=async(cur)=>{await mode('pattern');document.querySelectorAll('#patGrid input[data-id]').forEach(i=>{i.value=cur[i.dataset.id]!==undefined?cur[i.dataset.id]:'';});
   const one=document.querySelector('#patGrid input[data-id]');one.dispatchEvent(new Event('change',{bubbles:true}));await sleep(800);};
 const opts=(n,rate,bmode)=>{set(G('liveAn'),n||1);set(G('liveAr'),rate||500);set(G('liveBmode'),bmode||'dc');};
 const stim=async()=>{await sleep(1200);G('btnStim').click();await done();
  const rows=[...document.querySelectorAll('#volleyInfo tr')].map(r=>r.textContent.replace(/\\s+/g,' '));
  const blk=(f)=>{const r=rows.find(t=>t.startsWith('F'+f+'A alone'));if(!r)return null;const m=r.match(/muscle (\\d+)with B (\\d+)blocked (\\d+)%.*brain (\\d+)→(\\d+)/);return m?{mus:+m[1],musB:+m[2],brain:+m[4],brainB:+m[5]}:null};
  const all={};rows.forEach(t=>{const m=t.match(/^F(\\d+)A alone → muscle (\\d+)with B (\\d+)blocked (\\d+)%.*brain (\\d+)→(\\d+)/);if(m)all[m[1]]={mus:+m[2],musB:+m[3],brain:+m[5],brainB:+m[6]};});
  return {all,A:G('liveA').value,B:G('liveB').value,tA:G('liveAt').value,fibres:new Set(VOL.cur.events.f).size,events:VOL.cur.events.f.length,playing:VOL.playing,info:G('stimInfo').textContent.slice(0,160),f7:blk(7)}};
 for(let i=0;i<200&&!LIVE.ready;i++)await sleep(1000);
 await done();
 const R={}, ring=(ids,I)=>Object.fromEntries(ids.map(i=>[i,I])), mus=[31,32,33,34,35,36], bra=[13,14,15,16,17,18];
 opts(1);
 await single(20,70); R.c20=await stim();
 await single(2,70);  R.c2=await stim();
 await single(2,20);  R.c2low=await stim();
 await pattern({20:-70,...ring(mus,30)}); R.weak=await stim();
 await pattern({20:-70,...ring(mus,60)}); R.strong=await stim();
 await pattern({20:-70,...ring(bra,80)}); R.nearAnode=await stim();
 await pattern({25:-100,...ring(bra,80)}); R.brainSide=await stim();
 await single(25,100); R.c25=await stim();
 await pattern({20:-70,...ring(bra,80),...ring(mus,80)}); R.both=await stim();
 await single(2,70); opts(3,500); R.t3=await stim(); opts(1);
 return JSON.stringify(R)})()`;
(async () => {
  let tabs; for (let i = 0; i < 50; i++) { try { tabs = await (await fetch(`http://127.0.0.1:${port}/json`)).json(); if (tabs.length) break; } catch (e) {} await sleep(300); }
  const ws = new WebSocket(tabs.find((t) => t.type === 'page').webSocketDebuggerUrl); await new Promise((r) => (ws.onopen = r));
  let id = 0; const pend = {}; ws.onmessage = (m) => { const d = JSON.parse(m.data); if (d.id && pend[d.id]) pend[d.id](d.result || d.error); };
  const send = (method, params = {}) => new Promise((r) => { const i = ++id; pend[i] = r; ws.send(JSON.stringify({ id: i, method, params })); });
  await send('Runtime.enable'); await send('Page.navigate', { url });
  await sleep(3000);
  const r = await send('Runtime.evaluate', { expression: PAGE, awaitPromise: true, returnByValue: true });
  ws.close(); p.kill(); setTimeout(() => { try { execSync('rm -rf ' + prof); } catch (e) {} }, 1500);
  if (!r.result || !r.result.value) { console.log('FAIL: page error', JSON.stringify(r).slice(0, 400)); process.exit(1); }
  const R = JSON.parse(r.result.value); console.log(JSON.stringify(R));
  const T = [];
  const chk = (name, ok) => { T.push(ok); console.log((ok ? 'PASS ' : 'FAIL ') + name); };
  chk('Stimulate on contact 20 fires fibres and plays them', R.c20.fibres > 0 && R.c20.playing);
  chk('contact 2 fires a different set than contact 20', R.c2.fibres !== R.c20.fibres);
  chk('a lower current (20 uA) fires fewer fibres than 70 uA', R.c2low.fibres < R.c2.fibres);
  chk('weak muscle-side anodes (30 uA) do not block F7 to the muscle', R.weak.f7 && R.weak.f7.musB === R.weak.f7.mus);
  chk('strong muscle-side anodes (60 uA) block F7 to the muscle', R.strong.f7 && R.strong.f7.musB === 0 && R.strong.f7.mus > 0);
  chk('strong muscle-side anodes keep the brain side of F7', R.strong.f7 && R.strong.f7.brainB === R.strong.f7.brain);
  chk('anodes 2 mm from the cathode stop F7 at the source (no AP either way)', R.nearAnode.f7 && R.nearAnode.f7.brainB === 0 && R.nearAnode.f7.musB === 0);
  const one = Object.values(R.brainSide.all).filter((r) => r.brain > 0 && r.mus > 0);
  chk('cathode 25 + brain-side anodes (10.6 mm away): brain side blocked, muscle side kept, in most fascicles that fire',
      one.length > 0 && one.filter((r) => r.brainB === 0 && r.musB >= 0.8 * r.mus).length >= 0.5 * one.length);
  chk('anodes on both sides block both sides of F7', R.both.f7 && R.both.f7.brainB === 0 && R.both.f7.musB === 0);
  chk('a 3-pulse train gives more APs than one pulse', R.t3.events > R.c2.events);
  process.exit(T.every(Boolean) ? 0 : 1);
})();
