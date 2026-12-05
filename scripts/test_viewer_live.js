// Regression test of the viewer's live fibre simulation (headless Chrome through CDP; needs Google Chrome, no server).
// Checks: (1) a cathode fires fibres, a different contact fires different ones; (2) anodes on the muscle side block muscle and keep the
// brain side, weak anodes do not block, anodes on the brain side block the brain side; (3) a pulse train gives more APs than one pulse.
// Also: returns and their warnings, axon estimate, the AP drawing stays inside the fascicles, current streaks, train rate (10 x 500 Hz),
// slow processes (K+ accumulation), camera views and the equations window.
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
  const all=JSON.parse(JSON.stringify(LIVE.cls||{})), fas=JSON.parse(JSON.stringify(LIVE.fas||{}));
  return {all,fas,A:G('liveA').value,B:G('liveB').value,tA:G('liveAt').value,fibres:new Set(VOL.cur.events.f).size,events:VOL.cur.events.f.length,playing:VOL.playing,info:G('stimInfo').textContent.slice(0,160),retNote:JSON.parse(JSON.stringify(LIVE.retNote||{})),monoWarn:/stays? monopolar/.test(G('stimInfo').textContent),axons:Object.values(fascicleAxons()).reduce((a,x)=>a+x.axons,0),axCell:/≈ [\\d,]+ \\/ [\\d,]+ axons/.test(G('stimInfo').textContent),netNote:/Net anodic current of the block/.test(G('stimInfo').textContent),bAlone:(G('stimInfo').textContent.match(/alone fire (\\d+) of (\\d+)/)||[]).slice(1).map(Number),f7:blk(7)}};
 for(let i=0;i<200&&!LIVE.ready;i++)await sleep(1000);
 await done();
 const R={};
 opts(1);
 await single(20,70); R.c20=await stim();
 await single(2,70);  R.c2=await stim();
 await single(2,20);  R.c2low=await stim();
 // anodes with a local return (default): one-sided block of the stimulus APs, as in a tripolar cuff
 await pattern({20:-70,32:20}); R.weak=await stim();
 await pattern({20:-70,32:80}); R.muscleBlock=await stim();
 await pattern({20:-70,14:160}); R.brainBlock=await stim();
 await pattern({20:-70,14:160,32:100}); R.both=await stim();      // with the brain-side anode on, the muscle side needs 100 uA (80 alone)
 // ring of 6 anodes (+40 uA) with the return on the grounded surface and 2 cathodes (-50 uA): the anodes hold fibres depolarised (held depolarised)
 {const ret=G('liveRet');ret.value='far';ret.dispatchEvent(new Event('change',{bubbles:true}));
  await pattern({20:-50,21:-50,31:40,32:40,33:40,34:40,35:40,36:40}); R.held=await stim();
  ret.value='split';ret.dispatchEvent(new Event('change',{bubbles:true}));}
 await pattern({20:-70,26:80,32:80}); R.twoOnLead=await stim();
 await pattern(Object.fromEntries([...Array(24)].map((_,i)=>[i+1,-15]))); R.all24=await stim();
 await single(2,70); opts(3,500); R.t3=await stim(); opts(1);
 // train rate and slow processes: 10 pulses at 500 Hz on contact 14 (-120 uA), without and with the slow processes
 {const boxes=()=>[...document.querySelectorAll('#stimInfo .safety')].map(e=>e.textContent);
  const slow=(on)=>{G('liveSlow').checked=on;G('liveSlow').dispatchEvent(new Event('change',{bubbles:true}));};
  await single(14,120); opts(10,500); R.tr=await stim(); R.tr.box=boxes().find(t=>/^Train/.test(t))||'';
  slow(true); R.trS=await stim(); R.trS.box=boxes().find(t=>/^Train/.test(t))||''; R.trS.slow=boxes().find(t=>/^Slow processes/.test(t))||''; slow(false); opts(1);}
 // ring on the last station (no room behind it): the returns must not go between the stimulus and the ring
 await pattern({21:-40,23:-50,1:50,2:50,3:50,4:50,5:50,6:50}); R.endRing=await stim();
 // whole nerve: stimulus on every contact of the muscle-side stations, ring of 6 anodes at -8.3 mm (returns behind, at -10.3 mm)
 await pattern(Object.assign(Object.fromEntries([...Array(24)].map((_,i)=>[i+25,-15])),{7:320,8:320,9:320,10:320,11:320,12:320})); R.ringBlock=await stim();
 // pulse drawing ('ap' style): the drawn AP shape must stay inside the fascicle of its fibre at every time of the run
 {const inPoly=(o,x,y)=>{let c=false;for(let i=0,j=o.length-1;i<o.length;j=i++){const [xi,yi]=o[i],[xj,yj]=o[j];if((yi>y)!==(yj>y)&&x<(xj-xi)*(y-yi)/(yj-yi)+xi)c=!c}return c};
  const v=VOL.cur,W=VOL.wave;let outside=0,checked=0,moved=0;
  if(W&&VOL.style==='ap'){for(let q=0;q<40;q++){VOL.t=v.tStart+(v.tEnd-v.tStart)*q/39;drawVolleyFrame();
    W.fibres.forEach((f,a)=>{const o=M.fascicles[v.fibres.fascicle[f]-1].outline;for(let j=0;j<W.nS;j+=3){const k=3*(a*W.nS+j),x=W.pos.array[k],y=W.pos.array[k+1];checked++;if(Math.hypot(x-v.fibres.x[f],y-v.fibres.y[f])>1e-6)moved++;if(!inPoly(o,x,y))outside++}})}}
  R.apDraw={style:VOL.style,checked,moved,outside};}
 // the live chart can be dragged and put back; the style list has only the AP spike and the dots
 {const ch=document.getElementById('volleyChart'),b0=ch.getBoundingClientRect(),pe=(t,x,y)=>ch.dispatchEvent(new PointerEvent(t,{clientX:x,clientY:y,pointerId:1,button:0,bubbles:true}));
  pe('pointerdown',b0.left+50,b0.top+50);pe('pointermove',b0.left+300,b0.top-200);pe('pointerup',b0.left+300,b0.top-200);const b1=ch.getBoundingClientRect();
  R.ui={styles:[...G('selVStyle').options].map(o=>o.value),dx:Math.round(b1.left-b0.left),dy:Math.round(b1.top-b0.top),moved:!!ch.dataset.moved};
  ch.dispatchEvent(new MouseEvent('dblclick',{bubbles:true}));R.ui.reset=!ch.dataset.moved;}
 // camera views and the equations window
 {const ok=[];let cutEnd='',cutIso='';for(const v of ['iso','side','top','end','stim']){fitView(v,false);ok.push([camera.position.x,camera.position.y,camera.position.z].every(Number.isFinite));if(v==='end')cutEnd=state.cut;}
  fitView('iso',false);cutIso=state.cut;toggleEq(true);R.views={ok:ok.every(Boolean),cutEnd,cutIso,eq:/model_equations\.pdf/.test(G('eqFrame').src)&&!G('eqBox').hidden};toggleEq(false);}
 await sleep(4000); R.streaks=JSON.parse(JSON.stringify(LIVE.streaks||null)); R.streakObj=!!STREAK.obj;
 return JSON.stringify(R)})()`;
(async () => {
  let tabs; for (let i = 0; i < 50; i++) { try { tabs = await (await fetch(`http://127.0.0.1:${port}/json`)).json(); if (tabs.length) break; } catch (e) {} await sleep(300); }
  const ws = new WebSocket(tabs.find((t) => t.type === 'page').webSocketDebuggerUrl); await new Promise((r) => (ws.onopen = r));
  let id = 0; const pend = {}; ws.onmessage = (m) => { const d = JSON.parse(m.data); if (d.id && pend[d.id]) pend[d.id](d.result || d.error); };
  const send = (method, params = {}) => new Promise((r) => { const i = ++id; pend[i] = r; ws.send(JSON.stringify({ id: i, method, params })); });
  await send('Runtime.enable'); await send('Page.navigate', { url });
  await sleep(3000);
  const r = await send('Runtime.evaluate', { expression: PAGE, awaitPromise: true, returnByValue: true });
  ws.close(); p.kill(); await sleep(1500); try { execSync('rm -rf ' + prof); } catch (e) {}   // the Chrome profile (~150 MB) is removed before any exit
  if (!r.result || !r.result.value) { console.log('FAIL: page error', JSON.stringify(r).slice(0, 400)); process.exit(1); }
  const R = JSON.parse(r.result.value); console.log(JSON.stringify(R));
  const T = [];
  const chk = (name, ok) => { T.push(ok); console.log((ok ? 'PASS ' : 'FAIL ') + name); };
  const f7 = (r) => r.all[7] || {};
  chk('Stimulate on contact 20 fires fibres and plays them', R.c20.fibres > 0 && R.c20.playing);
  chk('one contact: the APs of F7 run both ways (brain and muscle ends reached)', R.c20.fas[7] && R.c20.fas[7].brain > 0 && R.c20.fas[7].muscle > 0);
  chk('contact 2 fires a different set than contact 20', R.c2.fibres !== R.c20.fibres);
  chk('a lower current (20 uA) fires fewer fibres than 70 uA', R.c2low.fibres < R.c2.fibres);
  // a weak anode (20 uA) blocks no F7 line toward either end (with the split return its own return no longer re-fires the fibre, so some lines
  // are now fired by the anode instead of passing: what matters is that nothing is blocked)
  chk('weak anode (20 uA, split return) does not block F7 toward either end', f7(R.weak).muscle && f7(R.weak).brain && f7(R.weak).muscle.block === 0 && f7(R.weak).brain.block === 0);
  // +80 uA blocks 3 of the 4 simulated F7 lines toward the muscle: the 4th AP crosses the anode zone with peaks below 0 mV and arrives
  // 0.6 ms late, which counts as a pass since 2026-12-04 (before, the 1.2 ms window called it blocked); the brain side is untouched
  chk('anode +80 uA at +6.3 mm (split return) blocks F7 toward the muscle (4/4 lines), brain side passes', f7(R.muscleBlock).muscle && f7(R.muscleBlock).muscle.block === f7(R.muscleBlock).muscle.n && f7(R.muscleBlock).brain.pass === f7(R.muscleBlock).brain.n);
  chk('... and lets F7 through toward the brain', f7(R.muscleBlock).brain && f7(R.muscleBlock).brain.pass === f7(R.muscleBlock).brain.n);
  chk('anode +160 uA at -6.3 mm (split return) blocks F7 toward the brain (antidromic side)', f7(R.brainBlock).brain && f7(R.brainBlock).brain.pass === 0);
  chk('... and lets F7 through toward the muscle', f7(R.brainBlock).muscle && f7(R.brainBlock).muscle.pass === f7(R.brainBlock).muscle.n);
  chk('anodes on both sides (-6.3 mm +160, +6.3 mm +100 uA) stop F7 both ways', f7(R.both).muscle && f7(R.both).muscle.pass === 0 && f7(R.both).brain.pass === 0);
  chk('default anode return is split: anode AS32 +80 uA returns -40 uA on AS38 and AS44 (net 0)', /32:80/.test(R.muscleBlock.B) && /38:-40/.test(R.muscleBlock.B) && /44:-40/.test(R.muscleBlock.B));
  chk('two anodes on the same lead keep both anodes (returns beyond them)', /26:80/.test(R.twoOnLead.B) && /32:80/.test(R.twoOnLead.B));
  chk('24 contacts at once (all cathodes, -15 uA): every fascicle fires', Object.values(R.all24.fas).every((x) => x.fired > 0));
  chk('a 3-pulse train gives more APs than one pulse', R.t3.events > R.c2.events);
  const pct = (t) => { const m = /carry on average (\d+) %/.exec(t || ''); return m ? +m[1] : -1; };
  const kpk = (t) => { const m = /peak K⁺ around the node ([\d.]+) mM/.exec(t || ''); return m ? +m[1] : -1; };
  console.log('train 10 x 500 Hz:', R.tr.box, '| with slow processes:', R.trS.box, R.trS.slow);
  chk('train 10 x 500 Hz (MRG alone): reported in the panel, the fibres carry >= 90 % of the pulses', /Train 10 × 500 Hz/.test(R.tr.box) && pct(R.tr.box) >= 90);
  // at 500 Hz the accumulated K+ makes the AP smaller (peak from +29 to about -5 mV at the muscle end), it does not stop it
  chk('slow processes on: K+ accumulates around the nodes (> 5 mM); at 500 Hz the fibres still carry >= 90 % of the pulses', kpk(R.trS.slow) > 5 && pct(R.trS.box) >= 90);
  chk('ring on the last station: no return put between the stimulus and the ring, panel warns', !/(^|,)(7|8|9|10|11|12):/.test(R.endRing.B) && (R.endRing.retNote.mono || []).length === 6 && R.endRing.monoWarn);
  chk('anodes that fire fibres on their own (ring without returns) are reported with a count, not hidden', R.endRing.bAlone.length === 2 && R.endRing.bAlone[0] > 50);
  chk('axons per fascicle: shared by area, total = 20 228 (literature), shown next to the fibre count', Math.abs(R.endRing.axons - 20228) <= 10 && R.endRing.axCell);
  chk('AP shape animation (default style): the pulse moves the fibre lines and never leaves their fascicle', R.apDraw.style === 'ap' && R.apDraw.moved > 1000 && R.apDraw.outside === 0);
  const heldN=(r)=>Object.values(r.all).reduce((a,x)=>a+['muscle','brain'].reduce((b,d)=>b+(x[d]?x[d].held||0:0),0),0);
  chk('anode ring +40 uA (grounded return) + 2 cathodes: some fibres are reported as held depolarised (not just silent)', heldN(R.held)>0, 'held '+heldN(R.held));
  chk('net anodic current: reported for the grounded ring (+240 uA leaves through the cuff openings), not for the split return (net 0)', R.held.netNote && !R.muscleBlock.netNote);
  chk('chart: drag moves it, double-click puts it back; styles are AP spike, string and dots', R.ui.moved&&Math.abs(R.ui.dx-250)<8&&Math.abs(R.ui.dy+200)<8&&R.ui.reset&&R.ui.styles.join()==='ap,string,dots', JSON.stringify(R.ui));
  console.log('streaks (ring 320 uA, returns):', JSON.stringify(R.streaks));
  chk('current streaks outside the fascicles are built from the FEM field for the last stimulus (ring at 320 uA drives current out)', R.streaks && R.streaks.drawn > 0 && R.streakObj);
  const brain = Object.values(R.ringBlock.all).reduce((a, x) => { a.n += x.brain.n; a.block += x.brain.block; a.pass += x.brain.pass; a.late += x.brain.late || 0; return a; }, { n: 0, block: 0, pass: 0, late: 0 });
  console.log('ring 7-12 +320 uA, whole nerve toward the brain:', JSON.stringify(brain), 'returns', R.ringBlock.B.split(',').filter((x) => +x.split(':')[0] <= 6).join(' '));
  // since 2026-12-04 arrivals after the 1.2 ms window count (they reach the brain): 21 of 131 fibres arrive 1.3-1.7 ms after the stimulus. Their
  // AP dies under the ring and a new one starts about 12 mm beyond it, where the DC returns hold the membrane near threshold: 'late'. None
  // crosses the ring at the normal latency.
  chk('ring of 6 anodes at -8.3 mm, +320 uA (returns behind): >= 80 % of the whole nerve blocked toward the brain, every other fibre only late (re-excited beyond the ring)', brain.n > 100 && brain.block >= 0.8 * brain.n && brain.pass === brain.late);
  chk('views fit / side / top / section / stimulus: camera valid, section cuts at the stimulus and fit removes the cut; equations window opens the PDF', R.views.ok && R.views.cutEnd === 'transverse' && R.views.cutIso === 'none' && R.views.eq);
  process.exit(T.every(Boolean) ? 0 : 1);
})();
