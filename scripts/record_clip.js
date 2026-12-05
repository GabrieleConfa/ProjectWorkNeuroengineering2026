// record_clip.js - records a video clip of the viewer for the presentation: one stimulation, played frame by frame in headless
// Chrome, with an optional highlight (the rest of the picture darkened, an ellipse around the point of interest, an arrow and a
// caption). Frames are rendered at fixed nerve times, so the clip does not depend on the speed of the computer.
//
// Run: node scripts/record_clip.js <clip.json> [out.mp4]          (needs Google Chrome and ffmpeg)
// clip.json:
//   { "pattern": {"20": -70, "32": 80},      contact currents in uA (negative = cathode); or "single": [contact, uA]
//     "ret": "split" | "local" | "far",      anode return (default split);  "bmode": "dc" | "khz" (default dc)
//     "showB": true,                          also draw the APs that the anodes fire by themselves (hidden by default)
//     "view": "iso" | "side" | "top" | "stim" | "end",  "zoom": 0.5 (camera moved this fraction towards the target),
//     "centre_z": 4,                          camera target moved to this z [mm] (optional);  "full": true  show the whole nerve length
//     "t": [-0.05, 1.2],                      nerve time shown, ms after the stimulus;  "frames": 150, "fps": 30, "hold": 20 (frames at the end)
//     "size": [1920, 1080], "panel": false,   hide the side panel (default false: hidden)
//     "focus": {"z": 15, "y": 0, "r": [120, 70], "from": "upper-left"},   point to highlight (model mm) and ellipse radii (px)
//     "caption": "text",  "dim": 0.62 }      darkness outside the ellipse
// Output: the mp4 (default results/clips/<clip name>.mp4) and the frames in results/clips/<clip name>/.
const { spawn, execFileSync } = require('child_process');
const fs = require('fs'), path = require('path');
const CH = '/Applications/Google Chrome.app/Contents/MacOS/Google Chrome';
const ROOT = path.join(__dirname, '..');
const spec = JSON.parse(fs.readFileSync(process.argv[2], 'utf8')), name = path.basename(process.argv[2], '.json');
const out = process.argv[3] || path.join(ROOT, 'results', 'clips', name + '.mp4'), frameDir = path.join(path.dirname(out), name);
const [W, H] = spec.size || [1920, 1080];
const sleep = (ms) => new Promise((r) => setTimeout(r, ms));

// highlight drawn in the page: dark layer with an elliptic hole, arrow from a corner to the ellipse, caption
const OVERLAY = (o) => `(() => {
  let el = document.getElementById('clipOverlay'); if (el) el.remove();
  const W = innerWidth, H = innerHeight, o = ${JSON.stringify(o)};
  el = document.createElement('div'); el.id = 'clipOverlay';
  el.style.cssText = 'position:fixed;inset:0;pointer-events:none;z-index:9999';
  let svg = '<svg width="' + W + '" height="' + H + '" xmlns="http://www.w3.org/2000/svg"><defs><mask id="m"><rect width="100%" height="100%" fill="white"/>';
  if (o.cx !== undefined) svg += '<ellipse cx="' + o.cx + '" cy="' + o.cy + '" rx="' + o.rx + '" ry="' + o.ry + '" fill="black"/>';
  svg += '</mask><marker id="h" markerWidth="10" markerHeight="10" refX="6" refY="5" orient="auto"><path d="M0,0 L10,5 L0,10 z" fill="#ffd166"/></marker></defs>';
  svg += '<rect width="100%" height="100%" fill="rgba(0,0,0,' + o.dim + ')" mask="url(#m)"/>';
  if (o.cx !== undefined) {
    svg += '<ellipse cx="' + o.cx + '" cy="' + o.cy + '" rx="' + o.rx + '" ry="' + o.ry + '" fill="none" stroke="#ffd166" stroke-width="3" stroke-dasharray="10 6"/>';
    const [fx, fy] = o.from, dx = o.cx - fx, dy = o.cy - fy, L = Math.hypot(dx, dy), k = 1 - (Math.hypot(o.rx * dx / L, o.ry * dy / L) + 14) / L;
    svg += '<line x1="' + fx + '" y1="' + fy + '" x2="' + (fx + dx * k) + '" y2="' + (fy + dy * k) + '" stroke="#ffd166" stroke-width="5" marker-end="url(#h)"/>';
  }
  svg += '</svg>';
  el.innerHTML = svg + (o.caption ? '<div style="position:absolute;left:50%;bottom:38px;transform:translateX(-50%);max-width:70%;font:600 26px/1.3 -apple-system,Helvetica,Arial;color:#fff;background:rgba(10,14,22,0.82);padding:10px 22px;border-radius:10px;border:1px solid #ffd166;text-align:center">' + o.caption + '</div>' : '');
  document.body.appendChild(el);
})()`;

(async () => {
  fs.mkdirSync(frameDir, { recursive: true });
  for (const f of fs.readdirSync(frameDir)) if (/^f\d+\.png$/.test(f)) fs.unlinkSync(path.join(frameDir, f));
  const port = 9600 + Math.floor(Math.random() * 300), prof = path.join(require('os').tmpdir(), 'clip_prof_' + port);
  // WebGL on the Mac GPU (Metal); CLIP_GL=swiftshader renders on the CPU instead (slow, and it has stalled on long clips)
  const gl = process.env.CLIP_GL === 'swiftshader' ? ['--use-angle=swiftshader', '--enable-unsafe-swiftshader'] : ['--use-angle=metal'];
  const chrome = spawn(CH, ['--headless=new', ...gl, `--window-size=${W},${H}`,
    `--remote-debugging-port=${port}`, '--user-data-dir=' + prof, 'about:blank'], { stdio: 'ignore' });
  let tabs; for (let i = 0; i < 60; i++) { try { tabs = await (await fetch(`http://127.0.0.1:${port}/json`)).json(); if (tabs.length) break; } catch (e) {} await sleep(300); }
  const ws = new WebSocket(tabs.find((t) => t.type === 'page').webSocketDebuggerUrl); await new Promise((r) => (ws.onopen = r));
  let id = 0; const pend = {};
  ws.onmessage = (m) => { const d = JSON.parse(m.data); if (d.id && pend[d.id]) { const f = pend[d.id]; delete pend[d.id]; f(d.result || d.error); } };
  // every call gets 2 min (the live simulation is polled, not awaited): a headless Chrome that stops answering ends the run with an error
  const send = (method, params = {}) => new Promise((r, rej) => { const i = ++id; pend[i] = r; ws.send(JSON.stringify({ id: i, method, params }));
    setTimeout(() => { if (pend[i]) { chrome.kill(); rej(new Error(method + ': no answer from Chrome in 120 s')); } }, 120000); });
  const ev = async (expr) => { const r = await send('Runtime.evaluate', { expression: expr, awaitPromise: true, returnByValue: true }); if (r.exceptionDetails) throw new Error(JSON.stringify(r.exceptionDetails).slice(0, 300)); return r.result.value; };
  await send('Page.enable'); await send('Emulation.setDeviceMetricsOverride', { width: W, height: H, deviceScaleFactor: 1, mobile: false });
  await send('Page.navigate', { url: 'file://' + path.join(ROOT, 'viewer', 'index.html') + '?patient=UA01' + (spec.full ? '&full=1' : '') });
  // LIVE and VOL are top-level `let`s of the page, not properties of window
  for (let i = 0; i < 200; i++) { await sleep(1000); if (await ev(`typeof LIVE !== 'undefined' && !!LIVE.ready && !LIVE.busy`).catch(() => false)) break; }
  await ev(`toggleVolleyPlay(false)`).catch(() => {});      // stop the playback of the start-up volley (software rendering is slow)
  await sleep(1500);
  const busy = async () => { await sleep(1500); for (let i = 0; i < 400; i++) { if (await ev('!(LIVE.busy || LIVE.pending)')) break; await sleep(1000); } await sleep(500); };
  // stimulus
  if (spec.ret) await ev(`(()=>{const e=$('liveRet'); e.value='${spec.ret}'; e.dispatchEvent(new Event('change',{bubbles:true}));})()`);
  if (spec.showB) await ev(`(()=>{const e=$('cbLiveOnset'); e.checked=true; e.dispatchEvent(new Event('change',{bubbles:true}));})()`);
  if (spec.bmode) await ev(`(()=>{const e=$('liveBmode'); e.value='${spec.bmode}'; e.dispatchEvent(new Event('change',{bubbles:true}));})()`);
  if (spec.single) {
    await ev(`(async()=>{document.querySelector('button[data-m="single"]').click(); await new Promise(r=>setTimeout(r,800)); const s=$('selSite'); s.value='${spec.single[0]}'; s.dispatchEvent(new Event('change',{bubbles:true})); await new Promise(r=>setTimeout(r,800)); $('inI').value=${Math.abs(spec.single[1])}; $('inI').dispatchEvent(new Event('input',{bubbles:true})); $('inI').dispatchEvent(new Event('change',{bubbles:true}));})()`);
  } else {
    await ev(`(async()=>{document.querySelector('button[data-m="pattern"]').click(); await new Promise(r=>setTimeout(r,800)); const P=${JSON.stringify(spec.pattern)};
      document.querySelectorAll('#patGrid input[data-id]').forEach(i=>{i.value=P[i.dataset.id]!==undefined?P[i.dataset.id]:'';}); document.querySelector('#patGrid input[data-id]').dispatchEvent(new Event('change',{bubbles:true}));})()`);
  }
  await sleep(1500); await ev(`$('btnStim').click()`); await busy();
  // what the simulation found (printed, to check the caption): fibres fired and, with anodes, the outcome toward each end
  console.log(name, JSON.stringify(await ev(`(()=>{ const t={}; for (const f of Object.values(LIVE.cls||{})) for (const [side,c] of Object.entries(f))
    { t[side]=t[side]||{}; for (const [k,v] of Object.entries(c)) t[side][k]=(t[side][k]||0)+v; }
    return { A: $("liveA").value, B: $("liveB").value, width_us: $("liveAw").value, stride: $("liveStride").value, fired: new Set(VOL.cur.events.f).size, ends: t, perFascicle: LIVE.cls || {} }; })()`)));
  // picture: panel, camera, field map off, playback paused
  await ev(`(()=>{ toggleVolleyPlay(false); if (${!spec.panel}) { $('panel').style.display='none'; window.dispatchEvent(new Event('resize')); }
    if (state.heatOn && ${!spec.field}) { state.heatOn=false; updateAll && updateAll(); } })()`);
  await sleep(600);
  await ev(`(()=>{ fitView('${spec.view || 'iso'}', false);
    ${spec.centre_z !== undefined ? `const d=model.localToWorld(new THREE.Vector3(0,0,${spec.centre_z})).sub(controls.target); controls.target.add(d); camera.position.add(d);` : ''}
    camera.position.lerp(controls.target, ${spec.zoom || 0}); controls.update(); })()`);
  await sleep(600);
  const tA = await ev(`(()=>{ const v=VOL.cur, tA=+$('liveAt').value; return v ? tA : null; })()`);
  // highlight position on the screen
  let ov = { dim: spec.focus ? (spec.dim ?? 0.62) : 0, caption: spec.caption || '' };
  if (spec.focus) {
    const p = await ev(`(()=>{ const v=model.localToWorld(new THREE.Vector3(${spec.focus.x || 0}, ${spec.focus.y || 0}, ${spec.focus.z})).project(camera);
      return [(v.x+1)/2*innerWidth, (1-v.y)/2*innerHeight]; })()`);
    const [rx, ry] = spec.focus.r || [140, 80], fr = spec.focus.from || 'upper-left';
    const from = { 'upper-left': [p[0] - 2.6 * rx, p[1] - 2.6 * ry], 'upper-right': [p[0] + 2.6 * rx, p[1] - 2.6 * ry],
      'lower-left': [p[0] - 2.6 * rx, p[1] + 2.6 * ry], 'lower-right': [p[0] + 2.6 * rx, p[1] + 2.6 * ry] }[fr];
    ov = Object.assign(ov, { cx: p[0], cy: p[1], rx, ry, from });
  }
  if (ov.dim || ov.caption) await ev(OVERLAY(ov));
  // frames
  const [t0, t1] = spec.t || [-0.05, 1.2], n = spec.frames || 150, hold = spec.hold ?? 20;
  for (let k = 0; k < n + hold; k++) {
    const t = tA + t0 + (t1 - t0) * Math.min(k, n - 1) / (n - 1);
    await ev(`VOL.t=${t}; drawVolleyFrame();`); await sleep(60);
    const r = await send('Page.captureScreenshot', { format: 'png' });
    fs.writeFileSync(path.join(frameDir, `f${String(k).padStart(4, '0')}.png`), Buffer.from(r.data, 'base64'));
  }
  ws.close(); chrome.kill();
  execFileSync('ffmpeg', ['-y', '-loglevel', 'error', '-framerate', String(spec.fps || 30), '-i', path.join(frameDir, 'f%04d.png'),
    '-c:v', 'libx264', '-pix_fmt', 'yuv420p', '-crf', '18', out]);
  console.log('written', out);
  await sleep(1000); fs.rmSync(prof, { recursive: true, force: true });
  process.exit(0);
})().catch((e) => { console.error(e); process.exit(1); });
