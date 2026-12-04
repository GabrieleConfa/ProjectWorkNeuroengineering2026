// Prints docs/model_equations.html to docs/model_equations.pdf with headless Chrome (A4, the page's own @page margins).
// The formulas are rendered by KaTeX, loaded from cdn.jsdelivr.net: an internet connection is needed. The script waits until
// KaTeX has run (body[data-math="ok"]) and fails otherwise, so a PDF with raw TeX is never written.
// Run: node scripts/make_equations_pdf.js
const { spawn, execSync } = require('child_process');
const path = require('path'), fs = require('fs');
const CH = '/Applications/Google Chrome.app/Contents/MacOS/Google Chrome';
const src = path.resolve(__dirname, '..', 'docs', 'model_equations.html'), out = src.replace(/\.html$/, '.pdf');
const port = 9850 + Math.floor(Math.random() * 100), prof = '/tmp/cdp_pdf_' + port;
const sleep = (ms) => new Promise((r) => setTimeout(r, ms));
(async () => {
  const p = spawn(CH, ['--headless=new', `--remote-debugging-port=${port}`, '--user-data-dir=' + prof, 'about:blank'], { stdio: 'ignore' });
  let code = 1;
  try {
    let tabs; for (let i = 0; i < 50; i++) { try { tabs = await (await fetch(`http://127.0.0.1:${port}/json`)).json(); if (tabs.length) break; } catch (e) {} await sleep(300); }
    const ws = new WebSocket(tabs.find((t) => t.type === 'page').webSocketDebuggerUrl); await new Promise((r) => (ws.onopen = r));
    let id = 0; const pend = {};
    ws.onmessage = (m) => { const d = JSON.parse(m.data); if (d.id && pend[d.id]) pend[d.id](d.result || d.error); };
    const send = (method, params = {}) => new Promise((r) => { const i = ++id; pend[i] = r; ws.send(JSON.stringify({ id: i, method, params })); });
    await send('Page.enable'); await send('Page.navigate', { url: 'file://' + src });
    let ok = false;
    for (let i = 0; i < 60 && !ok; i++) {
      await sleep(500);
      const r = await send('Runtime.evaluate', { expression: 'document.body && document.body.dataset.math === "ok" && [...document.images].every((im) => im.complete)', returnByValue: true });
      ok = !!(r.result && r.result.value);
    }
    if (!ok) throw new Error('KaTeX did not render (no internet?) or images missing');
    const bad = await send('Runtime.evaluate', { expression: 'document.querySelectorAll(".katex-error").length', returnByValue: true });
    if (bad.result.value) throw new Error(bad.result.value + ' formulas failed to render');
    const pdf = await send('Page.printToPDF', { printBackground: true, preferCSSPageSize: true, displayHeaderFooter: true,
      headerTemplate: '<span></span>',
      footerTemplate: '<div style="font:8px Helvetica,Arial;color:#667;width:100%;text-align:center">Median nerve model: equations and user guide · <span class="pageNumber"></span> / <span class="totalPages"></span></div>' });
    fs.writeFileSync(out, Buffer.from(pdf.data, 'base64'));
    console.log('written', out, (fs.statSync(out).size / 1024).toFixed(0) + ' kB');
    ws.close(); code = 0;
  } catch (e) { console.log('FAILED:', e.message); }
  p.kill(); await sleep(1000); try { execSync('rm -rf ' + prof); } catch (e) {}
  process.exit(code);
})();
