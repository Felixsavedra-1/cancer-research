// Records the README demo as screencast frames; encode with make_demo_gif.sh.
// Serve the repo on :8766 first. Scenes: hover/click the fold, a guided story, What-if re-rank.
const { chromium } = require('playwright');
const fs = require('fs');

const BASE = process.env.DEMO_URL || 'http://localhost:8766/cancer-explorer.html';
const OUT_DIR = process.env.OUT_DIR || '/tmp/demo_rec';
const W = 1280;
const H = 720;

(async () => {
  const launchOpts = { headless: true, args: ['--use-gl=angle', '--use-angle=default', '--enable-webgl'] };
  if (process.env.CHROME_PATH) launchOpts.executablePath = process.env.CHROME_PATH;
  const browser = await chromium.launch(launchOpts);
  const context = await browser.newContext({
    viewport: { width: W, height: H },
    deviceScaleFactor: 2,
  });
  const page = await context.newPage();

  // Frames arrive on change only; make_demo_gif.sh resamples them by timestamp.
  const FR = OUT_DIR + '/frames';
  fs.rmSync(OUT_DIR, { recursive: true, force: true });
  fs.mkdirSync(FR, { recursive: true });
  const frames = [];
  const cdp = await context.newCDPSession(page);
  cdp.on('Page.screencastFrame', async ({ data, metadata, sessionId }) => {
    const file = `f_${String(frames.length).padStart(5, '0')}.jpg`;
    fs.writeFileSync(FR + '/' + file, Buffer.from(data, 'base64'));
    frames.push({ file, t: metadata.timestamp });
    try { await cdp.send('Page.screencastFrameAck', { sessionId }); } catch (e) {}
  });
  const now = () => Date.now() / 1000;

  // Headless captures have no pointer, so draw one.
  await page.addInitScript(() => {
    addEventListener('DOMContentLoaded', () => {
      const c = document.createElement('div');
      c.id = '__cursor';
      c.innerHTML = '<svg width="22" height="22" viewBox="0 0 22 22"><path d="M3 2 L3 18 L7.5 13.8 L10.6 20.2 L13.4 18.9 L10.4 12.6 L16.4 12.6 Z" fill="#f4efe6" stroke="#111" stroke-width="1.3" stroke-linejoin="round"/></svg>';
      Object.assign(c.style, { position: 'fixed', left: '0', top: '0', zIndex: 2147483647, pointerEvents: 'none',
        transform: 'translate(-100px,-100px)', filter: 'drop-shadow(0 1px 2px rgba(0,0,0,.6))' });
      document.body.appendChild(c);
      addEventListener('mousemove', (e) => { c.style.transform = `translate(${e.clientX - 3}px,${e.clientY - 2}px)`; }, true);
    });
  });

  let cx = W * 0.62, cy = H * 0.55;
  const move = async (x, y, ms = 700) => {
    const steps = Math.max(8, Math.round(ms / 16));
    const x0 = cx, y0 = cy;
    for (let i = 1; i <= steps; i++) {
      const t = i / steps, e = 0.5 - 0.5 * Math.cos(Math.PI * t);
      await page.mouse.move(x0 + (x - x0) * e, y0 + (y - y0) * e);
      await page.waitForTimeout(ms / steps);
    }
    cx = x; cy = y;
  };
  const centre = async (sel) => {
    const b = await page.locator(sel).first().boundingBox();
    return { x: b.x + b.width / 2, y: b.y + b.height / 2 };
  };
  const clickAt = async (sel, ms = 650) => {
    const p = await centre(sel);
    await move(p.x, p.y, ms);
    await page.waitForTimeout(160);
    await page.mouse.click(p.x, p.y);
  };
  const scrollTo = (top, duration = 1100) => page.evaluate(({ top, duration }) => new Promise((res) => {
    const y0 = scrollY, t0 = performance.now();
    const f = (now) => {
      const t = Math.min(1, (now - t0) / duration), e = 0.5 - 0.5 * Math.cos(Math.PI * t);
      scrollTo(0, y0 + (top - y0) * e);
      t < 1 ? requestAnimationFrame(f) : res();
    };
    requestAnimationFrame(f);
  }), { top, duration });

  // ?tour=0 hides the first-visit tour pill.
  await page.goto(BASE + '?tour=0', { waitUntil: 'load', timeout: 60000 });
  await page.waitForFunction(() => typeof loadedGene !== 'undefined' && loadedGene === 'TP53' && window.viewer
    && document.querySelectorAll('.tgt-item').length > 3, null, { timeout: 60000 });
  await page.evaluate(() => { document.documentElement.style.scrollBehavior = 'auto'; scrollTo(0, 0); });
  await page.mouse.move(cx, cy);
  await page.waitForTimeout(1500); // let the entrance animations finish

  await cdp.send('Page.startScreencast', { format: 'jpeg', quality: 92, maxWidth: W * 2, maxHeight: H * 2, everyNthFrame: 1 });
  await page.waitForTimeout(300);
  const start = now();
  await page.waitForTimeout(900); // opening hold

  // 1. Hover and click the fold near R273.
  const pt = await page.evaluate(() => {
    const a = viewer.selectedAtoms({ resi: 273, atom: 'CA' })[0];
    const s = viewer.modelToScreen({ x: a.x, y: a.y, z: a.z });
    return { x: s.x - scrollX, y: s.y - scrollY };
  });
  let hit = null;
  for (const [dx, dy] of [[0, 0], [2, 0], [-2, 0], [0, 2], [0, -2], [4, 0], [-4, 0], [0, 4], [0, -4], [3, 3], [-3, -3]]) {
    await move(pt.x + dx, pt.y + dy, hit === null && dx === 0 && dy === 0 ? 900 : 60);
    await page.waitForTimeout(380);
    if (await page.evaluate(() => getComputedStyle(document.getElementById('tip')).opacity === '1')) { hit = true; break; }
  }
  await page.waitForTimeout(1000);
  await page.mouse.click(cx, cy);
  await page.waitForTimeout(1100);

  // 2. Stories chooser -> "How to read Vela".
  await clickAt('#storiesBtn', 700);
  await page.waitForTimeout(1300);
  await clickAt('#storyList [data-story="how-to-read"]', 700);
  await page.waitForTimeout(2000);
  for (const hold of [1500, 1900, 2200, 2400]) {
    await clickAt('#storyNext', 350);
    await page.waitForTimeout(hold);
  }
  await clickAt('#storyX', 600);
  await page.waitForTimeout(600);

  // 3. Ranked list + spotlight + "What if?" weights.
  const wi = await page.evaluate(() => document.getElementById('whatIf').getBoundingClientRect().top + scrollY);
  await scrollTo(wi - 470, 1000);
  await page.waitForTimeout(250);
  await clickAt('#whatIf > summary', 600);
  await page.waitForTimeout(450);
  const after = await page.evaluate(() => document.getElementById('whatIf').getBoundingClientRect().bottom + scrollY);
  await scrollTo(Math.max(0, after - H + 24), 600);
  await page.waitForTimeout(250);

  // Drag the pathogenicity slider to 100% with the cursor; the list re-ranks live.
  const slider = page.locator('#whatIf input[data-axis="pathogenicity"]');
  const sb = await slider.boundingBox();
  const v0 = Number(await slider.inputValue());
  const xAt = (v) => sb.x + 8 + (sb.width - 16) * (v / 100);
  await move(xAt(v0), sb.y + sb.height / 2, 700);
  await page.mouse.down();
  for (let v = v0; v <= 100; v += 2) {
    await page.mouse.move(xAt(v), sb.y + sb.height / 2);
    await page.waitForTimeout(34);
  }
  await page.mouse.up();
  cx = xAt(100);
  await page.waitForTimeout(2200);
  await clickAt('#wiReset', 600);
  await page.waitForTimeout(1500);

  const end = now();
  await cdp.send('Page.stopScreencast');
  fs.writeFileSync(OUT_DIR + '/frames.json', JSON.stringify({ start, end, frames }));
  console.log(`${frames.length} frames, ${(end - start).toFixed(1)}s` + (hit ? '' : ' (warning: hover tip not found)'));
  await browser.close();
})().catch((e) => {
  console.error(e);
  process.exit(1);
});
