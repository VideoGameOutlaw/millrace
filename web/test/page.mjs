// Browser check of the demo page at 375 px and 1280 px (Canvas 2D only).
// Needs Playwright resolvable from the current directory:
//   node path/to/web/test/page.mjs [screenshot directory]
import { createServer } from 'node:http';
import { readFile } from 'node:fs/promises';
import { createRequire } from 'node:module';
import { dirname, extname, join, normalize } from 'node:path';
import { fileURLToPath } from 'node:url';

const require = createRequire(join(process.cwd(), 'package.json'));
const { chromium } = require('playwright');
const webRoot = join(dirname(fileURLToPath(import.meta.url)), '..');
const shots = process.argv[2];
const types = { '.html': 'text/html', '.js': 'text/javascript', '.css': 'text/css' };

const server = createServer(async (req, res) => {
  const path = normalize(decodeURIComponent(new URL(req.url, 'http://x').pathname));
  const file = join(webRoot, path === '/' || path === '\\' ? 'index.html' : path);
  try {
    if (!file.startsWith(webRoot)) throw new Error('outside');
    const body = await readFile(file);
    res.writeHead(200, { 'content-type': types[extname(file)] ?? 'application/octet-stream' });
    res.end(body);
  } catch {
    res.writeHead(404);
    res.end();
  }
});
await new Promise((resolve) => server.listen(0, '127.0.0.1', resolve));
const url = `http://127.0.0.1:${server.address().port}/`;

let failed = 0;
const check = (ok, what) => {
  console.log(`${ok ? 'ok  ' : 'FAIL'} ${what}`);
  if (!ok) failed++;
};

// Share of canvas pixels that are clearly liquid-coloured.
const litShare = (page) => page.evaluate(() => {
  const c = document.getElementById('tank');
  const data = c.getContext('2d').getImageData(0, 0, c.width, c.height).data;
  let lit = 0;
  for (let k = 0; k < data.length; k += 4) if (data[k + 2] > 150) lit++;
  return lit / (data.length / 4);
});

const browser = await chromium.launch();
for (const [width, height, verdana] of [[375, 800, false], [375, 800, true], [1280, 900, false]]) {
  const tag = `${width}px${verdana ? ' (Verdana)' : ''}`;
  const page = await browser.newPage({ viewport: { width, height } });
  const errors = [];
  page.on('console', (m) => { if (m.type() === 'error') errors.push(m.text()); });
  page.on('pageerror', (e) => errors.push(String(e)));
  await page.goto(url);
  if (verdana) await page.addStyleTag({ content: '* { font-family: Verdana !important; }' });
  await page.waitForFunction(() => window.millrace && window.millrace.frames > 20);

  const overflow = await page.evaluate(() =>
    document.documentElement.scrollWidth - document.documentElement.clientWidth);
  check(overflow <= 0, `${tag}: no sideways overflow (${overflow})`);
  const escaped = await page.evaluate(() => {
    const out = [];
    for (const e of document.querySelectorAll('input, select, button, output')) {
      const a = e.getBoundingClientRect();
      const b = e.closest('fieldset, .field, .buttons').getBoundingClientRect();
      if (a.left < b.left - 0.5 || a.right > b.right + 0.5) out.push(e.id || e.value);
    }
    return out;
  });
  check(escaped.length === 0, `${tag}: controls stay inside their boxes ${escaped.join(',')}`);

  // Every scene draws liquid.
  for (const scene of ['Dam break', 'Dam break with a post', 'Two columns', 'Falling drop']) {
    await page.getByRole('combobox', { name: 'Scene' }).selectOption({ label: scene });
    await page.waitForFunction(() => window.millrace.frames > 5);
    const share = await litShare(page);
    check(share > 0.03, `${tag}: "${scene}" draws liquid (${(100 * share).toFixed(1)}% of pixels)`);
  }
  if (shots) await page.screenshot({ path: join(shots, `page-${width}${verdana ? '-verdana' : ''}.png`), fullPage: true });

  // Method switch.
  await page.getByRole('radio', { name: 'APIC' }).check();
  check(await page.evaluate(() => window.millrace.sim.method) === 2, `${tag}: APIC selected`);
  check(await page.getByRole('slider', { name: 'FLIP share' }).isDisabled(), `${tag}: blend disabled for APIC`);
  await page.getByRole('radio', { name: 'PIC', exact: true }).check();
  check(await page.evaluate(() => window.millrace.sim.method) === 0, `${tag}: PIC selected`);
  await page.getByRole('radio', { name: 'FLIP' }).check();
  check(await page.evaluate(() => window.millrace.sim.method) === 1, `${tag}: FLIP selected`);
  check(await page.getByRole('slider', { name: 'FLIP share' }).isEnabled(), `${tag}: blend enabled for FLIP`);

  // Drag upward through a fresh column: without stirring nothing rises yet.
  const rising = () => page.evaluate(() => {
    const s = window.millrace.sim;
    let m = 0;
    for (let p = 0; p < s.count; p++) m = Math.max(m, s.vy[p]);
    return m;
  });
  await page.getByRole('combobox', { name: 'Scene' }).selectOption({ label: 'Dam break' });
  await page.getByRole('button', { name: 'Reset' }).click();
  await page.waitForFunction(() => window.millrace.frames >= 3);
  const before = await rising();
  await page.getByRole('button', { name: 'Reset' }).click();
  const box = await page.getByRole('img', { name: 'Liquid simulation tank' }).boundingBox();
  const x = box.x + box.width * 0.1;
  await page.mouse.move(x, box.y + box.height * 0.9);
  await page.mouse.down();
  await page.mouse.move(x, box.y + box.height * 0.5, { steps: 6 });
  await page.waitForFunction(() => window.millrace.frames >= 3);
  const after = await rising();
  await page.mouse.up();
  check(before < 0.5 && after > 1.0, `${tag}: drag stirs the liquid (max upward speed ${before.toFixed(2)} -> ${after.toFixed(2)})`);

  // Pause freezes time.
  await page.getByRole('button', { name: 'Pause' }).click();
  const t1 = await page.evaluate(() => window.millrace.sim.time);
  await page.waitForTimeout(200);
  const t2 = await page.evaluate(() => window.millrace.sim.time);
  check(t1 === t2, `${tag}: pause stops the clock`);
  await page.getByRole('button', { name: 'Resume' }).click();
  await page.waitForFunction((t) => window.millrace.sim.time > t, t2);
  check(errors.length === 0, `${tag}: no console errors ${errors.join(' | ')}`);
  await page.close();
}
await browser.close();
server.close();
process.exit(failed === 0 ? 0 : 1);
