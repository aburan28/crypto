// Rasterize an SVG file to PNG at 2x with the pre-installed Playwright Chromium.
const { chromium } = require('playwright');
const path = require('path');
const fs = require('fs');
(async () => {
  const [, , inp, out] = process.argv;
  const svg = fs.readFileSync(inp, 'utf8');
  const m = svg.match(/width="(\d+)" height="(\d+)"/);
  const w = m ? parseInt(m[1], 10) : 640;
  const h = m ? parseInt(m[2], 10) : 400;
  const browser = await chromium.launch();
  const page = await browser.newPage({ viewport: { width: w, height: h }, deviceScaleFactor: 2 });
  await page.setContent(`<html><body style="margin:0">${svg}</body></html>`);
  await page.screenshot({ path: out, clip: { x: 0, y: 0, width: w, height: h } });
  await browser.close();
  console.log('png written', out);
})().catch((e) => {
  console.error(e);
  process.exit(1);
});
