// Render a standalone HTML file to PDF with the pre-installed Playwright Chromium.
const { chromium } = require('playwright');
const path = require('path');
(async () => {
  const [, , inp, out] = process.argv;
  const browser = await chromium.launch();
  const page = await browser.newPage();
  await page.goto('file://' + path.resolve(inp), { waitUntil: 'load' });
  await page.pdf({
    path: out,
    format: 'A4',
    margin: { top: '18mm', bottom: '18mm', left: '16mm', right: '16mm' },
    printBackground: true,
  });
  await browser.close();
  console.log('pdf written', out);
})().catch((e) => {
  console.error(e);
  process.exit(1);
});
