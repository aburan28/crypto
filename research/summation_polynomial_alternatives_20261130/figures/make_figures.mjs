// Figures for research/summation_polynomial_alternatives_20261130. Layout only: every
// value plotted or written here is copied from a recorded study or from the survey's
// notes, with its source named in the figure. Run: node make_figures.mjs
import { readFileSync, writeFileSync } from 'node:fs';

const FONT = 'Helvetica, Arial, sans-serif';
const esc = (s) => s.replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;');
const text = (x, y, s, size = 13, fill = '#1b2430', extra = '') =>
  `<text x="${x}" y="${y}" font-size="${size}" fill="${fill}" ${extra}>${esc(s)}</text>`;

// ---------------------------------------------------------------- Figure 1
// Theta/Kummer level x curve class. Status per cell from the survey's slot notes
// (slot_theta_kummer.md, Q7 verdict table), evidence tags in the footnote.
// Text markup: "_{..}" is a subscript.
const classes = ['prime order', 'cofactor 2', 'cofactor 4', 'binary Koblitz'];
const rows = [
  { name: 'level 2', sub: 'Kummer line E/{±1}', cells: [
    ['eq', '≡ S_{m+1}', ['Möbius frame; no theta', 'structure over F_{p}']],
    ['eq', '≡ S_{m+1}', ['extra: 2-torsion quotient', '(FGHR / FHJRV invariants),', 'a constant factor']],
    ['eq', '≡ S_{m+1}', ['4-torsion only linearises;', 'same quotient system,', '400× at m = 4']],
    ['eq', '≡ curve-free', ['Koblitz S_{m+1};', 'S_{3} = e_{2}² + e_{3} + 1']],
  ] },
  { name: 'level 3', sub: 'needs E[3] rational', cells: [
    ['eq', '≡ complete-addition', ['system (C2):', '760× slower at m = 3']],
    ['open', '≡ C2; residue open:', ['E[3]-symmetrised system', 'when 9 | #E']],
    ['open', '≡ C2; residue open:', ['E[3]-symmetrised system', 'when 9 | #E']],
    ['eq', '≡ C2', ['level-3 structure', 'needs 9 | #E']],
  ] },
  { name: 'level 4', sub: 'needs E[4] rational', cells: [
    ['closed', 'closed', ['E[4] rational only over', 'F_{p^k}, k ∈ {3, 6, 12}']],
    ['closed', 'closed as theta structure', ['no rational E[4]']],
    ['eq', '≡ level 2', ['ideal degree stays', '2^((n−1)²) (FGHR §4.2)']],
    ['eq', '≡ level 2', ['order-4 invariants =', 'binary analogue']],
  ] },
];
const style = {
  eq: { fill: '#e8ecf3', stroke: '#33415c', label: 'equivalent to a known object (a change of coordinates)' },
  closed: { fill: '#fde8e8', stroke: '#933', label: 'closed: no rational structure over the base field' },
  open: { fill: '#fff4d6', stroke: '#b8860b', label: 'equivalent, with one open residue' },
};
// "S_{m+1}" -> tspans with a real subscript; everything else is escaped text.
const rich = (s) => esc(s).replace(/_\{([^}]*)\}/g, '<tspan dy="3.5" font-size="0.72em">$1</tspan><tspan dy="-3.5">\u200b</tspan>');
{
  const W = 1080, x0 = 240, cw = 205, y0 = 112, rh = 112;
  const legendN = Object.keys(style).length;
  const foot = [
    'Evidence: FGHR Thm 4.1, §4.2, §5.1; FHJRV Props. 7–8, 12–14, Tables 1–2; Gaudry–Lubicz §6; Cheng–Kodera–Miyaji 2020;',
    'Beyond-Semaev empirical report (C2, C3). The field of definition of E[4] at prime order is a derivation in the',
    'survey, not a measured result. "Constant factor" means measured speed-ups with the exponent unchanged.',
  ];
  const ly = y0 + rows.length * rh + 24, H = ly + legendN * 20 + foot.length * 15 + 34;
  let s = `<svg xmlns="http://www.w3.org/2000/svg" width="${W}" height="${H}" viewBox="0 0 ${W} ${H}" font-family="${FONT}">`;
  s += `<rect width="${W}" height="${H}" fill="#ffffff"/>`;
  s += text(20, 30, 'Theta/Kummer level × curve class: what an m-sum encoding amounts to', 18, '#12181f', 'font-weight="bold"');
  s += text(20, 54, 'Survey of 2026-11-30. "≡" = the same algebraic object as the named one, under an explicit change of coordinates.', 12.5, '#4a5568');
  classes.forEach((c, j) => { s += text(x0 + j * cw + cw / 2, y0 - 14, c, 14, '#12181f', 'text-anchor="middle" font-weight="bold"'); });
  rows.forEach((r, i) => {
    const y = y0 + i * rh;
    s += text(20, y + 44, r.name, 15, '#12181f', 'font-weight="bold"');
    s += text(20, y + 64, r.sub, 12, '#4a5568');
    r.cells.forEach((cell, j) => {
      const st = style[cell[0]], x = x0 + j * cw, cx = x + cw / 2;
      s += `<rect x="${x + 4}" y="${y + 4}" width="${cw - 8}" height="${rh - 8}" rx="6" fill="${st.fill}" stroke="${st.stroke}" stroke-width="1.4"/>`;
      const lines = cell[2];
      const n = lines.length, top = y + 26 + (3 - n) * 9;
      s += text(cx, top, '', 13.5, '#12181f', 'text-anchor="middle" font-weight="bold"').replace('</text>', rich(cell[1]) + '</text>');
      lines.forEach((ln, k) => {
        s += text(cx, top + 22 + k * 17, '', 12, '#33415c', 'text-anchor="middle"').replace('</text>', rich(ln) + '</text>');
      });
    });
  });
  Object.values(style).forEach((st, k) => {
    const y = ly + k * 20;
    s += `<rect x="20" y="${y - 11}" width="16" height="13" rx="3" fill="${st.fill}" stroke="${st.stroke}"/>`;
    s += text(44, y, st.label, 12, '#33415c');
  });
  foot.forEach((ln, k) => { s += text(20, ly + legendN * 20 + 14 + k * 15, ln, 10.5, '#4a5568'); });
  s += '</svg>';
  writeFileSync(new URL('./theta_levels.svg', import.meta.url), s);
}

// ---------------------------------------------------------------- Figure 2
// Coppersmith reach delta* = log_p B. Every value is RECORDED output of the Rust exact
// optimiser: W10 (research/lit2026_w10_s5_coppersmith_20261011) and IC next-10 item 05
// (research/ic_next10_20261014/05-multipoly-lattice). No value is computed here.
const data = JSON.parse(readFileSync(new URL('./coppersmith_reach.data.json', import.meta.url), 'utf8'));
{
  const W = 980, H = 520, L = 330, R = 150, T = 96, bh = 30, gap = 12;
  const lo = Math.log10(0.01), hi = Math.log10(0.25);
  const X = (v) => L + (Math.log10(v) - lo) / (hi - lo) * (W - L - R);
  let s = `<svg xmlns="http://www.w3.org/2000/svg" width="${W}" height="${H}" viewBox="0 0 ${W} ${H}" font-family="${FONT}">`;
  s += `<rect width="${W}" height="${H}" fill="#ffffff"/>`;
  s += text(20, 30, 'Coppersmith reach δ* for Semaev small-root systems: recorded exact-optimiser values', 18, '#12181f', 'font-weight="bold"');
  s += text(20, 54, 'δ* = log_p B is the largest bound a lattice family reaches; the m = 4 index-calculus oracle needs δ ≈ 1/5. Log scale.', 12.5, '#4a5568');
  for (const t of [0.01, 0.02, 0.05, 0.1, 0.2]) {
    const x = X(t);
    s += `<line x1="${x}" y1="${T - 14}" x2="${x}" y2="${T + data.bars.length * (bh + gap) + 6}" stroke="#d9dee6" stroke-width="1"/>`;
    s += text(x, T + data.bars.length * (bh + gap) + 26, String(t), 12, '#4a5568', 'text-anchor="middle"');
  }
  const tx = X(data.target.value);
  s += `<line x1="${tx}" y1="${T - 22}" x2="${tx}" y2="${T + data.bars.length * (bh + gap) + 6}" stroke="${data.target.color}" stroke-width="2" stroke-dasharray="7 5"/>`;
  s += text(tx + 6, T - 26, data.target.label, 12, data.target.color, 'font-weight="bold"');
  data.bars.forEach((b, i) => {
    const y = T + i * (bh + gap), x = X(b.value);
    s += text(L - 12, y + bh / 2 + 5, b.label, 13, '#1b2430', 'text-anchor="end"');
    s += `<rect x="${L}" y="${y}" width="${Math.max(2, x - L)}" height="${bh}" fill="${b.color}"/>`;
    const inside = x + 10 + b.display.length * 7.2 > tx - 6;
    if (inside) s += text(x - 8, y + bh / 2 + 5, b.display, 12.5, '#ffffff', 'text-anchor="end"');
    else s += text(x + 8, y + bh / 2 + 5, b.display, 12.5, '#1b2430');
  });
  const fy = T + data.bars.length * (bh + gap) + 54;
  data.footnote.forEach((line, k) => { s += text(20, fy + k * 15, line, 10.5, '#4a5568'); });
  s += '</svg>';
  writeFileSync(new URL('./coppersmith_reach.svg', import.meta.url), s);
}
