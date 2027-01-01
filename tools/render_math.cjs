// Optional local typesetting check. Uses MathJax 3, not a network service.
// python3 tools/check_math.py --json | node tools/render_math.cjs
const {mathjax} = require('mathjax-full/js/mathjax.js');
const {TeX} = require('mathjax-full/js/input/tex.js');
const {SVG} = require('mathjax-full/js/output/svg.js');
const {liteAdaptor} = require('mathjax-full/js/adaptors/liteAdaptor.js');
const {RegisterHTMLHandler} = require('mathjax-full/js/handlers/html.js');
require('mathjax-full/js/input/tex/ams/AmsConfiguration.js');
require('mathjax-full/js/input/tex/newcommand/NewcommandConfiguration.js');
const adaptor = liteAdaptor();
RegisterHTMLHandler(adaptor);
const tex = new TeX({packages: ['base','ams','newcommand']});
const doc = mathjax.document('', {InputJax: tex, OutputJax: new SVG({fontCache:'none'})});
const rows = JSON.parse(require('fs').readFileSync(0, 'utf8'));
let errors=0;
for (const row of rows) {
  try {
    const out = adaptor.outerHTML(doc.convert(row.tex, {display:row.display}));
    if (!out.includes('<svg') || /merror|data-mjx-error/.test(out)) {
      console.error(row.file, row.line, out.match(/data-mjx-error="([^"]*)"/)?.[1] || 'invalid output');
      errors++;
    }
  } catch (e) {
    console.error(row.file, row.line, e.message);
    errors++;
  }
}
console.log(rows.length, 'formulas in MathJax', mathjax.version, 'with', errors, 'errors');
if (!rows.length || errors) process.exitCode=1;
