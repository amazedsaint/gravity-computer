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
const exportImages = process.argv.includes('--assets');
const {SerializedMmlVisitor} = require('mathjax-full/js/core/MmlTree/SerializedMmlVisitor.js');
const {STATE} = require('mathjax-full/js/core/MathItem.js');
const visitor = new SerializedMmlVisitor();
function raster(svg, display) {
  const {Resvg} = require('@resvg/resvg-js');
  const [x,y,w,h] = svg.match(/viewBox="([^"]+)"/)[1].split(/\s+/).map(Number);
  const unit = display ? 0.0195 : 0.016;
  const padX=display?14:3, padY=display?9:2;
  const width=Math.ceil(w*unit+2*padX), height=Math.ceil(h*unit+2*padY);
  const box=[x-padX/unit,y-padY/unit,width/unit,height/unit].join(' ');
  const source=svg.replace(/<svg [^>]*>/,
    '<svg xmlns="http://www.w3.org/2000/svg" width="'+width+'" height="'+height+'" viewBox="'+box+'">')
    .replace(/currentColor/g,'#172f40');
  const png=new Resvg(source, {background: '#ffffff', fitTo: {mode: 'zoom',value:3},
                             font:{loadSystemFonts:false}}).render().asPng();
  return {png:png.toString('base64'),width,height};
}
let errors=0;
for (const row of rows) {
  try {
    const out = adaptor.outerHTML(doc.convert(row.tex, {display:row.display}));
    if (!out.includes('<svg') || /merror|data-mjx-error/.test(out)) {
      console.error(row.file, row.line, out.match(/data-mjx-error="([^"]*)"/)?.[1] || 'invalid output');
      errors++;
    } else if (exportImages) {
      const svg=out.match(/<svg\b[\s\S]+<\/svg>/)[0];
      const root=doc.convert(row.tex,{display:row.display,end:STATE.COMPILED});
      const mml=visitor.visitTree(root);
      process.stdout.write(JSON.stringify({...raster(svg,row.display),mml})+'\n');
    }
  } catch (e) {
    console.error(row.file, row.line, e.message);
    errors++;
  }
}
console.error(rows.length, 'formulas in MathJax', mathjax.version, 'with', errors, 'errors');
if (!rows.length || errors) process.exitCode=1;
