"""Publish math as ordinary text and local high-resolution PNGs for Markdown clients.

Edit the corresponding .md.in in tools/math-source. Use --write to typeset.
The default verifies the public pages and the image manifest offline.
"""
import argparse
import base64
import hashlib
import html
import json
import os
from pathlib import Path
import re
import struct
import subprocess
import xml.etree.ElementTree as ET

from check_math import ROOT, expressions
from inline_math import inline

SOURCE=ROOT/'tools/math-source'
ASSETS=ROOT/'docs/equations'
MANIFEST=SOURCE/'images.json'


def readable(node):
    kind=node.tag.split('}')[-1]
    kids=[readable(n) for n in node]
    if not kids:
        return (node.text or '').strip()
    if kind=='mfrac':
        return '('+kids[0]+')/('+kids[1]+')'
    if kind in ('msup','mover','msub','munder'):
        return kids[0]+('^' if kind in ('msup','mover') else '_')+'('+kids[1]+')'
    if kind in ('msubsup','munderover'):
        return kids[0]+'_('+kids[1]+')^('+kids[2]+')'
    if kind=='msqrt':
        return '√('+''.join(kids)+')'
    if kind=='mtable':
        return '  /  '.join(kids)
    return ''.join(kids)


def digest(b):
    return hashlib.sha256(b).hexdigest()


def key(display,tex):
    return digest((str(int(display))+' '+tex).encode())[:20]


def render(rows):
    ASSETS.mkdir(exist_ok=True)
    wanted={key(b,t):dict(tex=t,display=b) for b,t in rows}
    cmd=['node',str(ROOT/'tools/render_math.cjs'),'--assets']
    out=subprocess.check_output(cmd,text=True,input=json.dumps(list(wanted.values())))
    images={}
    for name,line in zip(wanted,out.splitlines(),strict=True):
        data=json.loads(line)
        png=base64.b64decode(data['png'],validate=True)
        label=readable(ET.fromstring(data['mml']))
        if not label or '\\' in label or '$' in label:
            raise ValueError('Unusable alt text '+label)
        (ASSETS/(name+'.png')).write_bytes(png)
        images[name]=dict(width=data['width'],height=data['height'],sha=digest(png),alt=label)
    MANIFEST.write_text(json.dumps(images,ensure_ascii=False,sort_keys=True,indent=1)+'\n')
    return images


def generate(path,source,rows,images):
    def tag(display,t):
        name=key(display,t)
        data=images[name]
        img=ASSETS/(name+'.png')
        link=os.path.relpath(img,path.parent)
        alt=html.escape(data['alt'],quote=True).replace('|','&#124;').replace('*','&#42;')
        align='' if display else ' align="middle"'
        return f'<img src="{link}" alt="{alt}" width="{data["width"]}"{align}>'
    lines=source.read_text().splitlines()
    for start,display,t in reversed(rows):
        idx=start-1
        if display:
            end=idx+len(t.splitlines())+2
            lines[idx:end]=['<p align="center">'+tag(True,t)+'</p>']
        else:
            new=inline(t) or tag(False,t)
            before,sep,after=lines[idx].rpartition('$\x60'+t+'\x60$')
            if not sep:
                raise ValueError(f'Unknown inline expression in {source} line {start}')
            lines[idx]=before+new+after
    text='\n'.join(lines)+'\n'
    if re.search(r'\$\x60|\x60\x60\x60math|\$\$|\\(?:frac|begin|lVert|varepsilon)\b',text):
        raise ValueError(f'Unrendered notation in {path}')
    return text


def main():
    opts=argparse.ArgumentParser(description=__doc__)
    opts.add_argument('--write',action='store_true')
    args=opts.parse_args()
    pages={}
    assets=[]
    count=short=0
    for src in sorted(SOURCE.rglob('*.md.in')):
        dst=ROOT/src.relative_to(SOURCE).with_suffix('')
        rows=list(expressions(src))
        pages[dst]=(src,rows)
        for _,b,t in rows:
            count+=1
            if b or inline(t) is None:
                assets.append((b,t))
            else:
                short+=1
    if not pages or not assets:
        raise SystemExit('Missing equation sources')
    images=render(assets) if args.write else json.loads(MANIFEST.read_text())
    if set(images)!={key(b,t) for b,t in assets}:
        raise SystemExit('Image inventory differs from source')
    for name,info in images.items():
        png=(ASSETS/(name+'.png')).read_bytes()
        if (digest(png)!=info['sha'] or not png.startswith(b'\x89PNG\r\n\x1a\n') or
            struct.unpack('>II',png[16:24])!=(3*info['width'],3*info['height'])):
            raise SystemExit(f'Invalid image {name}')
    for path,(src,rows) in pages.items():
        text=generate(path,src,rows,images)
        if args.write:
            path.write_text(text)
        elif path.read_text()!=text:
            raise SystemExit(f'{path} differs from {src}. Rebuild with --write.')
    print(f'{count} expressions on {len(pages)} pages, {short} as text, '
          f'{len(assets)} placed images, {len(images)} unique PNGs.')


if __name__=='__main__':
    main()
