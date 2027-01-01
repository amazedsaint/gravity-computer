"""Compare the actual equation images and text features in published GitHub HTML."""
from html.parser import HTMLParser
from pathlib import Path
from collections import Counter
from urllib.parse import urlsplit
import re
import subprocess
from check_math import ROOT


class Page(HTMLParser):
    def __init__(self):
        super().__init__()
        self.assets=[]
        self.tags=Counter()
        self.math=0

    def handle_starttag(self, tag, attrs):
        if tag in ('sub','sup'):
            self.tags[tag]+=1
        if tag=='math-renderer':
            self.math+=1
        if tag=='img':
            link=urlsplit(dict(attrs).get('src','')).path
            name=Path(link).name
            if re.fullmatch(r'[0-9a-f]{20}\.png',name):
                self.assets.append(name)


def cmd(*args):
    return subprocess.check_output(args,cwd=ROOT,text=True).strip()


def main():
    sha=cmd('git','rev-parse','HEAD')
    pages=cmd('git','ls-files','*.md').splitlines()
    errors=[]
    count=0
    for name in pages:
        if cmd('git','status','--porcelain','--',name):
            raise RuntimeError(f'Commit changes to {name} before comparing it')
        path=f'repos/amazedsaint/gravity-computer/contents/{name}?ref={sha}'
        html=cmd('gh','api','-H','Accept: application/vnd.github.html+json',path)
        want,got=Page(),Page()
        want.feed((ROOT/name).read_text())
        got.feed(html)
        ok=want.assets==got.assets and want.tags==got.tags and not got.math
        print(name,len(want.assets),len(got.assets),want.tags,got.tags,'OK' if ok else 'MISMATCH')
        if not ok:
            errors.append(name)
        count+=len(got.assets)
    if errors or not count:
        raise SystemExit(f'Check published images and tags on {errors}')
    print(sha,len(pages),'pages',count,'equation image placements verified')


if __name__=='__main__':
    main()
