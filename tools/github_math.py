"""Read-only check that GitHub preserved every formula in the current commit.

Run on a clean checkout after push. Requires gh with read access to this repo.
This inspects GitHub's HTML and TeX payloads. It does not measure browser layout.
"""
from html import unescape
import re
import subprocess
from check_math import ROOT, expressions

def command(*args):
    return subprocess.check_output(args,cwd=ROOT,text=True).strip()

def extract(text):
    for classes, payload in re.findall(
            r'<math-renderer\b[^>]*\bclass="([^"]*)"[^>]*>(.*?)</math-renderer>',
            text, flags=re.S):
        display = "js-display-math" in classes
        separator = "$$" if display else "$"
        tex = unescape(payload).strip()
        if not (tex.startswith(separator) and tex.endswith(separator)):
            raise ValueError("missing delimiters in rendered page")
        yield display,tex[len(separator):-len(separator)].strip()

def main():
    sha = command("git","rev-parse","HEAD")
    pages = command("git","ls-files","*.md").splitlines()
    failures = 0
    count = 0
    for name in pages:
        if command("git","status","--porcelain","--",name):
            raise RuntimeError(f"commit changes to {name} before making this comparison")
        want = [(b,t.strip()) for _,b,t in expressions(ROOT / name)]
        path = f"repos/amazedsaint/gravity-computer/contents/{name}?ref={sha}"
        html = command("gh","api","-H","Accept: application/vnd.github.html+json",path)
        got = list(extract(html))
        print(name,len(want),"expected,",len(got),"received", "OK" if got==want else "MISMATCH")
        if want!=got:
            for label,items in [("missing",set(want)-set(got)),("unexpected",set(got)-set(want))]:
                if items: print(label,sorted(items)[:2])
            failures+=1
        count+=len(got)
    if failures: raise SystemExit(f"{failures} pages failed")
    print(sha, len(pages), "pages,",count,"formula payloads verified")

if __name__=="__main__":
    main()
