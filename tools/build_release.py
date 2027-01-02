"""Package the committed research record and smoke-test its wheel. No publishing."""
import argparse
import ast
from hashlib import sha256
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from zipfile import ZipFile


ROOT = Path(__file__).resolve().parents[1]


def git(*args):
    return subprocess.check_output(['git', *args], cwd=ROOT, text=True).strip()


def build(out):
    if git('status', '--porcelain'):
        raise SystemExit('Use a clean checkout to build the committed record.')
    if out.exists() and (not out.is_dir() or any(out.iterdir())):
        raise SystemExit('Choose an empty output directory.')
    commit = git('rev-parse', 'HEAD')
    init = git('show', commit+':gravity_computer/__init__.py')
    version, = (ast.literal_eval(node.value) for node in ast.parse(init).body
                if isinstance(node, ast.Assign) and any(
                    isinstance(t, ast.Name) and t.id=='__version__' for t in node.targets))
    stem = f'gravity-computer-{version}'
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        assets = root/'assets'
        assets.mkdir()
        archive = assets/(stem+'.zip')
        git('archive', '--format=zip', '--prefix='+stem+'/', '-o', str(archive), commit)
        with ZipFile(archive) as z:
            if z.testzip() is not None:
                raise SystemExit('Damaged source archive')
            z.extractall(root)
        src = root/stem
        env = dict(os.environ, SOURCE_DATE_EPOCH=git('show','-s','--format=%ct',commit),
                   PYTHONNOUSERSITE='1')
        def run(*args):
            subprocess.run([sys.executable,*args], cwd=src, check=True, env=env)
        for tool in ('publication','test_publication','math_pages','check_math'):
            run(f'tools/{tool}.py')
        run('-m','pip','wheel','--no-deps','--no-build-isolation','--no-index',
            '--wheel-dir',str(assets),'.')
        wheel, = assets.glob('*.whl')
        run('tools/check_wheel.py',str(wheel),'--numerical')
        for rel in ('SDK.md','paper/GravityComputer.pdf','paper/Supplement.pdf','examples/window.html',
                    'examples/handoff.html','examples/carry.html','examples/shape.html','examples/budget.html','examples/diffraction.html',
                    'examples/crossings.html','examples/line.html','examples/mounts.html','examples/leveling.html',
                    'examples/suspension.html','examples/receiver.html','examples/head.html'):
            shutil.copyfile(src/rel, assets/Path(rel).name)
        (assets/'SOURCE.txt').write_text(f'{stem}\n{commit}\n',encoding='ascii')
        sums = ''.join(f'{sha256(p.read_bytes()).hexdigest()}  {p.name}\n'
                       for p in sorted(assets.iterdir()))
        (assets/'SHA256SUMS.txt').write_text(sums,encoding='ascii')
        shutil.copytree(assets,out,dirs_exist_ok=True)
    print('Packaged',stem,'from',commit)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory',type=Path)
    build(parser.parse_args().directory.resolve())
