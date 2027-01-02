"""Test an installed wheel outside the tree. No index or package downloads."""
import argparse
from importlib.util import find_spec
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import venv


def check(wheel, numerical):
    with tempfile.TemporaryDirectory() as work:
        root = Path(work)
        venv.create(root, with_pip=True, symlinks=os.name != 'nt')
        bin_dir = root/('Scripts' if sys.platform=='win32' else 'bin')
        python = bin_dir/'python'
        cli = bin_dir/'gravity-computer'
        def run(*args, status=0):
            p = subprocess.run(args, cwd=root, env=environment, text=True, capture_output=True)
            if p.returncode!=status:
                raise SystemExit(f'Unexpected status {p.returncode} for {args[1:]}. {p.stderr}')
            return p.stdout.strip() if status==0 else p.stderr

        environment = {k:v for k,v in os.environ.items() if k not in ('PYTHONPATH','PYTHONHOME')}
        environment['OPENBLAS_NUM_THREADS'] = '1'
        run(python,'-m','pip','install','--no-deps','--no-index','--ignore-installed',wheel)
        version = run(python,'-I','-c','from importlib.metadata import version; print(version("gravity-computer"))')
        assert wheel.name==f'gravity_computer-{version}-py3-none-any.whl'
        assert run(cli,'--version')==version
        run(python,'-I','-c','from pathlib import Path; import sys, gravity_computer as g; '
            'assert Path(g.__file__).is_relative_to(sys.prefix); '
            'assert 4.61e-29 < g.forward_symbols(2.862e19,both=True) < 4.62e-29; '
            'assert len(g.add(5,3).trace.recover())==42')
        assert run(python,'-I','-m','gravity_computer','--version')==version
        result = json.loads(run(cli,'add','5','3','--json'))
        assert result['version']==version and result['result']['bits']=='1000'
        assert 'width' in run(cli,'add','5','3','--width','2',status=2)
        assert '7.84434e-74' in run(cli,'budget')
        assert '8.163199' in run(cli,'shutter')
        assert '2.4378e-55' in run(cli,'tree')
        assert '2.3569e-63' in run(cli,'crossings')
        assert '10.415396' in run(cli,'read')
        assert 'inconclusive' in run(cli,'read','--skew-us','3')
        assert '212 writes' in run(cli,'line')
        assert 'inconclusive' in run(cli,'line','--skew-us','3')
        assert '3.99475e-29' in run(cli,'forward')
        assert '0.0870217' in run(cli,'dither')
        assert '1.24769e-28' in run(cli,'bright')
        assert '1.2765' in run(cli,'leveling','--tilt-urad','60','--common-trim')
        assert '3.9725' in run(cli,'leveling')
        assert 'inconclusive' in run(cli,'leveling','--tilt-urad','5')
        assert '1.36651e-31' in run(cli,'passband')
        assert '6.7204e-29' in run(cli,'passband','--seconds','3600')
        assert '1414.2 nm' in run(cli,'spot')
        assert '883339 km' in run(cli,'collector')
        assert '-115.487 pN m' in run(cli,'head')
        assert '79602' in run(cli,'array','--size','.15')
        assert '86.1253' in run(cli,'suspension')
        assert '1.99 ns' in run(cli,'pilots','--delays-ns','1','2','3','4')
        if numerical:
            # An outer virtualenv may hold the dependencies. Expose its
            # library directories after the installed wheel, never the checkout.
            sites = set()
            for name in ('numpy', 'scipy'):
                spec = find_spec(name)
                if spec is None or not spec.origin:
                    raise SystemExit(f'Install {name} in the build environment.')
                sites.add(str(Path(spec.origin).resolve().parents[1]))
            local = run(python,'-I','-c','import sysconfig; print(sysconfig.get_path("purelib"))')
            (Path(local)/'receiver.pth').write_text('\n'.join(sorted(sites))+'\n')
            run(python,'-I','-c','import gravity_computer as g, pkgutil, importlib; '
                '[importlib.import_module(m.name) for m in pkgutil.iter_modules(g.__path__, "gravity_computer.")]')
            assert '0.999820' in run(cli,'wave')
            assert '0.866025' in run(cli,'packet','1')
            assert '0.088045' in run(cli,'packet','1'*64,'--fixed')
            assert '-2.303923' in run(cli,'sample','--single')
            assert '12.830070' in run(cli,'sample')
            assert '7.821' in run(cli,'balance','--clip-first')
            run(python,'-I','-c','import gravity_computer as g; assert not g.wave(length_m=1e13).inputs_in_band')
        else:
            assert 'transport extra' in run(cli,'wave',status=2)
        print('Installed wheel passed', version, 'with receiver dependencies' if numerical else 'without dependencies')


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('wheel',type=Path)
    parser.add_argument('--numerical',action='store_true',help='use the host NumPy and SciPy in a second venv')
    args = parser.parse_args()
    check(args.wheel.resolve(), False)
    if args.numerical:
        check(args.wheel.resolve(), True)
