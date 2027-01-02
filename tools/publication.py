"""Audit a checkout's public research record. No network or TeX needed to verify."""
import argparse
import ast
import csv
import json
from hashlib import sha256
from pathlib import Path
import re
import subprocess
import tempfile
from urllib.parse import unquote

from check_proofs import ROOT, THEOREM

PAPER = ROOT / 'paper/GravityComputer.tex'
PDF = PAPER.with_suffix('.pdf')
SUPPLEMENT = PAPER.with_name('Supplement.tex')


def require(ok, message):
    if not ok:
        raise SystemExit(message)


def fingerprint(source=PAPER):
    tex = source.read_text()
    inputs = [source] + [source.parent / name for name in
        re.findall(r'\\includegraphics(?:\[[^]]*\])?\{([^}]+)\}',tex)]
    digest = sha256()
    for path in inputs:
        digest.update(path.relative_to(ROOT).as_posix().encode()+b'\0')
        digest.update(sha256(path.read_bytes()).digest())
    return digest.hexdigest()


def verify_pdf(path, source=PAPER):
    marker = b'/GravitySources ('+fingerprint(source).encode()+b')'
    data = path.read_bytes()
    require(data.startswith(b'%PDF-') and data.rstrip().endswith(b'%%EOF') and marker in data,
            'Paper source or figures differ from the PDF. Run python3 tools/publication.py --build.')


def compile_pdf(source):
    # Keep the published file intact if compilation or verification fails.
    job = r'\pdfinfo{/GravitySources ('+fingerprint(source)+r')}\input{'+source.name+'}'
    with tempfile.TemporaryDirectory() as work:
        for _ in range(2):
            subprocess.run(['pdflatex','-halt-on-error','-interaction=nonstopmode',
                            '-jobname='+source.stem,'-output-directory='+work,job],
                           cwd=source.parent,check=True)
        report = (Path(work)/source.with_suffix('.log').name).read_text(errors='replace')
        require('undefined references' not in report and 'Overfull ' not in report,
                'Check the TeX log for layout or reference errors.')
        result = Path(work)/source.with_suffix('.pdf').name
        verify_pdf(result, source)
        return result.read_bytes()


def build():
    # Both compilations must succeed before replacing either document.
    papers = {src:compile_pdf(src) for src in (PAPER,SUPPLEMENT)}
    for src,contents in papers.items():
        src.with_suffix('.pdf').write_bytes(contents)


def anchors(path):
    text = path.read_text()
    found = set(re.findall(r'<a\s+(?:name|id)="([^"]+)"',text))
    for title in re.findall(r'^#{1,6}\s+(.+)$',text,re.M):
        title = re.sub(r'\[([^]]+)\]\([^)]+\)',r'\1',title)
        slug = re.sub(r'[^\w -]','',title.lower().strip()).replace(' ','-')
        key = slug
        index = 0
        while key in found:
            index += 1
            key = f'{slug}-{index}'
        found.add(key)
    return found


def links():
    files = sorted(ROOT.glob('*.md'))+sorted((ROOT/'docs').glob('*.md'))
    files += [ROOT/'examples/README.md',ROOT/'paper/LICENSE.md']
    cache = {}
    bad = []
    total = 0
    for path in files:
        text = path.read_text()
        text = re.sub(r'<img [^>]*?src="([^"]+)"[^>]*>',r'[image](\1)',text)
        for link in re.findall(r'\]\(([^()\s]+)\)',text):
            if ':' in link or link.startswith('//'):
                continue
            total += 1
            target,_,tag = unquote(link).partition('#')
            dest = (path.parent/target).resolve() if target else path
            if not dest.is_relative_to(ROOT) or not dest.exists():
                bad.append((path.name,link))
            elif tag and dest.suffix=='.md':
                if dest not in cache:
                    cache[dest] = anchors(dest)
                if tag not in cache[dest]:
                    bad.append((path.name,link))
    require(not bad, f'Unresolved local links or headings: {bad}')
    print(f'Checked {total} local destinations across {len(files)} Markdown files.')


def inventory():
    guide = (ROOT/'Research.md').read_text()
    # The detailed numerical tables are in the technical supplement.
    paper = SUPPLEMENT.read_text()
    replay = (ROOT/'results/verification.txt').read_text()
    formal = ROOT/'formal'
    proofs = {p.name:len(THEOREM.findall(p.read_text())) for p in formal.glob('*.lean')}
    n,m = sum(proofs.values()),len(proofs)
    opt = len(THEOREM.findall((formal/'analysis/Optical.lean').read_text()))
    rows = re.findall(r'^\| \[([^]]+\.lean)\]\(formal/[^)]+\) \| (\d+) \|',guide,re.M)
    expected = {**proofs,'Optical.lean':opt}
    require(len(rows)==len(expected) and {k:int(v) for k,v in rows}==expected,
            'Check each Lean file and count in the Research.md proof table.')
    # Count tests without importing project dependencies on the checkout runner.
    tests = sum(1 for f in (ROOT/'tests').glob('test*.py')
                for node in ast.walk(ast.parse(f.read_text()))
                if isinstance(node,(ast.FunctionDef,ast.AsyncFunctionDef))
                and node.name.startswith('test'))
    for name,source,terms in [
        ('Research.md',guide,[f'{n} statements across {m} files',f'checks {opt} more',
                              f'**{n+opt}**',f'{tests} unit tests']),
        ('supplement',paper,[f'{n} theorem reports across {m} Lean files',
                        f'{n} standard-library reports across {m} files',
                        f'checks {opt} theorem reports',f'runs {tests} tests']),
        ('reproduction guide',(ROOT/'docs/Reproduction.md').read_text(),
         [f'{n} standard-library statements',f'all {opt} dependencies']),
        ('CPU replay',replay,[f'Verified {n} theorem reports across {m} Lean files.',
                              f'Ran {tests} tests','All requested tests passed.'])]:
        for term in terms:
            require(term in source,f'{name} needs review. Expected {term!r}.')
    print(f'Checked {n}+{opt} proof reports and {tests} tests against the published counts.')


def evidence():
    with (ROOT/'results/carry.csv').open(newline='') as fp:
        records = list(csv.DictReader(fp))
    words = {(int(r['a']),int(r['b']),int(r['cin'])) for r in records}
    require(len(records)==len(words)==len({r['final_labels'] for r in records})==512
            and all(int(r['sum'])==int(r['a'])+int(r['b'])+int(r['cin']) for r in records),
            'The four-bit carry claims need review.')
    guide = (ROOT/'Research.md').read_text()
    # Read the result columns by label so the prose and table can move together.
    yaw = (ROOT/'results/yaw.txt').read_text().splitlines()
    table = [('Wheel relative to frame','absolute frame'),
             ('Wheel minus matched reference','absolute differential'),
             ('Differential read, gravity removed','no gravity'),
             ('Reference at 60% of the wheel rate','slow bob')]
    for label,control in table:
        row = next((line[len(control):].split() for line in yaw if line.startswith(control+' ')),[])
        published = re.search(r'^\| '+re.escape(label)+r' \| (\d+) \|',guide,re.M)
        require(len(row)>=3 and published and row[0]=='80' and published[1]==row[2],
                f'Review the control table for {label}.')
    # The standalone records and the CPU replay must describe the same controls.
    replay = (ROOT/'results/verification.txt').read_text()
    checks = {'head':[r'^head budget pNm .* 3\.288429318$',
                        r'^head model 148\.5088 0\.2566101159 .* -170\.1623419 54\.6755228 -115\.4868191$',
                        r'^head centroid pNm 3\.0507\d*e-07$',
                        r'^head frequencies 0\.578267\d* 1\.58268\d*$',
                        r'^head trial 1 76 0\.004 1\.0 20\.0 4 512 1 1 1 28 28 44 -3\.891',
                        r'^head trial 0 76 0\.004 1\.0 20\.0 4 512 1 1 1 0 0 0 17\.809\d* \S+ 1675\.4',
                        r'^head trial 0 76 0\.004 1\.0 20\.0 4 512 0 1 1 36 36 36 -18\.36',
                        r'^head trial -1 76 0\.004 1\.0 20\.0 4 512 1 1 1 36 36 52 -3\.515',
                        r'^head trial 0 69 0\.004 1\.0 20\.0 4 512 1 1 1 0 0 0 17\.806\d* \S+ 192\.68'],
              'array':[r'^array disk 0\.15 79602\.02134 .* 0\.0001358688789 85\.79065902 136\.8685445$',
                       r'^array fit 0\.15 24 \S+ 82\.71963745 0\.04439039059 \S+ 0\.7441440711$',
                       r'^array fit 1\.0 24 \S+ 2\.154280139 0\.009408848444 '],
              'moving':[r'^moving raised nm 9\.43060528$',
                         r'^moving raised 0\.004 1\.0 20\.0 8 1024 1 1 1 0 0 0 17\.788',
                         r'^moving raised 0\.004 1\.0 20\.0 8 1024 0 1 1 36 36 36 -18\.33',
                         r'^moving rational nm 8\.39718785 0\.0200719079 8\.41725976$',
                         r'^moving isolated 0\.025 1559\.86\d* 2\.3156\d* 717\.221\d* 520\.402\d* 196\.818\d* ',
                         r'^moving trial 45 1\.0 0\.0 8 1024 1 0 1 36 36 52 -8\.174',
                         r'^moving trial 45 0\.0 20\.0 16 2048 1 0 4 0 0 72 5\.924',
                         r'^moving trial 45 1\.0 20\.0 16 2048 1 0 4 36 36 52 -3\.545',
                         r'^moving trial 0\.04 1\.0 20\.0 16 2048 1 0 4 0 0 0 18\.121',
                         r'^moving trial 0\.04 1\.0 20\.0 8 1024 1 1 1 0 0 0 17\.8120\d* 2\.2424\d*e-05 ',
                         r'^moving trial 0\.04 1\.0 20\.0 8 1024 0 1 1 36 36 36 -18\.36'],
              'collector':[r'^disk exact 1\.6678729536 499999999984151 499999999984163$',
                           r'^disk exact 1\.6678729537 500000000025437 500000000025450$',
                           r'^disk radial 32 1\.6678729536384$',
                           r'^disk planar 288 0\.49999999998 0\.088998418563 0\.088998418563 0\.69545004734$',
                           r'^disk SI 0\.0061399904645 883338\.61213 2\.9465004491$',
                           r'^disk causal 83275\.68\d* 0\.006180845904$'],
              'suspension':[r'^fiber rational Hz \.550844 \.550845 1\.441129 1\.441130$',
                             r'^fiber rational nm nrad pNm \.9 10 \.030$',
                             r'^fiber stress floor MPa 1276\.531886$',
                             r'^fiber size 150 0\.1540730303 45\.92696966 1379\.76336 ',
                             r'^fiber shake 1\.44113 86\.12531535 0\.1295197136 1\.666330203 ',
                             r'^fiber slew 0\.8862647\d+ 9\.932545\d+ .* 0\.0298629\d+$'],
              'pilots':[r'^pilot constants 1\.670000671 2\.552905363 3\.660015739e-29 5\.237482522e-10$',
                        r'^pilot grid 6060 \S+ 1\.670000002 1\.0050041464$',
                        r'^pilot expected -0\.378607123 1\.841587054e-07 0$',
                        r'^pilot example .* -0\.335000001 1\.990000002$'],
              'leveling':[r'^level extended guard .* 0\.7086666486 4\.054163928$',
                          r'^level spring pNm 117\.6798 9\.180495397 13\.3058559 121\.8051605$',
                          r'^level common 60 0 1 36 36 ',
                          r'^level common 60 1 1 0 0 17\.83',
                          r'^level common -60 1 1 0 0 17\.83',
                          r'^level common 60 1 0 36 36 ',
                          r'^level common 60 -1 1 36 36 ',
                          r'^level preload urad 2\.2025646260$',
                          r'^level fiber m MPa s drift_um 2\.52898209 776\.11689 3\.19074728 7\.58694626$',
                          r'^level translation um/s2 um_at_1Hz 19\.8625 0\.503123$',
                          r'^level budget 3 4\.081 0\.047 5\.884 10\.612 3\.9725$',
                          r'^level budget 5 .* 14\.937 -0\.3525$',
                          r'^level trial 3 1 0 0\.125 36 36 -19\.68'],
              'passband':[r'^band variation 2\.38905609893065 2\.38905609893066$',
                          r'^band lobes 4096 2\.38895717661 0\.00009894647$',
                          r'^band circle 1024 9\.8471232231$',
                          r'^band clock slope 0\.001000000$',
                          r'^band complementary 3\.615633968e-35 5\.173972208e-16$',
                          r'^band SI 1 1 .* 1\.366511144e-31 1\.955477447e-12$',
                          r'^band SI 3600 .* 6\.720397692e-29 9\.616889097e-10$'],
              'mount_bounds':[r'^mount shell kg slope 4\.173607806 1066\.748795$',
                              r'^rotor ballast inertia mass torque 0\.00268 0\.48631604 0\.599121911$',
                              r'^mount neutral held gap velocity .* 0\.7086666486 4\.04951011$',
                              r'^mount thermal rate speed risk .* 2\.272424417e-23$',
                              r'^dither 0\.1 1\.0 0\.005 1\.13347871 0\.0870217069 ',
                              r'^dither 1e-05 0\.02 0\.005 1183\.70045 90\.8774316 '],
              'mounts':[r'^mount trial 100 1 0\.125 1 1 0 0 ',
                        r'^mount trial 100 1 0\.125 0 1 36 36 ',
                        r'^mount trial 1 0\.02 0\.125 1 1 0 80 12\.17\d+ 0\.01776655 ',
                        r'^mount trial 0\.3 0\.02 0\.125 1 1 36 80 ',
                        r'^mount trial 2 0\.02 0\.125 1 1 0 0 '],
              'bright':[r'^bright scaled shell interval 32 3350900294161 3350900294162 ',
                        r'^bright doubling 2048 0\.6931424977$',
                        r'^bright SI 30000000\.0 1\.131756312 1\.433613685e-29 1\.24769494e-28$'],
              'transfer':[r'^forward cap constants 124\.27419224 79\.11571571$',
                          r'^forward width energy gain floor 0\.002 1\.446253587e-34 3\.994748902e-29 7\.164405249e\+47$',
                          r'^quartet gap vertex exchange -32000000/64000011999999 16000008000001/4000000 -32000008/15999999$',
                          r'^forward symbol ceilings 3\.994748902e-29 4\.612738708e-29$',
                          r'^reversed helicity contractions 16$'],
              'line_bounds':[r'^line tails peak late mismatch .* 4\.81499706e-05 1\.67580218e-08$',
                             r'^line torque slope neutral held gap speeds .* 0\.718137013 3\.258081 0\.485652998$',
                             r'^line read risk terms and sum .* 2\.27238484e-23$'],
              'line':[r'^line trial 0\.5 1 0\.8 1 15 0 1 0 0 16 ',
                      r'^line trial 0\.5 1 0\.8 1 3 5 0 0 0 8 ',
                      r'^line trial 0\.5 0 0\.8 1 15 0 1 76 8 16 ',
                      r'^line trial 0\.5 0 0\.8 1 3 5 0 80 9 16 ',
                      r'^line trial 0\.5 1 100\.0 1 15 0 1 180 31 15 ',
                      r'^line trial 0\.5 1 100\.0 1 3 5 0 144 24 15 '],
              'two_crossings':[r'^two crossings side gap costs -1 3239/12500 116524059 3234227264$',
                            r'^two crossings side gap costs 1 16227/62500 114344247 3074004926$',
                            r'^crossing radius levels coefficient floor gain 1/1000 20 0\.3692344939 5\.895206396e\+50 2\.356900396e-63$',
                            r'^exact coefficient 2953875951/8000000000$'],
              'speed':[r'^forced wheel reference urad/s 4\.94279604 1\.76410052$',
                       r'^thermal speed urad/s union 0\.02944317 6\.38305286e-29$',
                       r'^five reads gap urad noisy drive latch 6\.55252500 10\.41683645 10\.41539579$',
                       r'^skew us guaranteed h 3\.0 9\.86967163$',
                       r'^clocked dt gravity skew shot sign level minimum speed 0\.125 1 0\.8 True 0 0 ',
                       r'^clocked dt gravity skew shot sign level minimum speed 0\.125 0 0\.8 True 36 36 ',
                       r'^clocked dt gravity skew shot sign level minimum speed 0\.125 1 100\.0 True 28 28 '],
              'diffraction':[r'^depth single joint 1 7/17 0\.5823232316$',
                            r'^depth single joint 2 14/51 0\.5490196078$',
                            r'^depth single joint 64 \S+ 0\.01425146988$',
                            r'^cap modulus coefficient ratio 2\.786425697 6\.752222995e-08 2\.525771797e-36$',
                            r'^SI depth two 2\.437800798e-55$',
                            r'^cone fourth powers 32 0\.159154943092 0\.238732414638$',
                            r'^diffract dark 12 64 14 \S+ 0 0 0 0 0 0 0 ',
                            r'^diffract unloaded 12 64 14 \S+ \S+ \S+ 0 0 0 0 '],
              'shutter':[r'^box skew ppm target 0\.8 8\.16319867 12\.13332950$',
                         r'^box skew ppm target 100\.0 1019\.36799185 -11\.28557731$',
                         r'^bins box optimum direct 2500 8\.16319867 8\.08108293 8\.08108293$',
                         r'^box ppm drive noisy latch union 9\.79582241 10\.80833811 10\.01678967 1\.5019321e-25$'],
              'budget':[r'^fork standard lines planes retained gap False 30 348 326 88448/17265625$',
                       r'^fork standard lines planes retained gap True 30 343 340 72576/3453125$',
                       r'^exact strength link terminal 1/280 12810/650183 252/650183$',
                       r'^exact strength link terminal 1/1792 168504/56334493 504/56334493$',
                       r'^zero 16 14 16 0\.0005 0 0 0 0 0 0 ',
                       r'^per slot .*terminal=7\.84433\d+e-74\)$'],
              'sampling':[r'^paired guard ppm drive latch 9\.15610209 10\.06766469 10\.06623997$',
                          r'^paired reference drive False 440\.0 -15\.1328773$',
                          r'^paired frequency final False 100\.0 -2\.3047729$',
                          r'^signed finite exposure 1 32 12\.8155260249$'],
              'pump_shape':[r'^three-turn schedules 16 minimum determinant 22528/40625 bound 93$',
                           r'^parity initial steps paths strict bound 0 93 6 64 12$',
                           r'^parity initial steps paths strict bound 1 93 6 64 12$',
                           r'^pair maximum cosine 205/221 norm 0\.7899096425$',
                           r'^pair quadrature 256 0\.7899096425$',
                           r'^900 Hz W=1e9 h=1e-21 multiplier 2\.7665366e-38$'],
              'cross_read':[r'^cross rational lower drive and end 11\.35698418 11\.35551510$',
                            r'^cross sign drift signed target -1 0\.0006 -1\.559888$',
                            r'^cross step gravity missed peak change 0\.125 1 0 ',
                            r'^cross step gravity missed peak change 0\.25 0 36 '],
              'thermal': [r'^0\.0625 0 ',r'^no-gravity 36 ',r'^100x-amplitude 12 '],
              'sdk':[r'^SDK head -115\.486819 0$',r'^SDK array 85\.790659 136\.868544$',
                     r'^SDK spot 1414\.19981 -0\.019446$',r'^SDK collector 0\.00613999046 883338\.612$',
                     r'^SDK suspension 0\.550844078 1\.44112935 86\.1253154$',r'^SDK pilots 1\.67 1\.99$',
                     r'^SDK trim 1\.2765$',r'^SDK leveling 3\.9725 -2\.5135$',r'^SDK passband 1\.3665111e-31 6\.7203977e-29$',
                     r'^SDK dither 0\.087021707 90\.877432$',r'^SDK bright 1\.4336137e-29 1\.2476949e-28$',
                     r'^SDK line 35 212 58\.882154 4\.8336e-21$',r'^SDK forward 1\.44625e-34 3\.99475e-29$',
                     r'^SDK crossings 2\.3569e-63 5\.89521e\+50$',r'^SDK read 10\.415396 9\.869672$',
                     r'^SDK tree terminal 2\.4378e-55$',r'^SDK shutter ppm 8\.163199$',
                     r'^SDK budget terminal 7\.84434e-74$',r'^SDK sample single paired -2\.303923 12\.830070$',
                     r'^SDK packet alternate False 0\.088045 -17\.024595$',
                     r'^SDK packet alternate True 0\.343393 -25\.680245$',
                     r'^SDK sum 1000 53 42 0\.0$',r'^SDK balance limited 7\.821 ',
                     r'^SDK wave nominal 0\.999820 0\.678880 0\.679592 True$',
                     r'^SDK wave far 0\.233596 0\.158612 0\.158779 False$'],
              'packet_link':[r'^energy coefficient J at scale 1e-21 1\.3025052e\+15',
                             r'^far control: child magnitude < 0\.353$',
                             r'^small 96 .* 0\.505117507 ',r'^short 96 .* 0\.816277886 '],
              'beam_swap':[r'^frozen pedestal gravity errors peak 0\.0 1 0 ',
                           r'^frozen pedestal gravity errors peak 0\.0 0 36 ',
                           r'^stage subdivisions sign signed drive 32 -1 12\.666'],
              'handoff':[r'^12100 signed multisets, counts \[1, 1, 1, 1\]',
                         r'^cap 1/1250 900 Hz disk radius necessary \(m\) > 131159200$',
                         r'^twists .* \(3, 1\) 2 \[\(1, 27, 11\), \(4, 11, 27\)\] ',
                         r'^twists .* \(Fraction\(2, 3\), 2\) 4 \[\] 6512704/31002587890625 '],
              'readout':[r'^0\.125 -2e-05 1 0 ',r'^0\.25 0\.0 0 36 ',r'^0\.25 -0\.03 1 0 '],
              'yaw':[r'^absolute differential 80 \S+ 0 ',r'^absolute frame 80 \S+ 10 '],
              'detuned':[r'^1\.0 1 0\.68 0\.67900\d+ 0\.67971\d+ ',r'^0\.05 0\.71441\d+ 0\.64701\d+'],
              'detuning_bounds':[r'^trimmed port 1 .*half-width 0\.0272979',
                                 r'^trimmed port 2 .*half-width 0\.0209293']}
    for name,patterns in checks.items():
        result = (ROOT/f'results/{name}.txt').read_text()
        for pattern in patterns:
            require(all(re.search(pattern,s,re.M) for s in (result,replay)),
                    f'Review {name}, the CPU replay and the corresponding worked example: {pattern}')
    # Follow each measured column into the claims a reader sees. Use the
    # standalone run for precision and require the same controls in the replay.
    for source in ((ROOT/'results/readout.txt').read_text(),replay):
        latch = re.search(r'^Rational slope enclosure 157 to 160, signed latch > (\S+)',source,re.M)
        flip = re.search(r'^440 urad, skew, signed target -0\.01 (\S+)',source,re.M)
        require(latch and flip and float(latch[1])>12.62 and float(flip[1])<0,
                'Check the finite detector margin and sign reversal.')
        reversed_target = f'{float(flip[1]):.3f}'
        for page in ['docs/Guide.md','docs/Readout.md','paper/Supplement.tex']:
            published = (ROOT/page).read_text().replace('−','-')
            require(reversed_target in published and '+'+reversed_target[1:] not in published,
                    f'{page} disagrees with the sign reversal control.')
    for source in ((ROOT/'results/handoff.txt').read_text(),replay):
        seeds = re.search(r'^seed 0\.68 child D \[\s*([\d.]+)\s*[+-]\S+j\s+([\d.]+)\s*[+-]\S+j',source,re.M)
        require(seeds and all(v in guide and v in (ROOT/'docs/Handoff.md').read_text()
                              and v[1:] in SUPPLEMENT.read_text() for v in seeds.groups()),
                'Review the two complex inputs across the guide, derivation and paper.')
        for page in ['docs/Handoff.md','paper/Supplement.tex']:
            matches = re.findall(r'^twists depth extras min nonzero squared defect \(3, 1\) 1 \[\] (\d+/\d+)',source,re.M)
            require(len(matches)==1 and matches[0] in (ROOT/page).read_text(),
                    f'{page} needs the exact three-cell gap.')
    # Rounded values in the paper, guide and bench protocol must track
    # the computed observables and the independent end-to-end replay.
    # The detailed numerical tables are in the technical supplement.
    paper = SUPPLEMENT.read_text()
    packet = (ROOT/'docs/PacketLink.md').read_text()
    swap = (ROOT/'docs/BeamSwap.md').read_text()
    for source in ((ROOT/'results/packet_link.txt').read_text(),replay):
        for experiment in ('nominal','far'):
            match = re.search(r'^'+experiment+r' 96 \S+ \S+ (\S+) ',source,re.M)
            require(match and all(f'{float(match[1]):.6f}'.lstrip('0') in page
                                  for page in (guide,packet,paper)),
                    f'Check the {experiment} wave overlap against the receiver table.')
        bracket = re.search(r'^real overlap > (\S+), leakage < (\S+), magnitude bounds (\S+) (\S+)$',
                            source,re.M)
        require(bracket and float(bracket[1])>=.9993 and float(bracket[2])<=.0032
                and .649<=float(bracket[3])<float(bracket[4])<=.711,
                'Review the certified receiver interval and interference allowance.')
    for source in ((ROOT/'results/beam_swap.txt').read_text(),replay):
        for setting in ('exchange','clip first','beam error'):
            row = re.search('^'+setting+r' slots .* target (\S+)$',source,re.M)
            require(row and all(f'{float(row[1]):.3f}' in page.replace('−','-')
                                for page in (paper,swap)),
                    f'Review the {setting} detector control.')
        require(re.search(r'^pair gain drift 0\.001 signed h lower 10\.855',source,re.M)
                and all('10.85' in page for page in (paper,swap)),
                'Review retention under detector gain drift.')
    sdk = (ROOT/'SDK.md').read_text()
    for source in ((ROOT/'results/pump_shape.txt').read_text(),replay):
        cap = re.search(r'^pair maximum cosine \S+ norm (\S+)',source,re.M)
        shape = (ROOT/'docs/Shape.md').read_text()
        require(cap and f'and **{float(cap[1]):.6f}**' in shape
                and all(f'{float(cap[1]):.6f}' in page for page in (paper,guide)),
                'Check the two-crossing loss bound.')
        for choice in ['False','True']:
            row = re.search(r'^path depth alternate min_width overlap log_norm 111 64 '+
                            choice+r' (\S+) \S+ (\S+)',source,re.M)
            # Eight and six printed decimals can straddle a rounding tie.
            shown = re.search(r'^SDK packet alternate '+choice+r' (\S+) (\S+)$',replay,re.M)
            require(row and shown and all(abs(float(row[i])-float(shown[i]))<=5.051e-7
                    for i in (1,2)) and shown[1] in guide and ' '.join(shown.groups()) in sdk,
                    'Review the width and loss on arm one.')
    for source in ((ROOT/'results/cross_read.txt').read_text(),replay):
        good = re.search(r'^opposing power direct \S+ simultaneous (\S+)',source,re.M)
        bad = re.search(r'^cross sign drift signed target 1 0\.0006 (\S+)',source,re.M)
        require(good and bad and float(good[1])>10 and float(bad[1])<0 and
                all(x in page.replace('−','-') for x in (good[1],bad[1]) for page in
                    (guide,paper,sdk,(ROOT/'docs/CrossRead.md').read_text())),
                'Review the simultaneous power and drift controls.')
    loaded = (ROOT/'docs/Budget.md').read_text()
    timing = (ROOT/'docs/Sampling.md').read_text()
    browser = (ROOT/'examples/budget.html').read_text()
    curves = json.loads(re.search(r'const records=(\[.*?\]);',browser,re.S)[1])
    labels = ['mesh 40 28 16','zero 16 14 16','strong 32 56 16','unloaded 32 56 16',
              'no-exchange 32 56 16']
    require(len(curves)==len(labels),'Review the loaded fork controls.')
    for source in ((ROOT/'results/budget.txt').read_text(),replay):
        for label,expected in zip(labels,curves):
            fields = next((r.split() for r in source.splitlines() if r.startswith(label+' ')),[])
            require(len(fields)==12 and list(map(float,fields[5:11]))==expected
                    and float(fields[11])<1e-10,f'Review the fork simulation {label}.')
        first = re.search(r'^ordered Gaussian integrals 32 (.*)$',source,re.M)
        require(first and len(first[1].split())==4 and
                all(abs(x/float(y)-1)<.002 for x,y in zip(curves[0][2:],first[1].split())),
                'Review the independent terminal quadrature.')
    added = sum(x*x-y*y for x,y in zip(curves[2][:2],curves[3][:2]))
    terminals = sum(x*x for x in curves[2][2:])
    require(abs(added-terminals)<3e-11 and f'{terminals*1e5:.3f}'=='3.852'
            and all('3.852' in page for page in (loaded,paper)), 'Review the child action ledger.')
    for page in (loaded,paper,guide):
        require(all(f'{r[0]:.6f}' in page for r in curves[2:4]) and '650183' in page,
                'Review the child load and exact ceiling.')
    for source in ((ROOT/'results/sampling.txt').read_text(),replay):
        for paired in ['False','True']:
            drive = re.search(r'^paired reference drive '+paired+r' 433\.436975 (\S+)',source,re.M)
            require(drive and all(f'{float(drive[1]):.6f}' in page.replace('−','-')
                                  for page in (timing,guide,paper,sdk)),
                    'Check the timing sign and the paired readout.')
    wave = (ROOT/'docs/Diffraction.md').read_text()
    shutter = (ROOT/'docs/Shutter.md').read_text()
    for source in ((ROOT/'results/diffraction.txt').read_text(),replay):
        run = re.search(r'^diffract box 32 192 18 (.*)$',source,re.M)
        require(run and len(run[1].split())==10,'Check the two-sign wave evolution.')
        fields = list(map(float,run[1].split()))
        require(0 < fields[7] < fields[1] and max(fields[-2:])<1e-10,
                'Review negative frequency and the signed charge identities.')
        for page in (paper,guide,wave):
            require(all(f'{x*1e9:.4f}' in page for x in (min(fields[3:7]),max(fields[3:7])))
                    and '14/51' in page and '2.526' in page,
                    'Review terminal range, separation and vacuum scattering term.')
    for page in (paper,guide,shutter):
        require(all(v in page.replace('−','-') for v in ('-11.285577','8.163199','8.081083')),
                'Review the shutter optimum and reversed optical target.')
    require(all('10.0167' in p and '10.808338' in p for p in (paper,shutter)),
            'Review the conditional count margin.')
    crossing = (ROOT/'docs/Crossings.md').read_text()
    speed = (ROOT/'docs/Speed.md').read_text()
    lab = (ROOT/'examples/crossings.html').read_text()
    for page in (paper,guide,crossing,sdk):
        require('0.369234493875' in page and '5.895' in page and
                ('2.357 × 10⁻⁶³' in page or r'2.357\cdot10^{-63}' in page),
                'Review the fifth-order coefficient, energy and gain.')
    for page in (paper,guide,speed):
        require('10.41539' in page,'Review mechanical motion during the shutter window.')
    for record in ((ROOT/'results/speed.txt').read_text(),replay):
        step = re.search(r'^clocked max change (\S+)',record,re.M)
        require(step and float(step[1])<.001101,'Review the clocked read refinement.')
    for n in (0,36,28):
        require(f'<td>{n} / 80</td>' in lab and f'| {n} | {n} |' in speed
                and f'& {n} & {n} &' in paper,'Review the clocked write controls.')
    line = (ROOT/'docs/Line.md').read_text()
    browser = (ROOT/'examples/line.html').read_text()
    chart = json.loads(re.search(r'const samples=(\[.*?\]);',browser)[1])
    for source in ((ROOT/'results/line.txt').read_text(),replay):
        samples = [r.split()[2:] for r in source.splitlines() if r.startswith('line sample ')]
        require(len(samples)==424 and [len(row) for row in chart]==[212,212],
                'Check the number of clocked reads.')
        for j,fields in enumerate(samples):
            word,i = divmod(j,212)
            target,level,angle = map(float,fields[4:])
            require(fields[:4]==[['15','0','1'],['3','5','0']][word]+[str(i+1)]
                    and chart[word][i]==[target,level,angle] and target in (0,1)
                    and level*(2*target-1)>10 and abs(angle-(2*target-1)*.392699082)<.001,
                    'Review the signed voltage, target and angle plotted for each write.')
        step = re.search(r'^line refinement (\S+) (\S+)',source,re.M)
        require(step and float(step[1])<.021113 and float(step[2])<3e-13,
                'Review the line refinement.')
    for a,b in ((0,0),(76,80),(180,144)):
        require(f'| {a} | {b} |' in line and f'& {a} & {b} &' in paper and
                f'<td>{a+b}</td>' in browser,'Review the two additions and both failure controls.')
    for page in (line,paper,guide):
        require('0.7181' in page and '148.38' in page and '4.834' in page,
                'Review the position margin, light budget and model risk.')
    for page in (paper,guide,sdk,(ROOT/'docs/Transfer.md').read_text()):
        require(('1.447 × 10⁻³⁴' in page or r'1.447\cdot10^{-34}' in page) and
                ('3.995 × 10⁻²⁹' in page or r'3.995\cdot10^{-29}' in page) and
                ('4.613 × 10⁻²⁹' in page or r'4.613\cdot10^{-29}' in page),
                'Review energy interference and angular transfer.')
    mounts = (ROOT/'docs/Mounts.md').read_text()
    lab = (ROOT/'examples/mounts.html').read_text()
    bright = (ROOT/'docs/Bright.md').read_text()
    for source in ((ROOT/'results/mounts.txt').read_text(),replay):
        rows = [r.split()[2:] for r in source.splitlines() if r.startswith('mount word ')]
        require(len(rows)==16,'Check all sixteen mechanical input settings.')
        for i,row in enumerate(rows):
            require(len(row)==11 and row[0]==f'{i:04b}','Check the mechanical input order.')
            a,b,c,d = map(int,row[0])
            parent = 1-a*b
            left,right = 1-parent*c,1-parent*d
            targets = (parent,left,right,1-left,1-right)
            require(min(map(float,row[1:6]))>10.41539 and
                    all(abs(float(x)-(2*y-1)*.392699082)<.001 for x,y in zip(row[6:],targets)),
                    'Check the latch and absolute angle at every load.')
        for rate,limit in [(100,.001366),(1,.005573)]:
            step = re.search(rf'^mount refinement {rate} 0\.125 (\S+)',source,re.M)
            require(step and float(step[1])<limit,'Review the mount time step.')
    for label,signs,misses in [('Nominal',0,0),('Gravity off',36,36),('Soft',0,80)]:
        require(f'| {signs} | {misses} |' in mounts and f'& {signs} & {misses} &' in paper
                and f'<td>{label}</td><td>{signs}</td><td>{misses}</td>' in lab,
                'Review sign errors separately from the reusable angle test.')
    for page in (mounts,paper):
        require(all(x in page for x in ('4.1736','0.60','0.7086','0.005573')),
                'Review mount inertia, ballast torque, margin and refinement.')
    for page in (mounts,paper,guide,sdk):
        require('0.087022' in page,'Review the mechanical transfer at five millihertz.')
    for page in (bright,paper,guide):
        require('3.350900294161' in page and '3.350900294162' in page,
                'Review the angular response interval.')
    for page in (bright,paper,guide,sdk):
        require('1.248 × 10⁻²⁸' in page or r'1.248\cdot10^{-28}' in page,
                'Review the bound relative to the translated pump difference.')
    intro = (ROOT/'README.md').read_text()
    article = PAPER.read_text()
    for plate in ('balance','readout','handoff'):
        name = f'figures/{plate}.png'
        require(f'](paper/{name})' in intro and all('{'+name+'}' in tex for tex in (article,paper)),
                f'Check the shared bench illustration {name}.')
    for source in ((ROOT/'results/head.txt').read_text(),replay):
        # Only the local fixed pair is installed. The two settings are b=+0.2 and -0.2.
        model = re.search(r'^head model (.+)$',source,re.M)
        torque = .2*float(model[1].split()[5])
        angle = torque*1e-12/1e-5
        spot_nm = 2*.05*angle*1e9
        for page in (intro,article,paper):
            require(all(x in page.replace('−','-') for x in
                        (f'{torque:.3f}',f'{angle*1e6:.3f}',f'{spot_nm:.1f}',f'{2*abs(spot_nm):.0f} nm')),
                    'Check the torque, angle, signed half-difference and full optical separation.')
    sight = (ROOT/'docs/Head.md').read_text()
    lab = (ROOT/'examples/head.html').read_text()
    for page in (paper,guide,sdk,(ROOT/'docs/Array.md').read_text(),lab):
        require('85.79065902' in page and '136.86854445' in page,
                'Check the four-amplitude and finite-patch error ceilings.')
    require(137*4*.075*1.37e-7 < 2*3.14159*900*1e-9 and '1.37 × 10⁻⁷' in (ROOT/'docs/Array.md').read_text()
            and r'1.37\,10^{-7}' in paper,
            'Check the one nanosecond phase tolerance.')
    for page in (article,paper,guide,sight):
        require(all(x in page for x in ('115.487','3.30','148.5088')),
                'Check the one-sided pull, direct torque bound and mirror mass.')
    # The article reports the loaded trials. The supplement retains the
    # full tables for all runs, including wrong signs and latch voltages.
    for label,misses,low in [('Equal, gravity on',0,0),('Equal, intersite gravity off',36,36),
                             ('All upper, gravity on',28,44),('All lower, gravity on',36,52)]:
        require(f'{label} & {misses} & {low} &' in article,
                'Check the sign convention and failure counts in the main paper.')
    for label,a,b in [('Nominal',0,0),('No intersite gravity',76,80),('Adverse shutter delay',180,144)]:
        require(f'{label} & {a} & {b}' in article,'Review the main paper carry controls.')
    for claim in (r'2.357\cdot10^{-63}', '0.369234493875','97.23273','58.88','108,544'):
        require(claim in article and claim in paper,'Check the shared quantitative claim '+claim)
    for b,on,count,low in [('+1','On',28,44),('0','On',0,0),('0','Off',36,36),('−1','On',36,52)]:
        symbol = b if b=='0' else '$'+b.replace('−','-')+'$'
        require(f'| {b} | {on} | {count} | {count} | {low} |' in sight and
                f'{symbol} & {on.lower()} & {count} & {count} & {low} &' in paper and
                f'<td>{b}</td><td>{on}</td><td>{count}</td><td>{low}</td>' in lab,
                'Check the bracket reversals and the gravity-off trial.')
    rows = json.loads(re.search(r'^const rows=(.+)$',lab,re.M)[1])
    require(rows[1][0]==.15 and rows[1][2]<.075**2 and rows[1][-1]<137,
            'Check field norm and inverse gain at s=0.15.')
    for source in ((ROOT/'results/array.txt').read_text(),replay):
        disks = re.findall(r'^array disk (.+)$',source,re.M)
        require([' '.join([str(float(row[0]))]+[f'{v:.10g}' for v in row[1:]]) for row in rows]==disks,
                'Refresh the array from the SDK at each size.')
    for source in ((ROOT/'results/head.txt').read_text(),replay):
        words = re.findall(r'^head trial 0 76 word ([01]{4}) (.+)$',source,re.M)
        require([label for label,_ in words]==[format(i,'04b') for i in range(16)],
                'Check the companion bits for the suspended mirror.')
        for label,raw in words:
            a,b,u,v=map(int,label)
            y=1-a*b
            left,right=1-y*u,1-y*v
            angles=[(2*bit-1)*0.3926990817 for bit in (y,left,right,1-left,1-right)]
            row=list(map(float,raw.split()))
            require(len(row)==10 and min(row[:5])>17 and
                    max(abs(x-z) for x,z in zip(row[5:],angles))<.001,
                    'Check the loaded mirror trial for '+label)
    moving = (ROOT/'docs/Moving.md').read_text()
    receiver = (ROOT/'examples/receiver.html').read_text()
    disk = (ROOT/'docs/Collector.md').read_text()
    for page in (paper,guide,moving):
        require('8.42' in page and '9.431' in page,'Check both geometric pointing bounds.')
    for page in (paper,sdk,moving):
        require('1414.2' in page and '0.019446' in page,'Check both spot readings.')
    for page in (paper,guide,disk,sdk,receiver):
        require('883,338.61' in page,'Check the disk half-energy radius.')
    for page in (paper,disk):
        require(all(x in page for x in ('0.499999999984163','0.500000000025437','0.6181')),
                'Review the two sides of the disk threshold and the short window.')
    require('45 & 0 & 20 & 0 & 0 & 72' in paper and
            '| 45° | 0 | 20 | Off | On | 0 | 0 | 72 |' in moving and
            '<td>Shake alone</td><td>45°</td><td>72</td><td>0</td>' in receiver,
            'Review the distinction between a low latch and a missed level.')
    for source in ((ROOT/'results/moving.txt').read_text(),replay):
        words = re.findall(r'^moving word ([01]{4}) (.+)$',source,re.M)
        require([label for label,_ in words]==[format(i,'04b') for i in range(16)],
                'Check that all companion settings are present.')
        trials = [list(map(float,row.split())) for _,row in words]
        require('const trials='+json.dumps(trials)+'\n' in receiver,
                'Refresh the browser table from the recorded moving poses.')
        for (label,_),row in zip(words,trials):
            a,b,u,v=map(int,label)
            parent=1-a*b
            left,right=1-parent*u,1-parent*v
            expected=[parent,left,right,1-left,1-right]
            require(len(row)==10 and min(row[:5])>17 and
                    all(abs(x-(2*bit-1)*0.3926990817)<.001 for x,bit in zip(row[5:],expected)),
                    'Check the parent, both children and their loads for '+label)
        for angle,limit in [('45',.000372),('0.04',3.67e-8)]:
            data=re.search(r'^moving convergence '+re.escape(angle)+r' 2048 (\S+)',source,re.M)
            require(data and 0<=float(data[1])<limit,'Check voltage convergence.')
    fiber = (ROOT/'docs/Suspension.md').read_text()
    pilot = (ROOT/'docs/Arrival.md').read_text()
    clock = (ROOT/'examples/suspension.html').read_text()
    for source in ((ROOT/'results/suspension.txt').read_text(),replay):
        mesh = re.search(r'^fiber mesh 512 \S+ \S+ (\S+)',source,re.M)
        require(mesh and 0<=float(mesh[1])<1e-8,'Review the independent beam mesh.')
        for sign,gravity,label,n in [(0,1,'0',0),(1,1,'+60',28),(-1,1,'−60',36),(0,0,'0',36)]:
            row = re.search(rf'^fiber frozen {sign} {gravity} {n} {n} (\S+)',source,re.M)
            status = 'On' if gravity else 'Off'
            require(row and (float(row[1])>10 if n==0 else float(row[1])<0) and
                    f'<td>{label} µrad</td><td>{status}</td><td>{n}</td>' in clock,
                    'Review the spring setting on the vertical stations.')
    require('Misses & 0 & 28 & 36 & 36' in paper and 'spoils 28 writes' in fiber,
            'Check the interpretation of the frozen controls.')
    for source in ((ROOT/'results/pilots.txt').read_text(),replay):
        row = re.search(r'^pilot derivative 0\.002 (\S+) (\S+) (\S+)',source,re.M)
        require(row and abs(float(row[1])+.378605694)<1e-9 and
                abs(float(row[2])-1.84159e-7)<1e-12 and abs(float(row[3]))<2e-12,
                'Compare fixed, central and four-patch arrival controls.')
    for page in (fiber,guide,paper,sdk,clock):
        require('86.13' in page,'Check the predicted 1 nm shake response.')
    for page in (pilot,guide,paper,sdk,clock):
        require('1.671' in page,'Review timing interpolation and its error.')
    for page in (pilot,paper,sdk):
        require('1.99 ns' in page,'Check the four timing offsets.')
    for page in (paper,pilot,guide):
        require('3.661 × 10⁻²⁹' in page or r'3.661\cdot10^{-29}' in page,
                'Review the differential reading including pilot energy.')
    level = (ROOT/'docs/Leveling.md').read_text()
    panel = (ROOT/'examples/leveling.html').read_text()
    band = (ROOT/'docs/Passband.md').read_text()
    for source in ((ROOT/'results/leveling.txt').read_text(),replay):
        grad = re.search(r'^level gradient pNm (\S+)',source,re.M)
        require(grad and 0<=float(grad[1])<1e-9,'Check the potential gradient against pair forces.')
        for t,trim,n in [(3,1,0),(60,1,36),(-60,1,28),(60,0,0)]:
            row = re.search(rf'^level trial {t} {trim} 1 0\.125 {n} {n} (\S+)',source,re.M)
            require(row and (float(row[1])>10 if n==0 else float(row[1])<0),
                    'Check signed latch levels in the tilted run.')
            label = str(t).replace('-','−')
            tex = str(t) if t>=0 else '$'+str(t)+'$'
            require(f'| {label} | {trim} | On | {n} | {n} |' in level and
                    f'{tex} & {trim} & On & {n} & {n} &' in paper and
                    f'<td>{label} µrad</td><td>{trim} mg</td><td>{n}</td>' in panel,
                    'Review the tilt and mass controls in the paper and browser.')
        for t,n,cap in [(3,0,.004698),(60,36,.003727)]:
            step = re.search(rf'^level refinement {t} 0\.25 (\S+)',source,re.M)
            require(step and float(step[1])<cap and
                    re.search(rf'^level trial {t} 1 1 0\.25 {n} {n} ',source,re.M),
                    'Review the time refinement under tilt.')
    for page in (level,paper,guide,sdk):
        require('3.9725' in page and '1.2765' in page,'Review the torque reserve after installation.')
    for page in (level,paper):
        require(all(v in page for v in ('4.081','5.884','10.612','19.8625','2.529','776')),
                'Review alignment, fiber loading and acceleration limits.')
    for page in (paper,band):
        require('2.38905609893065' in page and '2.38905609893066' in page and
                ('5.174 × 10⁻¹⁶' in page or r'5.174\cdot10^{-16}' in page),
                'Review sidelobe variation and complementary energy gains.')
    for page in (paper,band,guide,sdk):
        require(('1.367 × 10⁻³¹' in page or r'1.367\cdot10^{-31}' in page) and
                ('6.721 × 10⁻²⁹' in page or r'6.721\cdot10^{-29}' in page),
                'Review the slope and total variation estimates.')
    for value in ('0.678880','0.679592','0.233596','0.999820','7.821','13.039'):
        require(value in sdk and value in paper, f'Review the SDK example for {value}.')
    # The SDK guide owns the command list. The README contains the quick start.
    for term in ('gravity-computer add 5 3','gravity-computer balance --clip-first',
                 'gravity-computer wave --length-m 1e13','gravity-computer packet 111 --fixed',
                 'gravity-computer budget --json','gravity-computer sample --single',
                 'gravity-computer tree --json','gravity-computer shutter',
                 'gravity-computer crossings --json','gravity-computer read',
                 'gravity-computer line --words 2 --json','gravity-computer forward',
                 'gravity-computer dither --json','gravity-computer bright',
                 'gravity-computer leveling --json','gravity-computer passband --seconds 3600',
                 'gravity-computer suspension --json','gravity-computer pilots --delays-ns 1 2 3 4',
                 'gravity-computer spot --incidence-deg 0','gravity-computer collector --json',
                 'gravity-computer head --imbalance 0','gravity-computer array --size .15 --json'):
        require(all(term in document for document in (sdk,paper)),
                f'Review the installed command {term}.')
    for term in ('gravity-computer head --imbalance 0','gravity-computer add 5 3'):
        require(term in intro, 'Review the README quick start.')
    print('Checked the carry records and selected mechanical and wave controls.')


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--build',action='store_true',help='compile TeX twice with input fingerprint')
    args = parser.parse_args()
    if args.build:
        build()
    links()
    inventory()
    evidence()
    verify_pdf(PDF)
    verify_pdf(SUPPLEMENT.with_suffix('.pdf'), SUPPLEMENT)
    print('The paper and supplement match their TeX sources and figures.')
