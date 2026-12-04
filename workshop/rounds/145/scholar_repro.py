"""Round 145 (scholar), referee item 3: the Reproduction block as one runnable command.
Fetches the six arXiv e-prints into OUTDIR (one new subdirectory per paper), unpacks them (gzip of one .tex,
or tar.gz for 2112.15587v2: only the named member is read, nothing is extracted to disk by path), writes the
.tex under the fixed names below, then runs rounds/141/scholar_chain.py on each with the cited labels and one
planted wrong number per file (the control), plus the Fosse repo copy. Downloaded files are data only.
usage: .venv/bin/python -I workshop/rounds/145/scholar_repro.py OUTDIR [--no-fetch]
  --no-fetch: reuse OUTDIR/<id>/e.src already present."""
import gzip, io, os, subprocess, sys, tarfile, time, urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
CHAIN = os.path.join(REPO, 'workshop', 'rounds', '141', 'scholar_chain.py')
FOSSE = os.path.join(REPO, 'research', 'literature', 'sources', '2112.08129v2-fosse-combinatorial-tilting-mutation.tex')
# arXiv id -> (tex name written, tar member or None, labels; the LAST one is the planted wrong number)
PAPERS = {
    '2112.15587v2': ('lmr.tex', 'FuchsianNakayamaCategory.tex',
                     ['classification-of-Fuchsian-nakayama-cat=6.3', 'conj:257 and 266 and 2311(derived version)=5.7',
                      'classification-of-Fuchsian-nakayama-cat=6.4']),
    'math/0611532v1': ('ldlp.tex', None, ['thm:3=3', 'thm:3=4']),
    '1509.07828v1': ('bj.tex', None, ['thm:props=2.2', 'thm:main=3.1', 'thm:main=3.2']),
    '0708.3914v1': ('bergh.tex', None, ['thm3.1=3.1', 'thm3.1=3.2']),
    '1803.06715v2': ('ai.tex', None, ['thm:hypersurfaces=2.1', 'thm:closed=3.9', 'thm:closed=3.8']),
    '1205.2552v1': ('bw.tex', None, []),  # quoted at l. 421 only (no theorem number checked)
}
FOSSE_LABELS = ['theorem:mainResult=3.1', 'obs:mutationTriangle=4.2', 'thm:mutationAssumptions=4.3',
                'lemma:projres=4.5', 'thm:mutationAssumptions=4.4']


def main():
    out = os.path.abspath(sys.argv[1]); fetch = '--no-fetch' not in sys.argv
    runs = [(FOSSE, FOSSE_LABELS)]
    for aid, (name, member, labels) in PAPERS.items():
        d = os.path.join(out, 'src_' + aid.replace('/', '_')); os.makedirs(d, exist_ok=True)
        e = os.path.join(d, 'e.src')
        if fetch:
            req = urllib.request.Request('https://arxiv.org/e-print/' + aid, headers={'User-Agent': 'literature-check'})
            open(e, 'wb').write(urllib.request.urlopen(req, timeout=60).read()); time.sleep(3)
        raw = gzip.decompress(open(e, 'rb').read())
        if member:
            with tarfile.open(fileobj=io.BytesIO(raw)) as t:
                raw = t.extractfile(member).read()
        tex = os.path.join(d, name); open(tex, 'wb').write(raw)
        print(f"{aid}: {tex} ({len(raw.splitlines())} lines)")
        if labels:
            runs.append((tex, labels))
    m = nm = 0
    for tex, labels in runs:
        r = subprocess.run([sys.executable, '-I', CHAIN, tex] + labels, capture_output=True, text=True)
        print(r.stdout, end=''); m += r.stdout.count(' MATCH') - r.stdout.count('NO MATCH'); nm += r.stdout.count('NO MATCH')
    print(f'total: {m} MATCH, {nm} NO MATCH (expected 12, 6)')


if __name__ == '__main__':
    main()
