"""Round 147 (scholar): reproduction of the two (W) sub-step citations as one command.
Fetches into OUTDIR (one new subdirectory per paper) the arXiv e-prints of Pollitz 1912.12009v2 (tar.gz; only
member main.tex is read, nothing is extracted by path) and Hashimoto-Yang 2306.14523v1 (gzip of one .tex),
runs rounds/147/scholar_chain2.py on the cited labels with one planted wrong number per paper (the control),
then, if pdftotext is installed, fetches arXiv's compiled PDFs and prints the lines carrying the cited numbers
(an independent check of the counter arithmetic). Downloaded files are data only.
usage: .venv/bin/python -I workshop/rounds/147/scholar_repro.py OUTDIR [--no-fetch]"""
import gzip, io, os, shutil, subprocess, sys, tarfile, time, urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
CHAIN = os.path.join(HERE, 'scholar_chain2.py')
# id -> (tar member or None, labels (LAST = planted wrong number), strings looked for in the PDF text;
# the last HY string is the planted one: 3.6 is the number arXiv's LaTeXML HTML prints, expected MISSING)
PAPERS = {
    '1912.12009v2': ('main.tex', ['unstable=5.2.4', 'cx=4.2.9', 'regseq=5.2.1', 'c:cx=4.2.8', 'cx=4.2.8'],
                     ['Theorem 5.2.4. Assume (Q, n, k) is local', '4.2.9. Let M and N be objects',
                      '5.2.1. Assume that f is a Q-regular sequence']),
    '2306.14523v1': (None, ['main.thm=3.8', 'main.cor=3.9', 'Krull.lem=3.3', 'main.thm=3.6'],
                     ['Theorem 3.8. Let R =', 'Theorem 3.6. Let R =']),
}


def get(url, path):
    req = urllib.request.Request(url, headers={'User-Agent': 'literature-check'})
    open(path, 'wb').write(urllib.request.urlopen(req, timeout=60).read()); time.sleep(4)


def main():
    out = os.path.abspath(sys.argv[1]); fetch = '--no-fetch' not in sys.argv
    m = nm = 0
    for aid, (member, labels, pdfwant) in PAPERS.items():
        d = os.path.join(out, 'src_' + aid); os.makedirs(d, exist_ok=True)
        e = os.path.join(d, 'e.src')
        if fetch:
            get('https://arxiv.org/e-print/' + aid, e)
        raw = gzip.decompress(open(e, 'rb').read())
        if member:
            with tarfile.open(fileobj=io.BytesIO(raw)) as t:
                raw = t.extractfile(member).read()
        tex = os.path.join(d, 'paper.tex'); open(tex, 'wb').write(raw)
        r = subprocess.run([sys.executable, '-I', CHAIN, tex] + labels, capture_output=True, text=True)
        print(f'{aid}:'); print(r.stdout, end='')
        m += r.stdout.count(': MATCH'); nm += r.stdout.count('NO MATCH')
        if shutil.which('pdftotext'):
            p = os.path.join(d, 'paper.pdf')
            if fetch:
                get('https://arxiv.org/pdf/' + aid, p)
            txt = subprocess.run(['pdftotext', '-layout', p, '-'], capture_output=True, text=True).stdout
            flat = ' '.join(txt.split())
            for w in pdfwant:
                print(f'  PDF {"FOUND" if w in flat else "MISSING"}: {w!r}')
    print(f'total: {m} MATCH, {nm} NO MATCH (expected 7, 2); PDF lines: expected 4 FOUND, 1 MISSING')


if __name__ == '__main__':
    main()
