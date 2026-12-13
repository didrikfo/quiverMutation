"""Round 153, scholar: number and statement checks for the MCM realisability sources (H-033 / T8).

Usage:  timeout 10m .venv/bin/python -I workshop/rounds/153/scholar_mcm.py OUTDIR [--no-fetch]

Fetches the compiled arXiv PDFs of Bergh 0708.3914v1, Bergh-Jorgensen 1509.07828v1 and Burke-Walker
1205.2552v1 into OUTDIR (one new directory per paper; sleeps 9 s between requests), runs `pdftotext -layout`,
and checks:
  FOUND/MISSING  each cited "Number. first words" string (true numbers must be FOUND; planted wrong numbers,
                 marked PLANT, must be MISSING);
  WORDS          whether the statement of each realisation theorem (header to "Proof") contains the words
                 'indecomposable' or 'graded' (the submission's absence claim rests on exactly these two regexes,
                 matched after joining line breaks).
Needs curl and pdftotext.  Downloaded files are only read as text, never executed.
"""
import os, re, subprocess, sys, time

PAPERS = {"0708.3914v1": "bergh", "1509.07828v1": "bj", "1205.2552v1": "bw"}

CHECKS = [  # (paper, string, expected)
    ("0708.3914v1", "Corollary 2.3. Every closed homogeneous variety", True),
    ("0708.3914v1", "Theorem 2.2. Let", True),
    ("0708.3914v1", "Theorem 3.1. If for an A-module M", True),
    ("0708.3914v1", "Corollary 3.2. The projective variety of a complete indecomposable MCM", True),
    ("0708.3914v1", "Corollary 2.4. Every closed homogeneous variety", False),          # PLANT
    ("1509.07828v1", "Definition 2.1. Let M and N be finitely generated", True),
    ("1509.07828v1", "Theorem 2.2. The following hold", True),
    ("1509.07828v1", "Theorem 3.1. Let W be a subspace of V", True),
    ("1509.07828v1", "Theorem 4.2. Let C be any cone", True),
    ("1509.07828v1", "Theorem 5.1. Suppose that V = W1", True),
    ("1509.07828v1", "Corollary 5.2. Suppose that W and W", True),
    ("1509.07828v1", "Theorem 5.2. Suppose that W and W", False),                        # PLANT
    ("1205.2552v1", "Theorem 8.3. Let Q be a Noetherian ring of finite Krull dimension", True),
    ("1205.2552v1", "Theorem 9.3. Let Q be a Noetherian ring of finite Krull dimension", False),  # PLANT
]

STATEMENTS = [  # (paper, header) -> statement text from header to the next "Proof"
    ("0708.3914v1", "Corollary 2.3."),
    ("1509.07828v1", "Theorem 4.2."),
    ("1509.07828v1", "Corollary 5.2."),
    ("1205.2552v1", "Theorem 8.3."),
    ("0708.3914v1", "Corollary 3.2."),   # positive control: its statement does say 'indecomposable'
]


def norm(s):
    return re.sub(r"\s+", " ", s)


def fetch(out, ident):
    d = os.path.join(out, "pdf_" + ident)
    os.makedirs(d, exist_ok=True)
    pdf = os.path.join(d, ident + ".pdf")
    subprocess.run(["curl", "-sL", "https://arxiv.org/pdf/" + ident, "-o", pdf], check=True)
    time.sleep(9)
    return pdf


def text(out, ident, do_fetch):
    d = os.path.join(out, "pdf_" + ident)
    pdf = os.path.join(d, ident + ".pdf")
    if do_fetch or not os.path.exists(pdf):
        pdf = fetch(out, ident)
    txt = pdf[:-4] + ".txt"
    subprocess.run(["pdftotext", "-layout", pdf, txt], check=True)
    return norm(open(txt, encoding="utf-8", errors="replace").read())


def main():
    out = sys.argv[1]
    do_fetch = "--no-fetch" not in sys.argv
    os.makedirs(out, exist_ok=True)
    T = {i: text(out, i, do_fetch) for i in PAPERS}
    bad = 0
    for ident, s, want in CHECKS:
        got = norm(s) in T[ident]
        tag = ("FOUND" if got else "MISSING") + ("" if want else "  (PLANT)")
        ok = got == want
        bad += not ok
        print(f"{'ok ' if ok else 'BAD'} {PAPERS[ident]:5s} {tag:18s} {s}")
    for ident, head in STATEMENTS:
        t = T[ident]
        i = t.find(head)
        j = t.find("Proof", i)
        if j < 0 or j - i > 800:
            j = i + 800
        st = t[i:j] if i >= 0 else ""
        w = sorted(set(m.lower() for m in re.findall(r"indecompos\w*|graded", st, re.I)))
        print(f"WORDS {PAPERS[ident]:5s} {head:16s} len={len(st):4d} hits={w or 'none'}")
    print("all expectations met" if bad == 0 else f"{bad} expectation(s) failed")


if __name__ == "__main__":
    main()
