"""
Resolve [[REF:phrase]] markers in a markdown file to "p. X, line Y" using the
line-numbered PDF of the manuscript (exported from Word).

    python scripts/line_refs.py manuscript_with_line_numbers.pdf letter_template.md letter.md

The phrase must occur exactly once in the PDF text. The reference points at
the line on which the phrase starts.
"""
import re
import subprocess
import sys


def index(pdf):
    pages = subprocess.run(["pdftotext", "-layout", pdf, "-"], capture_output=True, text=True).stdout.split("\f")
    text, where = "", []
    for pno, page in enumerate(pages, 1):
        for raw in page.split("\n"):
            m = re.match(r"^\s*(\d+)\s{2,}(\S.*)$", raw)
            if not m:
                continue
            chunk = re.sub(r"\s+", " ", m.group(2)).strip() + " "
            where += [(pno, int(m.group(1)))] * len(chunk)
            text += chunk
    return text, where


def main():
    pdf, src, dst = sys.argv[1:4]
    text, where = index(pdf)
    missing = []

    def repl(m):
        phrase = re.sub(r"\s+", " ", m.group(1)).strip()
        n = text.count(phrase)
        if n != 1:
            missing.append(f"{n} matches: {phrase}")
            return "p. ?, line ?"
        page, line = where[text.index(phrase)]
        return f"p. {page}, line {line}"

    out = re.sub(r"\[\[REF:(.+?)\]\]", repl, open(src).read(), flags=re.S)
    if missing:
        sys.exit("unresolved references:\n  " + "\n  ".join(missing))
    open(dst, "w").write(out)
    n = len(re.findall(r"p\. \d+, line \d+", out))
    print(f"{dst}: {n} references resolved")


if __name__ == "__main__":
    main()
