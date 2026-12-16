"""
Marked-up manuscript: the current manuscript with every change against an
earlier version shown in place.

    python scripts/make_marked_up.py OLD.docx NEW.docx OUT.docx

Inserted text is highlighted in yellow. Deleted text is kept, struck through
and red. Paragraphs and table cells are aligned first, then compared word by
word, and each word keeps the formatting of the run it came from.
"""
import copy
import difflib
import re
import sys

from docx import Document
from docx.oxml import OxmlElement
from docx.oxml.ns import qn

W = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"


def text_of(el):
    return "".join(t.text or "" for t in el.iter(W + "t"))


def tokens(p):
    """(word, rPr) for every word and space of a paragraph, in order."""
    out = []
    for r in p.iter(W + "r"):
        rpr = r.find(W + "rPr")
        for t in r.findall(W + "t"):
            for tok in re.findall(r"\s+|[^\s]+", t.text or ""):
                out.append((tok, rpr))
    return out


def make_run(text, rpr, kind):
    r = OxmlElement("w:r")
    pr = copy.deepcopy(rpr) if rpr is not None else OxmlElement("w:rPr")
    for tag in ("w:highlight", "w:strike", "w:color"):
        for old in pr.findall(qn(tag)):
            pr.remove(old)
    if kind == "ins":
        h = OxmlElement("w:highlight"); h.set(qn("w:val"), "yellow"); pr.append(h)
    elif kind == "del":
        s = OxmlElement("w:strike"); pr.append(s)
        c = OxmlElement("w:color"); c.set(qn("w:val"), "C00000"); pr.append(c)
    r.append(pr)
    t = OxmlElement("w:t"); t.text = text; t.set("{http://www.w3.org/XML/1998/namespace}space", "preserve")
    r.append(t)
    return r


def rebuild(p, pieces):
    """Replace the runs of paragraph p by pieces = [(text, rPr, kind)], merging neighbours."""
    for child in list(p):
        if child.tag != W + "pPr":
            p.remove(child)
    merged = []
    for text, rpr, kind in pieces:
        if merged and merged[-1][1] is rpr and merged[-1][2] == kind:
            merged[-1][0] += text
        else:
            merged.append([text, rpr, kind])
    for text, rpr, kind in merged:
        p.append(make_run(text, rpr, kind))


def diff_paragraph(old_p, new_p):
    a, b = tokens(old_p), tokens(new_p)
    sm = difflib.SequenceMatcher(None, [t for t, _ in a], [t for t, _ in b], autojunk=False)
    pieces = []
    for op, i1, i2, j1, j2 in sm.get_opcodes():
        if op in ("delete", "replace"):
            pieces += [(t, f, "del") for t, f in a[i1:i2]]
        if op in ("insert", "replace"):
            pieces += [(t, f, "ins") for t, f in b[j1:j2]]
        if op == "equal":
            pieces += [(t, f, None) for t, f in b[j1:j2]]
    rebuild(new_p, pieces)


def mark_whole(p, kind):
    rebuild(p, [(t, f, kind) for t, f in tokens(p)])


def pair_up(olds, news):
    """Pair changed blocks of one replace region by similarity, keeping order."""
    pairs, j0 = [], 0
    for o in olds:
        best, bj = 0.0, None
        for j in range(j0, len(news)):
            if o.tag != news[j].tag:
                continue
            ratio = difflib.SequenceMatcher(None, text_of(o), text_of(news[j]), autojunk=False).quick_ratio()
            if ratio > best:
                best, bj = ratio, j
        if bj is not None and best > 0.5:
            pairs.append((o, news[bj])); j0 = bj + 1
        else:
            pairs.append((o, None))
    return pairs


def diff_table(old_t, new_t):
    orow, nrow = old_t.findall(W + "tr"), new_t.findall(W + "tr")
    same_shape = len(orow) == len(nrow) and all(
        len(a.findall(W + "tc")) == len(b.findall(W + "tc")) for a, b in zip(orow, nrow))
    if not same_shape:
        for p in new_t.iter(W + "p"):
            mark_whole(p, "ins")
        return
    for a, b in zip(orow, nrow):
        for ca, cb in zip(a.findall(W + "tc"), b.findall(W + "tc")):
            if text_of(ca) != text_of(cb):
                pa, pb = ca.findall(W + "p"), cb.findall(W + "p")
                if len(pa) == len(pb) == 1:
                    diff_paragraph(pa[0], pb[0])
                else:
                    for p in pb:
                        mark_whole(p, "ins")


def main():
    old, new, out = sys.argv[1:4]
    od, nd = Document(old), Document(new)
    ob = [e for e in od.element.body if e.tag in (W + "p", W + "tbl") and text_of(e).strip()]
    nb = [e for e in nd.element.body if e.tag in (W + "p", W + "tbl") and text_of(e).strip()]
    sm = difflib.SequenceMatcher(None, [text_of(e) for e in ob], [text_of(e) for e in nb], autojunk=False)
    n_changed = n_new = n_gone = 0
    for op, i1, i2, j1, j2 in sm.get_opcodes():
        if op == "equal":
            continue
        olds, news = ob[i1:i2], nb[j1:j2]
        matched = set()
        anchor = news[0] if news else (nb[j1] if j1 < len(nb) else None)
        for o, n in pair_up(olds, news):
            if n is None:                      # removed block: keep it, struck through
                gone = copy.deepcopy(o)
                for p in ([gone] if gone.tag == W + "p" else list(gone.iter(W + "p"))):
                    mark_whole(p, "del")
                (anchor.addprevious(gone) if anchor is not None else nd.element.body.append(gone))
                n_gone += 1
            else:
                matched.add(id(n))
                (diff_table if n.tag == W + "tbl" else diff_paragraph)(o, n)
                n_changed += 1
        for n in news:
            if id(n) not in matched:           # new block
                for p in ([n] if n.tag == W + "p" else list(n.iter(W + "p"))):
                    mark_whole(p, "ins")
                n_new += 1
    nd.save(out)
    print(f"{out}: {n_changed} blocks changed, {n_new} added, {n_gone} removed")


if __name__ == "__main__":
    main()
