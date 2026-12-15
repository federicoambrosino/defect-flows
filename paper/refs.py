r"""
refs.py -- paper references by LaTeX label.

The code never writes an equation number. Claims cite labels (`paper=` in @claim), and texts write \eqref{label}
or \ref{label}; both are resolved against paper/labels.json, which paper/extract_labels.py writes from the paper's
.tex and .aux. The browser does the same for live output (web/app.js, function refs).
"""
import json, os, re

HERE = os.path.dirname(os.path.abspath(__file__))
LABELS_JSON = os.path.join(HERE, "labels.json")
REF = re.compile(r"\\(eqref|ref)\s*\{([^}]*)\}")            # the .aux writes "\ref {label}"
_cache = {}

def load(path=LABELS_JSON):
    if path not in _cache:
        with open(path, encoding="utf-8") as f:
            _cache[path] = json.load(f)
    return _cache[path]

def labels():
    return load()["labels"]

def number(label):
    v = labels().get(label)
    return v["number"] if v else None

def refs_in(*texts):
    """labels referenced by \\eqref / \\ref in the given strings"""
    out = []
    for t in texts:
        if isinstance(t, str):
            out += [m.group(2) for m in REF.finditer(t)]
    return out

def _one(m, math, link):
    kind, lab = m.group(1), m.group(2)
    n = number(lab)
    shown = (f"({n})" if kind == "eqref" else n) if n else f"[{lab}?]"
    if math:
        return r"\text{" + shown + "}"
    return link(lab, shown) if link else shown

TEXT_MACROS = [(r"\\CPTD\b\s*", "chiral defect"), (r"\\cite\s*\{[^}]*\}", ""), (r"\\(minastirith|sauroneye|boldmath|unboldmath)\b\s*", ""),
               (r"\\\\(\[[^]]*\])?", " "), (r"\\ |~", " "), (r"(?<!-)--(?!-)", "–")]

def prose(s):
    """the text of a caption or a title of the paper, without the LaTeX commands KaTeX does not see ($...$ is kept)"""
    parts = re.split(r"((?<!\\)\$(?:[^$\\]|\\.)*\$)", s or "")
    for i in range(0, len(parts), 2):
        for pat, new in TEXT_MACROS:
            parts[i] = re.sub(pat, new, parts[i])
    return re.sub(r" +([.,;])", r"\1", re.sub(r"\s+", " ", "".join(parts))).strip()

def resolve(s, math=False, link=None):
    """replace \\eqref{l} by (n) and \\ref{l} by n. In a text, $...$ spans are maths; link(label, shown) -> html"""
    if not isinstance(s, str) or "\\" not in s:
        return s
    if math:
        return REF.sub(lambda m: _one(m, True, None), s)
    parts = re.split(r"(?<!\\)(\$)", s)
    out, inside = [], False
    for p in parts:
        if p == "$":
            inside = not inside; out.append(p); continue
        out.append(REF.sub(lambda m: _one(m, inside, None if inside else link), p))
    return "".join(out)
